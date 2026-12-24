#!/bin/bash
# Call one CHIF-NET isolate for plan v1.24, keeping only the small outputs.
#
#   call_one.sh <RUN> <VDIR>
#
# ERG11 is NC_032093.1:148115-149701 (chromosome 5, minus strand). The
# pileup keeps ALL sites in the gene, not just variants, so a codon that is
# homozygous-reference is distinguishable from one with no coverage.
set -euo pipefail
RUN="${1:?usage: call_one.sh <RUN> <VDIR>}"
V="${2:?usage: call_one.sh <RUN> <VDIR>}"
REF="$V/work/ref/calb.fa"
ERG11="NC_032093.1:148115-149701"
CAP=7000000
# Outputs go to the repository, not the scratchpad. /private/tmp is cleared by
# macOS periodic cleanup and can be wiped on boot, so a long run that keeps its
# only copy of finished VCFs there loses them the moment the machine restarts --
# and the resume logic, which skips an isolate whose VCF has >=1500 data lines,
# is useless if the VCFs are gone. Work files stay in the scratchpad: they are
# large and genuinely disposable.
OUT="${MYCOAMR_OUT:-/Users/harshinisuresha/Documents/new and unique/mycoamr/data/gong2023/calling/out}"
W="$V/work/$RUN"
mkdir -p "$OUT" "$W"

# A header-only VCF.gz is ~4 KB and passes "-s", so completeness is judged by
# data lines, not by file size. SRR13587609 and SRR13587758 were both marked
# OK with zero reads and an empty VCF after their work directories were
# contaminated by two concurrent run_all instances; nothing downstream would
# have distinguished that from genuine absence of coverage at ERG11.
if [ -s "$OUT/$RUN.erg11.vcf.gz" ]; then
  have=$(bcftools view -H "$OUT/$RUN.erg11.vcf.gz" 2>/dev/null | wc -l | tr -d ' ')
  if [ "${have:-0}" -ge 1500 ]; then
    echo "[$RUN] already done ($have sites), skipping"; exit 0
  fi
  echo "[$RUN] previous output had only ${have:-0} sites, redoing"
  rm -f "$OUT/$RUN.erg11.vcf.gz" "$OUT/$RUN.erg11.vcf.gz.csi"
fi

AVAIL=$(df -k / | tail -1 | awk '{print int($4/1048576)}')
[ "$AVAIL" -lt 4 ] && { echo "[$RUN] ABORT: only ${AVAIL}GB free, need 4GB"; exit 9; }

echo "[$RUN] $(date +%H:%M:%S) resolving FASTQ URLs"
URLS=""
for a in 1 2 3 4 5 6; do
  URLS=$(curl -s --max-time 120 \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${RUN}&result=read_run&fields=fastq_ftp&format=tsv" \
    | tr ';\t' '\n\n' | grep -E '^ftp\.sra\.ebi\.ac\.uk/.+\.fastq\.gz$' || true)
  [ -n "$URLS" ] && break
  sleep $((a * a * 5))
done
[ -n "$URLS" ] || { echo "[$RUN] FAILED: no FASTQ URLs after 6 attempts"; exit 1; }

# Download each mate COMPLETELY, then cap locally.
#
# The streaming version of this -- curl piped through head and stopped by
# SIGPIPE at 7,000,000 pairs -- cut ~65% of the transfer and looked like a
# clean win on the pilot. Against ENA under four concurrent workers it
# truncated one mate of a pair systematically:
#
#   SRR13587672   R1=1723481   R2=7000000
#   SRR13587668   R1=6216903   R2=7000000
#   SRR13587889   R1=6965883   R2=1654619
#
# One mate reaches the cap exactly while the other is cut short, so the pair
# is unusable. Three consecutive isolates failed that way. Speed is not worth
# a pipeline that silently mismatches mates, so the transfer is complete
# again and the cap is applied to the file on disk, which is what
# examples/make_real_vcf.sh has always done.
for u in $URLS; do
  base="$(basename "$u")"
  dst="$W/$base"
  # "|| true" is load-bearing. Under set -e a curl that exits non-zero --
  # 18 (CURLE_PARTIAL_FILE) is routine on this link -- aborts the script at
  # this line, so iterations 2 and 3 never run and the retry loop is
  # decorative. SRR13587668 died that way after fetching 1.4 GB. The loop
  # must own the retry decision, and gzip -t is what judges the result.
  for try in 1 2 3; do
    if [ -s "$dst" ] && gzip -t "$dst" 2>/dev/null; then break; fi
    rm -f "$dst"
    curl -sL --max-time 3600 --retry 4 --retry-all-errors --retry-delay 10 \
      -C - -o "$dst" "ftp://$u" || true
    [ -s "$dst" ] && gzip -t "$dst" 2>/dev/null && break
    echo "[$RUN]    attempt $try for $base incomplete, retrying"
    sleep $((try * 15))
  done
  gzip -t "$dst" 2>/dev/null || { echo "[$RUN] FAILED: $base corrupt after 3 tries"; exit 1; }
  echo "[$RUN]    $base -> $(du -h "$dst" | cut -f1)"
done

# Cap on disk. A complete file capped here cannot mismatch its mate: both
# are cut at exactly the same pair count.
L=$((CAP * 4))
for m in 1 2; do
  src="$W/${RUN}_${m}.fastq.gz"
  [ -s "$src" ] || continue
  gunzip -c "$src" | head -n $L | gzip > "$W/${RUN}_${m}.cap.fastq.gz"
  rm -f "$src"
done

R1="$W/${RUN}_1.cap.fastq.gz"; R2=""
[ -s "$W/${RUN}_2.cap.fastq.gz" ] && R2="$W/${RUN}_2.cap.fastq.gz"
[ -s "$R1" ] || { echo "[$RUN] FAILED: no capped R1"; exit 1; }

# gzip -t is NOT sufficient for a streamed cap. If curl dies mid-transfer,
# head sees EOF early and gzip closes a SHORT stream cleanly, so the file is
# a valid gzip of too few reads. That happened on SRR13587587: _1 arrived at
# 560 MB and _2 at 4.1 MB, both passing gzip -t, and bwa then aborted with
# "paired reads have different names". The real invariant for paired data is
# that the two mates hold the SAME number of reads, so count them.
if [ -n "$R2" ]; then
  n1=$(gunzip -c "$R1" | wc -l | tr -d ' '); n1=$((n1 / 4))
  n2=$(gunzip -c "$R2" | wc -l | tr -d ' '); n2=$((n2 / 4))
  echo "[$RUN]    reads: R1=$n1 R2=$n2"
  if [ "$n1" -ne "$n2" ] || [ "$n1" -lt 1000000 ]; then
    echo "[$RUN] FAILED: mate counts differ or too few reads (R1=$n1 R2=$n2);"
    echo "[$RUN]         a streamed cap truncated -- the run is left for a retry"
    rm -f "$R1" "$R2"
    exit 2
  fi
fi

echo "[$RUN] $(date +%H:%M:%S) aligning"
bwa mem -t 4 -R "@RG\tID:$RUN\tSM:$RUN" "$REF" $R1 $R2 2>"$W/bwa.log" \
  | samtools sort -@ 2 -m 400M -o "$W/$RUN.bam" -
samtools index "$W/$RUN.bam"
rm -f "$R1" "$R2"

samtools flagstat "$W/$RUN.bam" > "$OUT/$RUN.flagstat"
mapped=$(awk '/ mapped \(/{print $1; exit}' "$OUT/$RUN.flagstat")
if [ "${mapped:-0}" -lt 1000000 ]; then
  echo "[$RUN] FAILED: only ${mapped:-0} mapped reads -- empty or truncated input"
  rm -f "$OUT/$RUN.flagstat"; exit 3
fi
echo "[$RUN]    mapped reads: $mapped"
samtools coverage "$W/$RUN.bam" > "$OUT/$RUN.coverage.tsv"

echo "[$RUN] $(date +%H:%M:%S) ERG11 all-sites pileup"
bcftools mpileup -f "$REF" -r "$ERG11" -a AD,DP -q 20 -Q 20 -d 1000 -Ou "$W/$RUN.bam" 2>/dev/null \
  | bcftools call -m -Oz -o "$OUT/$RUN.erg11.vcf.gz" 2>/dev/null
bcftools index -f "$OUT/$RUN.erg11.vcf.gz"
sites=$(bcftools view -H "$OUT/$RUN.erg11.vcf.gz" 2>/dev/null | wc -l | tr -d ' ')
if [ "${sites:-0}" -lt 1500 ]; then
  echo "[$RUN] FAILED: pileup produced only ${sites:-0} of 1587 ERG11 sites"
  rm -f "$OUT/$RUN.erg11.vcf.gz" "$OUT/$RUN.erg11.vcf.gz.csi"; exit 4
fi
echo "[$RUN]    ERG11 sites: $sites"

rm -rf "$W"
echo "[$RUN] $(date +%H:%M:%S) DONE"
