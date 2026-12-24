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
OUT="$V/out"; W="$V/work/$RUN"
mkdir -p "$OUT" "$W"

[ -s "$OUT/$RUN.erg11.vcf.gz" ] && { echo "[$RUN] already done, skipping"; exit 0; }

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

# Stream the cap rather than download whole files and discard most of them.
# Only the first 7,000,000 read pairs are ever used, so curl is piped through
# head and stopped by SIGPIPE once those have arrived: on the pilot that is
# ~530 MB of a 1.6 GB file, avoiding roughly 65% of the transfer and of the
# peak disk. The reads taken are the same ones the non-streaming version
# kept -- the first 7M pairs in file order, as examples/make_real_vcf.sh
# does -- so this is a transfer optimisation, not a change of sample.
#
# A truncated .gz would otherwise be accepted by "[ -s ]" and yield a quietly
# shallow BAM, so each capped file is verified with gzip -t and refetched up
# to three times. That is not hypothetical: an orphaned curl outlived its
# killed parent here and left exactly such a partial.
L=$((CAP * 4))
for u in $URLS; do
  base="$(basename "$u")"
  case "$base" in
    *_2.fastq.gz) dst="$W/${RUN}_2.cap.fastq.gz" ;;
    *)            dst="$W/${RUN}_1.cap.fastq.gz" ;;
  esac
  for try in 1 2 3; do
    if [ -s "$dst" ] && gzip -t "$dst" 2>/dev/null; then break; fi
    rm -f "$dst"
    set +o pipefail
    curl -sL --max-time 2400 --retry 3 --retry-all-errors "ftp://$u" \
      | gunzip -c 2>/dev/null | head -n $L | gzip > "$dst"
    set -o pipefail
  done
  gzip -t "$dst" 2>/dev/null || { echo "[$RUN] FAILED: $base corrupt after 3 tries"; exit 1; }
  echo "[$RUN]    $base -> $(du -h "$dst" | cut -f1)"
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
samtools coverage "$W/$RUN.bam" > "$OUT/$RUN.coverage.tsv"

echo "[$RUN] $(date +%H:%M:%S) ERG11 all-sites pileup"
bcftools mpileup -f "$REF" -r "$ERG11" -a AD,DP -q 20 -Q 20 -d 1000 -Ou "$W/$RUN.bam" 2>/dev/null \
  | bcftools call -m -Oz -o "$OUT/$RUN.erg11.vcf.gz" 2>/dev/null
bcftools index -f "$OUT/$RUN.erg11.vcf.gz"

rm -rf "$W"
echo "[$RUN] $(date +%H:%M:%S) DONE"
