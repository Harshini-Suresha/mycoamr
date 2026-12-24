#!/bin/bash
# Call one CHIF-NET isolate for plan v1.24 and keep only the small outputs.
#
#   call_one.sh <RUN> <VDIR>
#
# Streams: fetch FASTQ -> cap at 7M pairs (the Scott protocol's uniform cap,
# so heterozygous-site density is not a measure of sequencing effort) ->
# bwa mem -> sort -> index -> per-chromosome depth + an all-sites ERG11
# pileup -> delete reads and BAM. Peak disk about 5 GB, nothing retained
# above ~2 MB.
#
# ERG11 is NC_032093.1:148115-149701 (chromosome 5, minus strand). The
# pileup keeps ALL sites in the gene, not just variants, so a codon that is
# homozygous-reference is distinguishable from one with no coverage.
set -euo pipefail
RUN="${1:?usage: call_one.sh <RUN> <VDIR>}"
V="${2:?usage: call_one.sh <RUN> <VDIR>}"
REF="$V/work/ref/calb.fa"
ERG11="NC_032093.1:148115-149701"
OUT="$V/out"; W="$V/work/$RUN"
mkdir -p "$OUT" "$W"

[ -s "$OUT/$RUN.erg11.vcf.gz" ] && { echo "[$RUN] already done, skipping"; exit 0; }

# disk guard: refuse to start a run with under 7 GB free
AVAIL=$(df -k / | tail -1 | awk '{print int($4/1048576)}')
[ "$AVAIL" -lt 7 ] && { echo "[$RUN] ABORT: only ${AVAIL}GB free, need 7GB"; exit 9; }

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

for u in $URLS; do
  f="$W/$(basename "$u")"
  [ -s "$f" ] || curl -sL --max-time 2400 --retry 3 --retry-all-errors "ftp://$u" -o "$f"
done
echo "[$RUN] fetched $(du -sh "$W" | cut -f1)"

CAP=7000000; L=$((CAP * 4))
for m in 1 2; do
  src="$W/${RUN}_${m}.fastq.gz"; dst="$W/${RUN}_${m}.cap.fastq.gz"
  [ -s "$src" ] || continue
  if [ ! -s "$dst" ]; then
    set +o pipefail; gunzip -c "$src" | head -n $L | gzip > "$dst"; set -o pipefail
  fi
  rm -f "$src"
done
R1="$W/${RUN}_1.cap.fastq.gz"; R2=""
[ -s "$W/${RUN}_2.cap.fastq.gz" ] && R2="$W/${RUN}_2.cap.fastq.gz"
[ -s "$R1" ] || { echo "[$RUN] FAILED: no capped R1"; exit 1; }

echo "[$RUN] $(date +%H:%M:%S) aligning"
bwa mem -t 8 -R "@RG\tID:$RUN\tSM:$RUN" "$REF" $R1 $R2 2>"$W/bwa.log" \
  | samtools sort -@ 2 -m 500M -o "$W/$RUN.bam" -
samtools index "$W/$RUN.bam"
rm -f "$R1" "$R2"

samtools flagstat "$W/$RUN.bam" > "$OUT/$RUN.flagstat"
samtools coverage "$W/$RUN.bam" > "$OUT/$RUN.coverage.tsv"

echo "[$RUN] $(date +%H:%M:%S) ERG11 all-sites pileup"
bcftools mpileup -f "$REF" -r "$ERG11" -a AD,DP -q 20 -Q 20 -d 1000 -Ou "$W/$RUN.bam" 2>/dev/null \
  | bcftools call -m -Oz -o "$OUT/$RUN.erg11.vcf.gz" 2>/dev/null
bcftools index -f "$OUT/$RUN.erg11.vcf.gz"

rm -rf "$W"
echo "[$RUN] $(date +%H:%M:%S) DONE  $(ls -la "$OUT/$RUN.erg11.vcf.gz" | awk '{print $5}') bytes"
