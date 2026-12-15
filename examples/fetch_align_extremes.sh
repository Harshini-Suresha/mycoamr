#!/bin/bash
# Fetch ENA FASTQs for the two heterozygosity-extreme cohort isolates and
# align them to SC5314 exactly as the retained batch-4 BAMs were made
# (bwa mem to data/reference/calb.fa, samtools sort/index).
# Run from the mycoamr repo root. BAMs land in data/batch5/bam/.
#
# Recovered 2026-12-15 from the pre-reboot session transcript (script
# originally written to a temp dir at 11:03 and lost with /tmp; the
# downloaded FASTQs were likewise wiped). Resumed same day with
# resumable downloads (curl -C - + gzip validation) because ENA was
# repeatedly dropping connections.
set -euo pipefail

mkdir -p /tmp/orth_extremes/fastq data/batch5/bam

for RUN in SRR1554310 SRR1554304; do
  echo "### [$(date +%H:%M:%S)] $RUN downloading"
  case "$RUN" in
    SRR1554310) SUB="SRR155/000/SRR1554310" ;;
    SRR1554304) SUB="SRR155/004/SRR1554304" ;;
  esac
  for M in 1 2; do
    F="/tmp/orth_extremes/fastq/${RUN}_${M}.fastq.gz"
    URL="https://ftp.sra.ebi.ac.uk/vol1/fastq/${SUB}/${RUN}_${M}.fastq.gz"
    if ! gzip -t "$F" 2>/dev/null; then
      for attempt in 1 2 3 4 5; do
        if curl -fLsS -C - --retry 5 --retry-all-errors --retry-delay 10 \
            --max-time 3600 "$URL" -o "$F"; then
          break
        fi
        echo "    download attempt $attempt incomplete for ${RUN}_${M}; resuming"
        sleep 10
      done
      gzip -t "$F"
    fi
    echo "    ${RUN}_${M}.fastq.gz $(du -h "$F" | cut -f1)"
  done

  echo "### [$(date +%H:%M:%S)] $RUN aligning"
  bwa mem -t 8 -R "@RG\tID:${RUN}\tSM:${RUN}" data/reference/calb.fa \
    "/tmp/orth_extremes/fastq/${RUN}_1.fastq.gz" \
    "/tmp/orth_extremes/fastq/${RUN}_2.fastq.gz" \
    2>"data/batch5/bam/${RUN}.bwa.log" \
    | samtools sort -@ 2 -o "data/batch5/bam/${RUN}.bam" -
  samtools index "data/batch5/bam/${RUN}.bam"
  samtools flagstat "data/batch5/bam/${RUN}.bam" > "data/batch5/bam/${RUN}.flagstat"
  echo "    $(grep 'mapped (' "data/batch5/bam/${RUN}.flagstat" | head -1)"
  samtools depth -a "data/batch5/bam/${RUN}.bam" \
    | awk '{s+=$3}END{printf "    depth: %.1fx over %d bp\n", s/NR, NR}'
  echo "### [$(date +%H:%M:%S)] $RUN done"
done
echo "ALL-DONE"
