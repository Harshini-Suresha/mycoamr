#!/bin/bash
# Build a real, consequence-annotated C. albicans VCF from a public SRA run.
#
#   ./make_real_vcf.sh <SRA_RUN_ACCESSION> [WORKDIR] [MAX_READ_PAIRS]
#
# Example, the pair used in notes/source-findings.md section 13:
#   ./make_real_vcf.sh SRR1544621 ~/calb 7000000   # MIC 128, resistant
#   ./make_real_vcf.sh SRR1542425 ~/calb 7000000   # MIC 0.125, progenitor
#
# Needs bwa, samtools and bcftools on PATH, and about 4 GB per run. Nothing
# else: the reference and the run's FASTQ URLs are fetched from NCBI and ENA.
#
# A run takes about 20 minutes, so it is usually backgrounded. If you do
# that, run a COPY of this file:
#
#   cp make_real_vcf.sh /tmp/frozen.sh && bash /tmp/frozen.sh SRR... &
#
# bash reads a script incrementally by byte offset rather than loading it
# whole, so editing this file while a run is in flight makes that run resume
# part-way into a different token and fail with something baffling like
# "line 60: o: command not found". That cost one isolate here.
#
# Capping both runs at the same MAX_READ_PAIRS matters when comparing two
# isolates: heterozygous-site density depends on depth, so an uncapped
# comparison measures sequencing effort as much as biology.
set -euo pipefail

RUN="${1:?usage: make_real_vcf.sh <SRA_RUN> [WORKDIR] [MAX_READ_PAIRS]}"
WORK="${2:-$PWD/mycoamr-realdata}"
CAP="${3:-0}"

REF_BASE="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/182/965/GCF_000182965.3_ASM18296v3"
mkdir -p "$WORK"/{ref,reads,align}
cd "$WORK"

if [ ! -s ref/calb.fa ]; then
  echo "### fetching C. albicans SC5314 reference (GCF_000182965.3)"
  curl -sL --max-time 600 "$REF_BASE/GCF_000182965.3_ASM18296v3_genomic.fna.gz" \
    -o ref/calb.fa.gz
  curl -sL --max-time 600 "$REF_BASE/GCF_000182965.3_ASM18296v3_genomic.gff.gz" \
    -o ref/calb.gff.gz
  gunzip -f ref/calb.fa.gz ref/calb.gff.gz
fi

echo "### [$(date +%H:%M:%S)] $RUN: resolving FASTQ URLs from ENA"
# Two things to be careful of. ENA always prepends run_accession to the
# requested fields, so cutting by column or stripping the header is not
# enough -- the accession itself would be handed to curl as a URL. And the
# endpoint intermittently answers with an HTML 500 page, which must not be
# parsed as a URL list. So keep only tokens that actually look like ENA
# FASTQ paths, and retry a few times.
# Backoff totalling about 10 minutes. An earlier version gave up after 50
# seconds, which lost an isolate to a transient ENA outage that had cleared
# by the time anyone looked.
URLS=""
for attempt in 1 2 3 4 5 6 7 8; do
  URLS=$(curl -s --max-time 120 \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${RUN}&result=read_run&fields=fastq_ftp&format=tsv" \
    | tr ';\t' '\n\n' \
    | grep -E '^ftp\.sra\.ebi\.ac\.uk/.+\.fastq\.gz$' || true)
  [ -n "$URLS" ] && break
  delay=$((attempt * attempt * 5))
  echo "    ENA lookup failed (attempt $attempt), retrying in ${delay}s"
  sleep $delay
done
[ -n "$URLS" ] || {
  echo "no FASTQ URLs for $RUN after 8 attempts over ~10 min."
  echo "ENA was reachable but unhelpful; the accession is probably fine."
  echo "Check with: curl -s 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$RUN&result=read_run&fields=fastq_ftp&format=tsv'"
  exit 1
}
echo "    $(echo "$URLS" | wc -l | tr -d ' ') file(s) to fetch"

for u in $URLS; do
  f="reads/$(basename "$u")"
  [ -s "$f" ] || curl -sL --max-time 1800 "ftp://$u" -o "$f"
  echo "    $(basename "$u") $(du -h "$f" | cut -f1)"
done

R1="reads/${RUN}_1.fastq.gz"
R2="reads/${RUN}_2.fastq.gz"
[ -s "$R1" ] || R1="reads/${RUN}.fastq.gz"
[ -s "$R2" ] || R2=""

if [ "$CAP" != "0" ]; then
  L=$((CAP * 4))
  for m in 1 2; do
    src="reads/${RUN}_${m}.fastq.gz"; dst="reads/${RUN}_${m}.cap.fastq.gz"
    [ -s "$src" ] || continue
    if [ ! -s "$dst" ]; then
      # head exits early and SIGPIPEs gunzip, which pipefail would report as
      # a failure, so take this one pipeline out of pipefail's scope.
      set +o pipefail
      gunzip -c "$src" | head -n $L | gzip > "$dst"
      set -o pipefail
    fi
  done
  R1="reads/${RUN}_1.cap.fastq.gz"
  [ -s "reads/${RUN}_2.cap.fastq.gz" ] && R2="reads/${RUN}_2.cap.fastq.gz"
  echo "    capped at $CAP read pairs"
fi

echo "### [$(date +%H:%M:%S)] indexing reference"
[ -f ref/calb.fa.bwt ] || bwa index ref/calb.fa 2>/dev/null
[ -f ref/calb.fa.fai ] || samtools faidx ref/calb.fa

echo "### [$(date +%H:%M:%S)] aligning"
bwa mem -t 4 -R "@RG\tID:$RUN\tSM:$RUN" ref/calb.fa $R1 $R2 2>align/${RUN}.bwa.log \
  | samtools sort -@ 2 -o align/${RUN}.bam -
samtools index align/${RUN}.bam
samtools flagstat align/${RUN}.bam > align/${RUN}.flagstat
echo "    mapped: $(grep 'mapped (' align/${RUN}.flagstat | head -1)"
echo "    depth:  $(samtools depth -a align/${RUN}.bam | awk '{s+=$3}END{printf "%.1fx over %d bp\n",s/NR,NR}')"

echo "### [$(date +%H:%M:%S)] calling variants (diploid)"
bcftools mpileup -f ref/calb.fa -a AD,DP -q 20 -Q 20 -Ou align/${RUN}.bam 2>/dev/null \
  | bcftools call -mv -Ov -o align/${RUN}.raw.vcf 2>/dev/null
echo "    raw variants: $(grep -vc '^#' align/${RUN}.raw.vcf)"

echo "### [$(date +%H:%M:%S)] filtering"
bcftools filter -i 'QUAL>=30 && FORMAT/DP>=10' -s LOWQUAL -Ov \
  -o align/${RUN}.filt.vcf align/${RUN}.raw.vcf 2>/dev/null
echo "    PASS: $(awk '!/^#/ && $7=="PASS"' align/${RUN}.filt.vcf | wc -l | tr -d ' ')"

# bcftools csq is haplotype-aware, which is the right annotator for an
# obligate heterozygote. Note that -p a builds haplotypes regardless of
# phase, so on unphased input its compound consequences rest on an assumed
# assignment -- mycoamr flags that rather than trusting it.
echo "### [$(date +%H:%M:%S)] consequence annotation (bcftools csq)"
bcftools csq -f ref/calb.fa -g ref/calb.gff --force -p a -Ov \
  -o align/${RUN}.csq.vcf align/${RUN}.filt.vcf 2>align/${RUN}.csq.log || {
    echo "    csq FAILED:"; tail -5 align/${RUN}.csq.log; exit 1; }
echo "    annotated: $(grep -c 'BCSQ=' align/${RUN}.csq.vcf || echo 0) records carry BCSQ"
echo "### [$(date +%H:%M:%S)] DONE -> $WORK/align/${RUN}.csq.vcf"
