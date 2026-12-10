#!/bin/bash
# Real-data pipeline: SRA reads -> aligned -> called -> consequence-annotated VCF
set -euo pipefail
S=/private/tmp/claude-501/s/392408293264/scratchpad
RUN="$1"
cd "$S"
echo "### [$(date +%H:%M:%S)] $RUN: downloading reads"
for u in $(awk -F'\t' -v r="$RUN" '$1==r{print $6}' allruns.tsv | tr ';' ' '); do
  f="reads/$(basename "$u")"
  [ -s "$f" ] || curl -sL --max-time 1800 "ftp://$u" -o "$f"
  echo "    $(basename "$u") $(du -h "$f" | cut -f1)"
done
R1=$(ls reads/${RUN}_1.fastq.gz 2>/dev/null || ls reads/${RUN}.fastq.gz)
R2=$(ls reads/${RUN}_2.fastq.gz 2>/dev/null || echo "")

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

echo "### [$(date +%H:%M:%S)] consequence annotation (bcftools csq, haplotype-aware)"
bcftools csq -f ref/calb.fa -g ref/calb.gff --force -p a -Ov \
  -o align/${RUN}.csq.vcf align/${RUN}.filt.vcf 2>align/${RUN}.csq.log || {
    echo "    csq FAILED:"; tail -5 align/${RUN}.csq.log; exit 1; }
echo "    annotated: $(grep -c 'BCSQ=' align/${RUN}.csq.vcf || echo 0) records carry BCSQ"
echo "### [$(date +%H:%M:%S)] DONE -> align/${RUN}.csq.vcf"
