#!/bin/bash
#SBATCH --job-name=mycoamr-v138
# interruptible_cpu, not the default cpu partition: cpu was fully allocated
# while this was submitted and interruptible_cpu had idle nodes. Its jobs can
# be preempted, hence --requeue; process() skips any isolate whose VCF and
# coverage BED already exist, so a requeued task resumes rather than redoing
# finished work.
#SBATCH -p interruptible_cpu
#SBATCH --requeue
#SBATCH --array=1-119%20
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/v138_%A_%a.out
#SBATCH --error=logs/v138_%A_%a.err

# v1.38: call the 119 Fan 2023 ERG11-substitution carriers.
#
# One array task per run, 20 at a time (%20) so the ENA endpoint is not
# hammered and the scratch quota is not blown by 119 simultaneous FASTQ
# downloads. Each task fetches its own reads, aligns with bwa against
# MYA-3404, calls with bcftools, writes a csq-annotated VCF and a coverage
# BED, then deletes its own FASTQs.
#
# The caller is generated from kaggle/ctropicalis_call_1.ipynb, so the
# calling path is the same one behind every other C. tropicalis number in
# this project.
#
# Submit from the project directory on the cluster:
#     mkdir -p logs vcf scratch
#     sbatch hpc/v138_array.sbatch

set -euo pipefail

# CREATE carries no bwa/samtools/bcftools module, no container runtime and no
# conda, so the toolchain lives in a micromamba env under tools/env built by
# hpc/setup_create.sh. sra-tools is in there too: the firewall blocks
# ftp.sra.ebi.ac.uk, so reads come from NCBI instead of ENA.
export PATH="$PWD/tools/env/bin:$PATH"
for t in bwa samtools bcftools prefetch fasterq-dump; do
  command -v "$t" >/dev/null || { echo "$t not on PATH; run hpc/setup_create.sh first"; exit 1; }
done

RUN=$(sed -n "${SLURM_ARRAY_TASK_ID}p" hpc/v138_runs.txt)
if [ -z "$RUN" ]; then
  echo "no run at line ${SLURM_ARRAY_TASK_ID}"; exit 1
fi

# Per-task scratch so tasks cannot collide; the reference is shared and
# built once by whichever task gets there first.
export MYCOAMR_WORK="$PWD"
export MYCOAMR_TMP="$PWD/scratch/task_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$MYCOAMR_TMP"

echo "task ${SLURM_ARRAY_TASK_ID}: ${RUN} on $(hostname) at $(date -u +%FT%TZ)"
python3 hpc/call_ctropicalis.py "$RUN"
status=$?

# Reads are large and reproducible from ENA; the VCF is the artefact.
rm -rf "$MYCOAMR_TMP"
echo "task ${SLURM_ARRAY_TASK_ID}: ${RUN} exit ${status} at $(date -u +%FT%TZ)"
exit $status
