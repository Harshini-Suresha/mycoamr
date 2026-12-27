#!/bin/bash
#SBATCH --job-name=mycoamr-v136
# interruptible_cpu for the same reason as v1.38: the cpu partition has been
# fully allocated, this one has idle nodes. Preemptible, hence --requeue; the
# run loop skips any isolate whose VCF and gVCF both exist, so a requeued task
# resumes rather than recalling finished isolates.
#SBATCH -p interruptible_cpu
#SBATCH --requeue
#SBATCH --array=1-4
# DeepVariant is far heavier than the bcftools pipeline: TensorFlow inference
# plus make_examples sharding. C. albicans is only 14.3 Mb, though, so this is
# generous rather than tight.
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=logs/v136_%A_%a.out
#SBATCH --error=logs/v136_%A_%a.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
mkdir -p logs vcf_v136

# The four isolates of v1.36 batch 1 -- the batch Kaggle cancelled. Same
# accessions as the kernel, so this is not replacing a failed isolate by
# another, which the registration forbids.
RUNS=(SRR11235415 SRR11235420 SRR11235431 SRR11235432)
RUN="${RUNS[$((SLURM_ARRAY_TASK_ID - 1))]}"
echo "task $SLURM_ARRAY_TASK_ID -> $RUN on $(hostname)"

export MYCOAMR_DV_ROOT="$PWD/dv"
export MYCOAMR_REF="$PWD/ref/calb.fa"
export MYCOAMR_WORK="$PWD/scratch/v136_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$MYCOAMR_WORK"

if [ ! -x "$MYCOAMR_DV_ROOT/dv_shim/run_deepvariant" ]; then
  echo "FAILED $RUN: toolchain absent; run hpc/setup_v136_dv.py" >&2
  exit 1
fi

python3 hpc/call_deepvariant.py "$RUN"

# Keep the called outputs, discard the per-task working copy of reference and
# reads. Failures are reported, never silently replaced.
for f in "$MYCOAMR_WORK"/*.deepvariant.*; do
  [ -e "$f" ] && cp -n "$f" vcf_v136/ || true
done
rm -rf "${MYCOAMR_WORK:?}"
echo "task $SLURM_ARRAY_TASK_ID done"
