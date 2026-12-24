#!/bin/bash
# Drive the v1.24 cohort: two isolates at a time, resumable, disk-guarded.
# Download dominates (~10 min) while alignment is ~2 min, so two workers
# roughly halve wall time; peak disk is about 7 GB of the 16 GB free, and
# call_one.sh refuses to start a run with under 7 GB left.
set -uo pipefail
V="${1:?usage: run_all.sh <VDIR>}"
cd "$V"
mkdir -p logs out

# Single-instance lock. Two instances writing the same work/<RUN> directory
# interleave curl and bwa output and silently corrupt the BAM; that happened
# once here, with both writing work/SRR13587609 and work/SRR13587758.
LOCK="$V/run_all.lock"
if ! mkdir "$LOCK" 2>/dev/null; then
  holder=$(cat "$LOCK/pid" 2>/dev/null || echo "?")
  if kill -0 "$holder" 2>/dev/null; then
    echo "ABORT: run_all.sh already running as pid $holder"; exit 10
  fi
  echo "stale lock from pid $holder, taking it"; rm -rf "$LOCK"; mkdir "$LOCK"
fi
echo $$ > "$LOCK/pid"
trap 'rm -rf "$LOCK"' EXIT INT TERM

# bash reads a script incrementally by byte offset, so editing the caller
# while a run is in flight makes that run resume part-way into a different
# token. Each launch therefore takes its OWN immutable snapshot, named by
# pid, instead of sharing one "frozen" path that a later edit can clobber.
# That mistake was made here once, mid-run, despite make_real_vcf.sh
# warning about exactly it.
CALLER="$V/caller.$$.sh"
cp "$V/call_one.sh" "$CALLER"
trap 'rm -rf "$LOCK"; rm -f "$CALLER"' EXIT INT TERM
: > "$V/logs/progress.log"
run_one() {
  local r="$1"
  bash "$CALLER" "$r" "$V" >> "$V/logs/$r.log" 2>&1
  local rc=$?
  if [ $rc -eq 0 ]; then echo "$(date +%H:%M:%S) OK   $r" >> "$V/logs/progress.log"
  else echo "$(date +%H:%M:%S) FAIL $r (rc=$rc)" >> "$V/logs/progress.log"; fi
}
export -f run_one; export V
pend=0
while read -r r; do
  [ -z "$r" ] && continue
  [ -s "$V/out/$r.erg11.vcf.gz" ] && continue
  run_one "$r" &
  pend=$((pend+1))
  if [ "$pend" -ge 2 ]; then wait -n 2>/dev/null || wait; pend=$((pend-1)); fi
done < "$V/runs.txt"
wait
echo "$(date +%H:%M:%S) ALL DONE: $(ls "$V"/out/*.erg11.vcf.gz 2>/dev/null|wc -l|tr -d ' ') of 48" >> "$V/logs/progress.log"
