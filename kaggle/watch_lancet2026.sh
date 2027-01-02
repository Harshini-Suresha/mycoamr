#!/bin/bash
# Watch the 21 v1.55 batches until every one is COMPLETE.
#
# Also keeps kaggle/queue_lancet2026.py alive: that script died once and sat
# dead for 19 hours while Kaggle session slots stood empty, which is the
# single most expensive failure mode here. Restarts it whenever it is not
# running and batches are still pending.
#
# Exits 0 when all 21 report COMPLETE, so the caller is notified once.
# Exits 2 if it passes its deadline with batches outstanding.

set -u
cd "$(dirname "$0")/.." || exit 1

LOG=data/watch_lancet2026.log
DEADLINE=$(( $(date +%s) + 72 * 3600 ))
INTERVAL=600

note() { echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] $*" >> "$LOG"; }

note "watcher started (pid $$), deadline $(date -u -r "$DEADLINE" 2>/dev/null || echo '+72h')"

while :; do
    complete=0 running=0 missing=0 other=0
    for i in $(seq 1 21); do
        st=$(kaggle kernels status \
             "harshinisuresha/mycoamr-lancet2026-tropicalis-batch-$i" 2>&1 |
             sed -n 's/.*has status "KernelWorkerStatus\.\([A-Z_]*\)".*/\1/p')
        case "$st" in
            COMPLETE)          complete=$((complete + 1)) ;;
            RUNNING|QUEUED)    running=$((running + 1)) ;;
            "")                missing=$((missing + 1)) ;;
            *)                 other=$((other + 1)) ;;
        esac
        sleep 1
    done

    note "complete=$complete running=$running not-pushed=$missing other=$other"

    if [ "$complete" -eq 21 ]; then
        note "ALL 21 COMPLETE"
        echo "ALL 21 BATCHES COMPLETE"
        exit 0
    fi

    # Keep the pusher alive whenever work remains.
    if [ $((missing + other)) -gt 0 ] && ! pgrep -f queue_lancet2026.py >/dev/null; then
        note "queue not running with $((missing + other)) outstanding; restarting"
        nohup .venv/bin/python kaggle/queue_lancet2026.py \
            >> data/queue_lancet2026.log 2>&1 &
        note "queue restarted (pid $!)"
    fi

    if [ "$(date +%s)" -ge "$DEADLINE" ]; then
        note "DEADLINE reached with $complete/21 complete"
        echo "DEADLINE: only $complete/21 complete"
        exit 2
    fi

    sleep "$INTERVAL"
done
