#!/bin/bash
# Re-invoke both C. tropicalis watchers in single-pass mode, forever.
#
# Both watchers' docstrings recommend an external scheduler "after its loop
# died once". Theirs died again (watch_ctropicalis last logged 2026-12-19),
# and so did the atlas integrator, silently, leaving five completed kernels
# undownloaded for two days. A long-lived Python loop is the thing that
# keeps failing here, so the loop lives in this shell wrapper instead: each
# pass is a fresh short-lived process, and a heartbeat file records when the
# last pass finished so a death is visible rather than silent.
cd "$(dirname "$0")/.." || exit 1
while true; do
    .venv/bin/python kaggle/watch_ctropicalis.py --once \
        >> data/watch_ctropicalis.log 2>&1
    .venv/bin/python kaggle/integrate_ctropicalis_atlas.py --once \
        >> data/ctropicalis_atlas_integration.log 2>&1
    date -u +%Y-%m-%dT%H:%M:%SZ > data/ctropicalis_supervisor_heartbeat
    sleep 300
done
