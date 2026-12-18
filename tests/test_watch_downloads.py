"""Tests for kaggle/watch_downloads.py --once mode.

The detached watcher died silently on 2026-12-18; --once makes it
safe to drive from cron/launchd. These tests pin the single-pass
exit behaviour without touching the network: with a complete state
file no kernel is polled, and with status stubbed to RUNNING a
single pass exits cleanly with everything still pending.
"""

import importlib.util
import json
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SCRIPT = REPO / "kaggle" / "watch_downloads.py"


def _load_module():
    spec = importlib.util.spec_from_file_location("watch_downloads", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _complete_state(module):
    done = [f"{name}_downloaded" for name in module.KERNELS]
    done += [
        "atlas_expansion_merged",
        "matched_endpoint_integrated",
        "scott_repair_integrated",
        "scott_repair2_integrated",
    ]
    return {"done": done}


def test_once_exits_immediately_when_all_integrated(tmp_path, monkeypatch):
    module = _load_module()
    state = tmp_path / "state.json"
    state.write_text(json.dumps(_complete_state(module)), encoding="utf-8")
    monkeypatch.setattr(module, "STATE", state)

    def _boom(kernel):
        raise AssertionError(f"status polled for {kernel} despite complete state")

    monkeypatch.setattr(module, "status", _boom)
    assert module.main(["--once"]) == 0


def test_once_single_pass_with_pending_kernels(tmp_path, monkeypatch, capsys):
    module = _load_module()
    state = tmp_path / "state.json"
    state.write_text(json.dumps({"done": []}), encoding="utf-8")
    monkeypatch.setattr(module, "STATE", state)
    monkeypatch.setattr(module, "POLL_SECONDS", 0)
    monkeypatch.setattr(module, "status", lambda kernel: "RUNNING")
    assert module.main(["--once"]) == 0
    out = capsys.readouterr().out
    assert "--once" in out
    assert "pending" in out
