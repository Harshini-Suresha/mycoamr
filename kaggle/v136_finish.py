"""Finish v1.36: wait for batch 1, retry what it loses, then score ONCE.

    nohup .venv/bin/python kaggle/v136_finish.py >> data/v136_finish.log 2>&1 &

Implements data/validation/v136_retry_rule.md, which was fixed before any
verdict existed. The ordering is the whole point and is not negotiable here:

* the scorer runs exactly once, on the final set;
* it does NOT run while a retry of the same four accessions is still possible,
  because scoring a short set, seeing NEGATIVE and then retrying to improve it
  is the move the registration exists to prevent;
* at most ATTEMPT_CAP further attempts, counted in a state file so a restart
  cannot reset the budget;
* retries are the same accessions only -- never a substitution.

Partial output is honoured: if Kaggle persisted VCFs for some of batch 1's
isolates, only the missing ones are re-pushed, since the notebook skips any
isolate whose VCF and gVCF both exist.
"""

import json
import pathlib
import subprocess
import time
from datetime import datetime, timezone

REPO = pathlib.Path(__file__).resolve().parents[1]
PY = str(REPO / ".venv/bin/python")
B1 = "harshinisuresha/mycoamr-deepvariant-v136-batch-1"
DEST = REPO / "data/validation/v136_wave/batch_1"
STATE = REPO / "data/validation/v136_attempts.json"
RUNS = ["SRR11235415", "SRR11235420", "SRR11235431", "SRR11235432"]
# Attempt 2 for the last isolate fetches from NCBI instead of EBI; see the
# amendment in data/validation/v136_retry_rule.md. Watched here so the runner
# scores only once that attempt is finished, not before.
EXTRA = ["harshinisuresha/mycoamr-v136-b1-sra"]
ATTEMPT_CAP = 2
POLL = 600
TERMINAL = ("COMPLETE", "ERROR", "CANCEL")


def log(m):
    print(f"[{datetime.now(timezone.utc):%Y-%m-%dT%H:%M:%SZ}] {m}", flush=True)


def status(kernel):
    r = subprocess.run(["kaggle", "kernels", "status", kernel],
                       capture_output=True, text=True)
    b = (r.stdout + r.stderr).replace("\n", " ")
    for s in ("COMPLETE", "ERROR", "CANCEL", "RUNNING", "QUEUED"):
        if s in b:
            return s
    return "UNKNOWN"


def pull(kernel, dest):
    dest.mkdir(parents=True, exist_ok=True)
    r = subprocess.run(["kaggle", "kernels", "output", kernel, "-p", str(dest)],
                       capture_output=True, text=True)
    if r.returncode != 0:
        log(f"  no output from {kernel}: {(r.stdout + r.stderr).strip()[-160:]}")


def have(run):
    """True if this isolate already has both a VCF and a gVCF anywhere."""
    v = list(REPO.glob(f"data/validation/**/{run}.deepvariant.vcf.gz"))
    g = list(REPO.glob(f"data/validation/**/{run}.deepvariant.gvcf.gz"))
    return bool(v and g)


def attempts():
    return json.loads(STATE.read_text())["attempts"] if STATE.exists() else 0


def bump():
    STATE.write_text(json.dumps({"attempts": attempts() + 1}, indent=1) + "\n")


def wait_for(kernels, label):
    while True:
        states = {k: status(k) for k in kernels}
        log(f"{label}: " + ", ".join(f"{k.split('-')[-1]}={v}"
                                     for k, v in states.items()))
        if all(v in TERMINAL for v in states.values()):
            return states
        time.sleep(POLL)


def push_missing():
    """Push one kernel per still-missing isolate, waiting out the CPU cap."""
    missing = [r for r in RUNS if not have(r)]
    if not missing:
        log("every batch-1 isolate already has calls; no retry needed")
        return []
    if attempts() >= ATTEMPT_CAP:
        log(f"attempt cap {ATTEMPT_CAP} reached; {missing} stay failures and "
            "are NOT replaced. Proceeding to score as registered.")
        return []
    bump()
    log(f"attempt {attempts()} of {ATTEMPT_CAP}: retrying {missing}")
    pushed = []
    for n, run in enumerate(RUNS, start=1):
        if run not in missing:
            continue
        d = REPO / f"kaggle/v136_b1_retry_{n}"
        kernel = f"harshinisuresha/mycoamr-v136-b1-retry-{n}"
        while True:
            r = subprocess.run(["kaggle", "kernels", "push", "-p", str(d)],
                               capture_output=True, text=True)
            out = (r.stdout + r.stderr)
            if "successfully pushed" in out:
                log(f"  pushed {run}")
                pushed.append(kernel)
                break
            if "session count" in out or "quota" in out:
                log(f"  {run}: cap/quota, waiting - {out.strip()[-80:]}")
                time.sleep(POLL)
                continue
            log(f"  {run}: push failed - {out.strip()[-160:]}")
            break
        time.sleep(10)
    return pushed


def main():
    st = status(B1)
    if st not in TERMINAL:
        st = wait_for([B1], "batch 1")[B1]
    log(f"batch 1 terminal: {st}")

    live = [k for k in EXTRA if status(k) not in TERMINAL]
    if live:
        states = wait_for(live, "sra attempt")
        for k, v in states.items():
            if v == "COMPLETE":
                pull(k, REPO / "data/validation/v136_wave/batch_1")
        log("after sra attempt: "
            + ", ".join(f"{r}={'yes' if have(r) else 'no'}" for r in RUNS))

    pull(B1, DEST)
    log("batch-1 isolates with calls: "
        + ", ".join(f"{r}={'yes' if have(r) else 'no'}" for r in RUNS))

    if st != "COMPLETE" or not all(have(r) for r in RUNS):
        pushed = push_missing()
        if pushed:
            states = wait_for(pushed, "retries")
            for k in pushed:
                if states[k] == "COMPLETE":
                    pull(k, REPO / "data/validation/v136_wave/batch_1")
            log("retry isolates with calls: "
                + ", ".join(f"{r}={'yes' if have(r) else 'no'}" for r in RUNS))

    r = subprocess.run([PY, "examples/build_v136_isolates.py"],
                       cwd=REPO, capture_output=True, text=True)
    log("build:\n" + r.stdout[-2500:] + r.stderr[-400:])

    log("scoring now, once, on the final set")
    r = subprocess.run([PY, "examples/score_v136_slope.py"],
                       cwd=REPO, capture_output=True, text=True)
    log("score:\n" + r.stdout[-3000:] + r.stderr[-800:])
    out = REPO / "data/validation/v136_slope.json"
    if out.exists():
        d = json.loads(out.read_text())
        log("VERDICT " + json.dumps({
            "verdict": d.get("verdict"),
            "n_isolates": d.get("n_isolates"),
            "slope": d.get("primary", {}).get("slope"),
            "ci95": d.get("primary", {}).get("ci95"),
            "failures": len(d.get("failures", [])),
        }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
