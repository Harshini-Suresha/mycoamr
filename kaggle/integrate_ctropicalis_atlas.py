"""Download, merge and test the C. tropicalis LOH atlas as its kernels finish.

Four kernels, ``mycoamr-c-tropicalis-loh-atlas-{1..4}``, built by
``make_ctropicalis_atlas_kernels.py`` over the 39 runs frozen under
ANALYSIS_PLAN.md v1.16/v1.17. This script carries their output to the one
thing the atlas was registered for: the architecture-to-resistance test.

Written separately from ``watch_downloads.py`` rather than as four more
handlers in it. That loop died silently on 2026-12-18 and its own docstring
now recommends ``--once`` under an external scheduler; a single-pass script
with a state file survives terminal closes and reboots, and can be re-run
without repeating finished work.

Three stages, each skipped when already done:

1. **Download.** Any kernel in a terminal state is fetched to
   ``data/ctropicalis_atlas_<n>/``. ERROR output is fetched too, because the
   log is how a failure gets diagnosed, and a kernel that errored after
   calling some runs still has usable per-run tables.
2. **Merge.** Once every kernel has landed *and* carries ``run_qc.tsv``, the
   four directories merge into ``data/ctropicalis_atlas_merged/`` as one
   partition. There is deliberately no A/B split: the atlas is registered as
   not a replication of the LOH concentration result, so it has no second
   partition to hold anything back for.

   ``--gff`` is not passed. It annotates windows with gene names, which this
   atlas does not need: the architecture test reads window LOH frequencies
   and the cohort's own calls, never the atlas annotation. Skipping it also
   avoids fetching an ASM633v3 GFF no other step here wants.
3. **Test.** ``examples/loh_architecture_predicts_loss.py`` runs against the
   merged atlas and the Keighley cohort, and this script prints
   ``testable.distinct_windows_the_loci_fall_in`` **before** any difference
   or interval.

That order is the point. Plan v1.16 registers the test as *not evaluable*
below three distinct windows or ten covered locus observations, and the
C. albicans attempt landed on exactly one window. A zero difference from a
degenerate predictor is not a null result, and printing the window count
first is what stops it being read as one.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import sys
import time

REPO = pathlib.Path(__file__).resolve().parent.parent
STATE = REPO / "data" / "ctropicalis_atlas_integration_state.json"
# Written at the end of every pass. The supervisor wrapper writes a heartbeat
# of its own, and that one went stale at 15:43 on 2026-12-22 when the wrapper
# stopped while THIS loop kept running and polling correctly -- which read as
# a dead integrator and prompted a needless restart. A stale file here now
# means this loop is actually gone.
HEARTBEAT = REPO / "data" / "ctropicalis_integration_heartbeat"
MERGED = REPO / "data" / "ctropicalis_atlas_merged"
KERNELS = {
    n: f"harshinisuresha/mycoamr-c-tropicalis-loh-atlas-{n}" for n in range(1, 5)
}
#: Repair kernels: a parent that completed short of its manifest, re-run for
#: only the runs it lost. Atlas 4 reported COMPLETE with "7 logged, 2 failed",
#: both of them curl exit 7 -- ENA refusing the connection, which resume
#: cannot fix. Re-pushing the parent would repeat a 9.5-hour run of nine to
#: recover two, so the two are fetched by their own kernel and counted
#: alongside the parent's seven. A repair's output lands in its OWN directory:
#: downloading it over the parent would overwrite run_qc.tsv with two rows and
#: make the shortfall worse rather than better.
#: A kernel may need more than one repair. Atlas 3 completed twice,
#: delivering 2 then 3 of its 10 runs, every loss being curl exit 7 or 52
#: against ftp.sra.ebi.ac.uk refused in under 100 ms -- rate limiting, which
#: the eight same-host retries in the notebook's fetch() cannot clear. Its
#: seven lost runs are split across three small kernels, on the evidence that
#: atlas 4's two-run repair succeeded where its nine-run parent failed.
REPAIRS = {
    3: [
        "harshinisuresha/mycoamr-c-tropicalis-loh-atlas-3-repair-1",
        "harshinisuresha/mycoamr-c-tropicalis-loh-atlas-3-repair-2",
        "harshinisuresha/mycoamr-c-tropicalis-loh-atlas-3-repair-3",
    ],
    4: ["harshinisuresha/mycoamr-c-tropicalis-loh-atlas-4-repair"],
}
TERMINAL = ("COMPLETE", "ERROR", "FAILED", "CANCEL_ACKNOWLEDGED")
COHORT_RESULTS = REPO / "data" / "ctropicalis" / "vcf"
MIN_WINDOWS = 3          # plan v1.16: below this the test is not evaluable
MIN_OBSERVATIONS = 10    # plan v1.16


def log(message: str) -> None:
    stamp = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    print(f"[{stamp}] {message}", flush=True)


def status(kernel: str) -> str:
    try:
        result = subprocess.run(
            ["kaggle", "kernels", "status", kernel],
            capture_output=True, text=True, timeout=90,
        )
    except Exception as err:  # a status failure is a wait, not a crash
        log(f"status {kernel} failed: {err!r}")
        return "UNKNOWN"
    out = (result.stdout + result.stderr).strip()
    for token in ("RUNNING", "QUEUED", "COMPLETE", "ERROR",
                  "CANCEL_ACKNOWLEDGED"):
        if token in out:
            return token
    if "404" in out or "Not Found" in out or "Cannot access" in out:
        return "NOTFOUND"
    return "UNKNOWN"


def download(kernel: str, dest: pathlib.Path) -> bool:
    dest.mkdir(parents=True, exist_ok=True)
    result = subprocess.run(
        ["kaggle", "kernels", "output", kernel, "-p", str(dest)],
        capture_output=True, text=True, timeout=7200, cwd=REPO,
    )
    tail = (result.stdout + result.stderr).strip().splitlines()[-2:]
    log(f"download {kernel} rc={result.returncode} :: {' | '.join(tail)}")
    return result.returncode == 0


def run(cmd: list[str]) -> bool:
    log(f"run: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True,
                            timeout=86400, cwd=REPO)
    if result.returncode != 0:
        log(f"rc={result.returncode} stderr={result.stderr.strip()[-600:]}")
    return result.returncode == 0


def load_state() -> dict[str, object]:
    if STATE.exists():
        return json.loads(STATE.read_text())
    return {"downloaded": [], "merged": False, "tested": False}


def save_state(state: dict[str, object]) -> None:
    STATE.write_text(json.dumps(state, indent=2, sort_keys=True) + "\n")


def kernel_dir(index: int) -> pathlib.Path:
    return REPO / "data" / f"ctropicalis_atlas_{index}"


def repair_dirs(index: int) -> list[pathlib.Path]:
    """One directory per repair kernel, suffixed when there is more than one."""
    kernels = REPAIRS.get(index) or []
    if len(kernels) == 1:
        return [REPO / "data" / f"ctropicalis_atlas_{index}_repair"]
    return [
        REPO / "data" / f"ctropicalis_atlas_{index}_repair_{n}"
        for n in range(1, len(kernels) + 1)
    ]


#: Kaggle caps CPU notebook execution at 12 hours, so a kernel still RUNNING
#: well past that has hung rather than being slow. Atlas 3 sat RUNNING for
#: 27h45m across 2026-12-21/22 and nothing noticed, because this loop logged
#: each status every five minutes with no notion of a run taking too long.
#: The half hour of margin keeps a legitimately finishing run from being
#: re-pushed out from under itself.
RUNNING_CAP_SECONDS = 12.5 * 3600
#: A kernel that dies on startup would otherwise be re-pushed forever.
MAX_REPUSHES = 2


def source_dir(index: int) -> pathlib.Path:
    return REPO / "kaggle" / f"ctropicalis_atlas_{index}"


def check_hung(index: int, state: dict[str, object], current: str) -> None:
    """Re-push a kernel that has been RUNNING past Kaggle's execution cap."""
    seen = state.setdefault("running_since", {})
    tries = state.setdefault("repushes", {})
    key, now = str(index), time.time()
    if current != "RUNNING":
        seen.pop(key, None)       # a terminal or queued status resets the clock
        return
    if key not in seen:
        seen[key] = now
        return
    stuck = now - float(seen[key])
    if stuck < RUNNING_CAP_SECONDS:
        return
    done = int(tries.get(key, 0))
    if done >= MAX_REPUSHES:
        log(f"atlas {index}: RUNNING {stuck / 3600:.1f}h, past the "
            f"{RUNNING_CAP_SECONDS / 3600:.1f}h cap, already re-pushed {done} "
            "times; leaving it alone for a human")
        return
    log(f"atlas {index}: RUNNING {stuck / 3600:.1f}h, past the "
        f"{RUNNING_CAP_SECONDS / 3600:.1f}h cap; re-pushing")
    if run(["kaggle", "kernels", "push", "-p", str(source_dir(index))]):
        tries[key] = done + 1
        seen[key] = now
        log(f"atlas {index}: re-pushed ({tries[key]} of {MAX_REPUSHES})")
    else:
        log(f"atlas {index}: re-push failed; retrying next pass")


#: runs each kernel is registered to carry, from the frozen manifest split.
EXPECTED_RUNS = {1: 10, 2: 10, 3: 10, 4: 9}


def _runs_landed(index: int) -> set[str]:
    """Distinct run accessions this kernel produced QC rows for.

    Counted as a set across the parent directory and any repair directory,
    because a repair may legitimately re-run an accession the parent already
    wrote; counting lines would then double it and report a kernel as landed
    while the atlas was still short.
    """
    found: set[str] = set()
    for directory in [kernel_dir(index), *repair_dirs(index)]:
        path = directory / "run_qc.tsv"
        if not path.exists():
            continue
        rows = [row for row in path.read_text().splitlines() if row.strip()]
        for row in rows[1:]:
            accession = row.split("\t")[0].strip()
            if accession:
                found.add(accession)
    return found


def _rows_landed(index: int) -> int:
    """How many runs this kernel actually produced QC rows for."""
    return len(_runs_landed(index))


def _landed(index: int) -> bool:
    """A kernel has landed only with every run the manifest gave it.

    Presence of run_qc.tsv is not enough, and assuming it was would have
    produced a wrong atlas quietly. Kernel 1 was cancelled with six of its
    ten runs written and kernel 4 reported COMPLETE with six of nine, so at
    one point three of four kernels looked "landed" while the atlas held 22
    of 39 runs. Merging that would have published a 22-run atlas under a
    plan that registers 39, with nothing in the output saying so.

    A short kernel is therefore not landed. It is re-pushed, and only a
    genuine data failure -- a run ENA does not have -- justifies accepting
    fewer, which is a decision for the plan and not for this script.
    """
    return _rows_landed(index) >= EXPECTED_RUNS[index]


def merge() -> bool:
    """Merge the four kernel directories as one partition.

    They carry the label ``T`` between them, not one label each: a partition
    may span several directories, and these four are one atlas split only by
    Kaggle's twelve-hour limit, not by design. Labelling them T1..T4 would
    produce four single-partition atlases of ten runs apiece and a recurrence
    threshold that means nothing.
    """
    args: list[str] = [".venv/bin/python", "examples/merge_atlas.py"]
    for index in sorted(KERNELS):
        args += ["--partition", f"T={kernel_dir(index).relative_to(REPO)}"]
        # A repair carries the same label: it is the same atlas, split only
        # by which runs ENA refused on the day.
        for directory in repair_dirs(index):
            if (directory / "run_qc.tsv").exists():
                args += ["--partition", f"T={directory.relative_to(REPO)}"]
    args += ["--out-dir", str(MERGED.relative_to(REPO))]
    return run(args)


def architecture_test() -> bool:
    # merge_atlas.py writes atlas_<LABEL>.windows.tsv.gz per partition and
    # atlas_windows.tsv.gz combined. The per-partition file is the one the
    # negative controls were run on, and with a single partition the two hold
    # the same rows; it is named explicitly rather than globbed, because a
    # glob here would silently pick whichever sorted first.
    windows = MERGED / "atlas_T.windows.tsv.gz"
    if not windows.exists():
        log(f"no merged windows table at {windows}")
        return False
    args = [
        ".venv/bin/python", "examples/loh_architecture_predicts_loss.py",
        "--atlas", str(windows.relative_to(REPO)),
        "--manifest", "data/keighley2022_cohort.tsv",
        "--results", str(COHORT_RESULTS.relative_to(REPO)),
        "--bootstrap", "2000",
        "--json", "data/validation/loh_architecture/ctropicalis.json",
    ]
    return run(args)


def verdict(payload: dict[str, object]) -> tuple[str, str]:
    """Return (verdict, reason) for an architecture-test payload.

    Separated from printing so it can be tested. The three outcomes are the
    ones plan v1.16 registered before the data, and the order of the checks
    is part of the registration: the window count is examined first, because
    a degenerate predictor produces a difference of zero that is
    indistinguishable from a null unless the window count is read before it.
    """
    testable = payload.get("testable") or {}
    observations_block = payload.get("observations") or {}
    windows = testable.get("distinct_windows_the_loci_fall_in")  # type: ignore[union-attr]
    observations = observations_block.get("locus_observations")  # type: ignore[union-attr]

    if windows is None or windows < MIN_WINDOWS:
        return "not_evaluable", (
            f"fewer than {MIN_WINDOWS} distinct windows ({windows}). The "
            "predictor has no variance, so any difference it reports is "
            "empty. This is not a null result and must not be reported as one."
        )
    if observations is None or observations < MIN_OBSERVATIONS:
        return "not_evaluable", (
            f"fewer than {MIN_OBSERVATIONS} covered locus observations "
            f"({observations})."
        )
    return "evaluable", (
        "the registered primary and its interval stand as reported"
    )


def report() -> None:
    """Print the window count before anything else, as v1.16 requires."""
    path = REPO / "data" / "validation" / "loh_architecture" / "ctropicalis.json"
    if not path.exists():
        log("no architecture-test output to report yet")
        return
    payload = json.loads(path.read_text())
    testable = payload.get("testable") or {}
    log(
        "distinct windows the loci fall in: "
        f"{testable.get('distinct_windows_the_loci_fall_in')}"
    )
    observations = payload.get("observations") or {}
    log(f"covered locus observations: {observations.get('locus_observations')}")
    outcome, reason = verdict(payload)
    if outcome == "not_evaluable":
        log(f"NOT EVALUABLE under plan v1.16: {reason}")
    else:
        log(reason)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--once", action="store_true",
                        help="a single pass, for an external scheduler")
    parser.add_argument("--interval", type=int, default=300)
    parser.add_argument("--report-only", action="store_true",
                        help="print the registered read-order and exit")
    args = parser.parse_args(argv)

    if args.report_only:
        report()
        return 0

    while True:
        state = load_state()
        downloaded = set(state["downloaded"])  # type: ignore[arg-type]

        for index, kernel in sorted(KERNELS.items()):
            if index in downloaded or _landed(index):
                downloaded.add(index)
                continue
            current = status(kernel)
            log(f"atlas {index}: {current}")
            check_hung(index, state, current)
            # A repair is fetched whenever it is terminal, regardless of the
            # parent's status, and into its own directory. Its rows then count
            # towards the parent through _runs_landed.
            for repair, directory in zip(
                REPAIRS.get(index) or [], repair_dirs(index), strict=True
            ):
                repair_status = status(repair)
                log(f"{repair.rsplit('-', 2)[-1] if 'repair-' in repair else 'repair'}"
                    f" for atlas {index}: {repair_status}")
                if repair_status in TERMINAL:
                    download(repair, directory)
            if current in TERMINAL and download(kernel, kernel_dir(index)):
                # Only a kernel that produced run_qc.tsv counts as downloaded.
                # An ERROR kernel's output is fetched for diagnosis but must
                # NOT be marked done: marking it would skip the re-pushed
                # kernel's real output forever, and because the merge gate
                # waits on run_qc.tsv the loop would then block for good.
                # Observed on atlas 3, whose ten runs all failed with "no
                # FASTQ URLs" from an ENA metadata outage.
                if _landed(index):
                    downloaded.add(index)
                else:
                    log(
                        f"atlas {index}: output fetched with "
                        f"{_rows_landed(index)} of {EXPECTED_RUNS[index]} "
                        "runs; left unmarked so a re-push is picked up"
                    )

        state["downloaded"] = sorted(downloaded)
        save_state(state)

        landed = [n for n in KERNELS if _landed(n)]
        if len(landed) == len(KERNELS):
            if not state["merged"]:
                log(f"all {len(KERNELS)} kernels landed; merging")
                if merge():
                    state["merged"] = True
                    save_state(state)
            if state["merged"] and not state["tested"]:
                if architecture_test():
                    state["tested"] = True
                    save_state(state)
                report()
                return 0
        else:
            log(f"{len(landed)} of {len(KERNELS)} kernels landed")

        try:
            HEARTBEAT.write_text(
                time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + "\n"
            )
        except OSError as exc:  # never let observability kill the integration
            log(f"heartbeat not written: {exc}")

        if args.once:
            return 0
        time.sleep(args.interval)


if __name__ == "__main__":
    sys.exit(main())
