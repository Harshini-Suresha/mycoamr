#!/usr/bin/env python3
"""Collect and verify the CHIF-NET ERG11 calls produced by the Kaggle kernels.

The nine kernels in kaggle/gong_chifnet_call/ each call a batch of the 48-isolate
cohort and write {run}.erg11.vcf.gz, {run}.erg11.vcf.gz.csi, {run}.coverage.tsv
and {run}.flagstat into /kaggle/working/erg11. This script brings those files
down, checks each one against the same floors the local caller enforced, and
reports how much of the cohort is actually in hand.

It deliberately computes no genotype, no posterior and no association. v1.24 is
registered to run once, on all 48 isolates; a partial look at the calls is the
one thing that would spend the registration for nothing. The script's job ends
at "these files are sound and the cohort is complete", and it says plainly when
the cohort is not complete rather than implying the analysis may proceed.

Downloaded archives are untrusted input, so everything lands in a staging
directory first and only verified files are copied into the durable output
directory. A file that fails any check is left in staging with its reason
printed, never silently dropped and never merged in.

Usage:
    python examples/gong_collect_kaggle.py                 # verify what is present
    python examples/gong_collect_kaggle.py --fetch         # download, then verify
    python examples/gong_collect_kaggle.py --fetch --batch 3
"""

from __future__ import annotations

import argparse
import pathlib
import re
import shutil
import subprocess
import sys

REPO = pathlib.Path(__file__).resolve().parents[1]
COHORT_TSV = REPO / "data" / "gong2023" / "gong2023_erg11_cohort.tsv"
OUT = REPO / "data" / "gong2023" / "calling" / "out"
STAGING = REPO / "data" / "gong2023" / "calling" / "staging"
KAGGLE_USER = "harshinisuresha"
N_BATCHES = 9

# The floors the local caller enforced, kept identical so a Kaggle-produced
# isolate and a locally produced one are held to one standard. ERG11 is 1,587
# bases; a pileup materially shorter than that means the region was not covered
# end to end, which is how two isolates were once marked done with zero reads.
MIN_ERG11_SITES = 1500
MIN_MAPPED_READS = 1_000_000
CHR5 = "NC_032093.1"
CHR5_LEN = 1_190_845
N_CONTIGS = 8

_MAPPED = re.compile(r"^(\d+) \+ \d+ mapped \(", re.M)


def sh(cmd: list[str]) -> tuple[int, str]:
    """Run a command, returning its exit status and combined output."""
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p.returncode, (p.stdout or "") + (p.stderr or "")


def cohort() -> list[str]:
    """The 48 accessions, read from the tracked cohort file.

    Read from the file rather than restated here: the registration's claim that
    the cohort was fixed in advance is only as good as there being one place it
    is fixed, and that place is the TSV.
    """
    rows = [ln for ln in COHORT_TSV.read_text(encoding="utf-8").splitlines() if ln.strip()]
    header = rows[0].split("\t")
    # by name, not position: the accession is not the first column (strain_id
    # is), and a column added to the left of it would silently shift an index
    if "run_accession" not in header:
        raise SystemExit(f"{COHORT_TSV.name} has no run_accession column")
    i = header.index("run_accession")
    accs = [c for ln in rows[1:]
            for c in [ln.split("\t")[i].strip()] if c.startswith("SRR")]
    return sorted(set(accs))


def fetch(batches: list[int], dest: pathlib.Path) -> None:
    """Download each kernel's output into dest/b{n}, via the user's kaggle CLI."""
    if shutil.which("kaggle") is None:
        print("kaggle CLI not on PATH; install it or download the outputs by hand")
        raise SystemExit(2)
    for b in batches:
        d = dest / f"b{b}"
        d.mkdir(parents=True, exist_ok=True)
        slug = f"{KAGGLE_USER}/gong-chifnet-call-b{b}"
        print(f"  fetching {slug} -> {d.relative_to(REPO)}")
        rc, out = sh(["kaggle", "kernels", "output", slug, "-p", str(d)])
        if rc != 0:
            # A kernel that has not finished has no output yet; that is an
            # ordinary state here, not an error worth stopping the sweep for.
            first = out.strip().splitlines()[:1]
            print(f"    not available yet ({first[0][:70] if first else 'no output'})")


def check_isolate(run: str, d: pathlib.Path) -> tuple[bool, list[str]]:
    """Check one isolate's four files. Returns (ok, reasons it failed)."""
    bad: list[str] = []
    vcf = d / f"{run}.erg11.vcf.gz"
    csi = d / f"{run}.erg11.vcf.gz.csi"
    cov = d / f"{run}.coverage.tsv"
    flg = d / f"{run}.flagstat"

    for f in (vcf, csi, cov, flg):
        if not f.is_file() or f.stat().st_size == 0:
            bad.append(f"missing or empty: {f.name}")
    if bad:
        return False, bad

    # site count, read from the data lines rather than the file size -- a
    # header-only VCF is about 4 KB and passes every size test there is
    rc, out = sh(["bcftools", "view", "-H", str(vcf)])
    if rc != 0:
        bad.append("bcftools cannot read the VCF")
    else:
        sites = len([ln for ln in out.splitlines() if ln.strip()])
        if sites < MIN_ERG11_SITES:
            bad.append(f"only {sites} ERG11 sites (floor {MIN_ERG11_SITES})")

    # the VCF must be about the isolate it is named for
    rc, out = sh(["bcftools", "query", "-l", str(vcf)])
    if rc == 0:
        names = [x for x in out.split() if x]
        if names != [run]:
            bad.append(f"sample name is {names or 'absent'}, expected {run}")

    # mapped-read floor
    m = _MAPPED.search(flg.read_text(encoding="utf-8"))
    if not m:
        bad.append("flagstat has no mapped-read line")
    elif int(m.group(1)) < MIN_MAPPED_READS:
        bad.append(f"only {int(m.group(1)):,} mapped reads (floor {MIN_MAPPED_READS:,})")

    # the reference the covariate is measured against
    lines = [ln for ln in cov.read_text(encoding="utf-8").splitlines()
             if ln.strip() and not ln.startswith("#")]
    if len(lines) != N_CONTIGS:
        bad.append(f"coverage lists {len(lines)} contigs, expected {N_CONTIGS}")
    else:
        chr5 = [ln.split("\t") for ln in lines if ln.split("\t")[0] == CHR5]
        if not chr5:
            bad.append(f"coverage has no {CHR5}")
        elif int(chr5[0][2]) != CHR5_LEN:
            bad.append(f"{CHR5} length {chr5[0][2]}, expected {CHR5_LEN}")

    return not bad, bad


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fetch", action="store_true",
                    help="download the kernels' output before verifying")
    ap.add_argument("--batch", type=int, action="append",
                    help="limit --fetch to this batch; repeatable")
    args = ap.parse_args()

    runs = cohort()
    if len(runs) != 48:
        print(f"cohort file lists {len(runs)} accessions, expected 48")
        return 1

    if args.fetch:
        fetch(args.batch or list(range(1, N_BATCHES + 1)), STAGING)

    # Verify staged files and promote the sound ones; then verify everything
    # already in the durable directory, so a rerun re-checks what it kept.
    promoted, rejected = 0, []
    if STAGING.exists():
        for run in runs:
            if (OUT / f"{run}.erg11.vcf.gz").is_file():
                continue
            for d in sorted(STAGING.glob("b*/erg11")) + sorted(STAGING.glob("b*")):
                if not (d / f"{run}.erg11.vcf.gz").is_file():
                    continue
                ok, why = check_isolate(run, d)
                if ok:
                    OUT.mkdir(parents=True, exist_ok=True)
                    for suf in (".erg11.vcf.gz", ".erg11.vcf.gz.csi",
                                ".coverage.tsv", ".flagstat"):
                        shutil.copy2(d / f"{run}{suf}", OUT / f"{run}{suf}")
                    promoted += 1
                else:
                    rejected.append((run, why))
                break

    present, failing = [], []
    for run in runs:
        if not (OUT / f"{run}.erg11.vcf.gz").is_file():
            continue
        ok, why = check_isolate(run, OUT)
        (present if ok else failing).append(run if ok else (run, why))

    missing = [r for r in runs
               if not (OUT / f"{r}.erg11.vcf.gz").is_file()]

    if promoted:
        print(f"\n  promoted from staging: {promoted}")
    for run, why in rejected:
        print(f"  REJECTED {run}: {'; '.join(why)}")
    for run, why in failing:
        print(f"  FAILING IN OUT {run}: {'; '.join(why)}")

    print(f"\n  cohort:   {len(runs)}")
    print(f"  verified: {len(present)}")
    print(f"  failing:  {len(failing)}")
    print(f"  absent:   {len(missing)}")
    if missing:
        head = ", ".join(missing[:6])
        print(f"            {head}{', ...' if len(missing) > 6 else ''}")

    if len(present) == len(runs):
        print("\n  COHORT COMPLETE. All 48 isolates verified.")
        print("  v1.24 may now be run, once, per its registered rule.")
        return 0
    print(f"\n  COHORT INCOMPLETE: {len(present)} of {len(runs)} verified.")
    print("  v1.24 must not be run, and no genotype from these calls inspected,")
    print("  until every isolate is in hand. A partial look spends the")
    print("  registration and buys nothing.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
