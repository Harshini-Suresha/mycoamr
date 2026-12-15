"""Call the Scott serial isolates needed by the replication protocol.

    python examples/call_scott_serial.py [--workers 2] [--limit N] [--dry-run]

Implements the calling arm of
``data/validation/scott_replication_protocol.md`` exactly: per isolate,
``make_real_vcf.sh <RUN> <WORK> 7000000`` (uniform 7M-pair cap), then a
coverage BED of 10 kb windows with ≥80% of bases at ≥10× derived from
``samtools depth -a`` (the same rule the Ford Kaggle batches used), so
`examples/scott_buffering_replication.py` can consume the results with
the cohort machinery. The truth-case isolate SRR33436583 (120) is
called first. Runs already present in the results directory are
skipped, so the command is resumable across interruptions.

The make_real_vcf.sh script is copied to a frozen path first: bash
reads scripts incrementally, and editing a script mid-run corrupts
the in-flight execution (see the warning in that file).
"""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from mycoamr.variants import from_depth

TRUTH_RUN = "SRR33436583"


def usable_serial_runs(manifest: Path) -> list[str]:
    """First+last run per serial case with numeric SMG at both ends, + truth case."""
    rows = list(csv.DictReader(manifest.open(encoding="utf-8"), delimiter="\t"))
    by_case: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_case[row["case"]].append(row)

    def smg(row: dict) -> float | None:
        try:
            return float(row["mean_flc_smg"])
        except (TypeError, ValueError):
            return None

    selected: list[str] = [TRUTH_RUN]
    for case in sorted(by_case, key=int):
        group = by_case[case]
        if len(group) < 2:
            continue
        if smg(group[0]) is None or smg(group[-1]) is None:
            continue
        for run in (group[0]["run_accession"], group[-1]["run_accession"]):
            if run not in selected:
                selected.append(run)
    return selected


def write_coverage_bed(bam: Path, out: Path, work: Path) -> None:
    contig_lengths: dict[str, int] = {}
    fai = work / "ref" / "calb.fa.fai"
    if fai.exists():
        for line in fai.read_text(encoding="utf-8").splitlines():
            parts = line.split("\t")
            if len(parts) >= 2:
                contig_lengths[parts[0]] = int(parts[1])
    proc = subprocess.Popen(
        ["samtools", "depth", "-a", str(bam)],
        stdout=subprocess.PIPE,
        text=True,
    )
    assert proc.stdout is not None
    regions = from_depth(
        proc.stdout,
        window_size=10_000,
        min_depth=10,
        min_fraction=0.8,
        contig_lengths=contig_lengths or None,
    )
    proc.wait()
    if proc.returncode != 0:
        raise RuntimeError(f"samtools depth failed for {bam}")
    with out.open("w", encoding="utf-8") as handle:
        for chrom in sorted(regions):
            for start, end in regions[chrom]:
                handle.write(f"{chrom}\t{start}\t{end}\n")


def prefetch_fastqs(run: str, work: Path) -> None:
    """Fetch ENA FASTQs over HTTPS with resume before calling the pipeline.

    make_real_vcf.sh fetches over FTP with a single curl and reuses any
    non-empty partial file; FTP transfers here die with curl rc=18
    mid-file. Pre-fetching complete, gzip-valid files into the same
    reads/ directory makes the pipeline skip its fetch entirely.
    """
    import urllib.request

    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession="
        + run
        + "&result=read_run&fields=fastq_ftp&format=tsv"
    )
    text = urllib.request.urlopen(url, timeout=120).read().decode()
    paths: list[str] = []
    for line in text.strip().splitlines()[1:]:
        for token in line.replace(";", "\t").split("\t"):
            if token.startswith("ftp.sra.ebi.ac.uk/") and token.endswith(".fastq.gz"):
                paths.append(token)
    if not paths:
        raise RuntimeError(f"no FASTQ URLs for {run} from ENA")
    reads = work / "reads"
    reads.mkdir(parents=True, exist_ok=True)
    for path in paths:
        dest = reads / Path(path).name
        if dest.exists():
            check = subprocess.run(
                ["gzip", "-t", str(dest)], capture_output=True, check=False
            )
            if check.returncode == 0:
                continue
        proc = subprocess.run(
            [
                "curl", "-sL", "--retry", "5", "--retry-all-errors",
                "--max-time", "3600", "-C", "-",
                "-o", str(dest), f"https://{path}",
            ],
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"FASTQ fetch rc={proc.returncode} for {path}")
        check = subprocess.run(
            ["gzip", "-t", str(dest)], capture_output=True, check=False
        )
        if check.returncode != 0:
            raise RuntimeError(f"FASTQ gzip invalid after fetch: {dest}")


def call_one(run: str, work: Path, results: Path, frozen_script: Path) -> str:
    vcf_out = results / f"{run}.csq.vcf"
    bed_out = results / f"{run}.cov.bed"
    if vcf_out.exists() and bed_out.exists():
        return f"{run}: skipped (already called)"
    align = work / "align"
    align.mkdir(parents=True, exist_ok=True)
    try:
        prefetch_fastqs(run, work)
    except Exception as exc:
        return f"{run}: PREFETCH FAILED {type(exc).__name__}: {exc}"
    log_path = work / f"call_{run}.log"
    with log_path.open("w", encoding="utf-8") as log:
        proc = subprocess.run(
            ["bash", str(frozen_script), run, str(work), "7000000"],
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    if proc.returncode != 0:
        return f"{run}: FAILED rc={proc.returncode} (see {log_path})"
    src_vcf = align / f"{run}.csq.vcf"
    shutil.copyfile(src_vcf, vcf_out)
    write_coverage_bed(align / f"{run}.bam", bed_out, work)
    return f"{run}: done -> {vcf_out}"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=Path("data/scott2026_cohort.tsv"))
    parser.add_argument(
        "--work", type=Path, default=Path("data/scott2026/calling")
    )
    parser.add_argument(
        "--results", type=Path, default=Path("data/scott2026/calling/results")
    )
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--limit", type=int, default=0, help="call at most N runs (0 = all)")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    runs = usable_serial_runs(args.manifest)
    if args.limit:
        runs = runs[: args.limit]
    print(f"{len(runs)} runs selected (truth case first)")
    for run in runs:
        print(f"  {run}")
    if args.dry_run:
        return 0

    args.work.mkdir(parents=True, exist_ok=True)
    args.results.mkdir(parents=True, exist_ok=True)
    frozen = Path("/tmp/frozen_make_real_vcf.sh")
    shutil.copyfile("examples/make_real_vcf.sh", frozen)

    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futures = {
            pool.submit(call_one, run, args.work, args.results, frozen): run
            for run in runs
        }
        for future in as_completed(futures):
            print(future.result(), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
