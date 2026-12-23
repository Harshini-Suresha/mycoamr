"""Run the frozen LOH-atlas continuation runs locally.

This is the local equivalent of the Kaggle continuation kernels
(``kaggle/loh_atlas_a2`` / ``kaggle/loh_atlas_b2``): identical subsampling
(uniform Park-Miller stream across both mates, seed 42, 3M-pair cap),
alignment, calling, filters and 10 kb window reduction. It exists so the
20 runs missing from the saved kernel A/B sessions can be completed
without Kaggle, resumably: a run whose window table and QC JSON already
exist is skipped.

Usage:
    python examples/run_atlas_continuation.py --partition A SRR27336629
    python examples/run_atlas_continuation.py --partition B SRR317500 ...
    python examples/run_atlas_continuation.py --missing-only

Outputs land in ``data/atlas_continuation/<PARTITION>/`` in the same
layout ``examples/merge_atlas.py`` consumes, so continuation and original
session directories merge into one partition.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import time
from collections import defaultdict

READ_PAIR_CAP = 3_000_000
WINDOW = 10_000
MIN_DEPTH = 10
MIN_FRACTION = 0.8
MIN_QUAL = 30
# Two different floors, deliberately. merge_atlas.MIN_RUN_COVERAGE = 0.90 is
# a QUALITY threshold: a run below it is still recorded in run_qc.tsv as
# provenance and excluded from "usable", which is what kept ERR570064 and
# SRR36446044 (both 0.0%) out of the merged atlas. This one is a CATASTROPHE
# floor: below it the alignment did not happen at all, whatever the exit
# codes said, so there is nothing worth writing.
#
# Set at 0.02, not the 0.50 first written here. SRR34222715 landed at 17.5%
# the same day with 52.9x mean depth, 5,729 heterozygous calls and 26 LOH
# windows -- reads that genuinely aligned, concentrated on a fraction of the
# reference, which is a real property of that isolate and not a broken pipe.
# A floor at 0.50 would have refused to write it and destroyed the QC record
# that documents why it is unusable. The merge excludes it at 0.90 regardless,
# so the only thing a high floor here buys is lost provenance. The failures
# this guard is for sat at 0.0%.
CATASTROPHIC_COVERAGE_FLOOR = 0.02
MIN_VAR_DP = 10

QC_FIELDS = [
    "run",
    "study",
    "read_pairs",
    "kept_pct",
    "mean_depth",
    "windows",
    "genome_coverage",
    "genome_bp_covered",
    "het_sites",
    "hom_sites",
    "loh_windows",
    "minutes",
]


def sh(cmd: str) -> str:
    """Run a shell command under `pipefail`, raising with its stderr."""
    # bash with pipefail, not sh: a shell pipeline reports only its LAST
    # command's status, so `bwa mem ... | samtools sort` exited 0 whenever
    # bwa died and samtools dutifully wrote a valid, nearly empty BAM. That
    # is how SRR32369684 and SRR28415511 came back as 1.6x and 6.6x with
    # 0.0% covered and no error recorded on 2026-12-23 -- a crash would have
    # been harmless; a zero that reads as a measurement is not.
    result = subprocess.run(
        f"set -o pipefail; {cmd}",
        shell=True,
        executable="/bin/bash",
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode != 0:
        raise RuntimeError(f"failed: {cmd}\n{result.stderr[-2000:]}")
    return result.stdout


def gzip_ok(path: pathlib.Path) -> bool:
    """True iff ``path`` is a complete gzip stream (footer present).

    A power loss / killed process mid-write leaves a truncated
    ``.cap.fastq.gz`` behind; existence alone must never be treated
    as completion on resume (this bit partition B, SRR538780 mate 2,
    on 2026-12-15).
    """
    try:
        sh(f"gzip -t {path}")
    except RuntimeError:
        return False
    return True


def fetch_fastq(url: str, dest: pathlib.Path, attempts: int = 6) -> None:
    """Download a mate, retrying corrupt payloads (gzip CRC check)."""
    for i in range(attempts):
        part = dest.with_name(dest.name + ".part")
        part.unlink(missing_ok=True)
        try:
            sh(
                f'curl -fLsS --retry 3 --retry-delay 5 --retry-all-errors '
                f'--max-time 2400 "{url}" -o {part}'
            )
            sh(f"gzip -t {part}")
            part.replace(dest)
            return
        except RuntimeError as err:
            part.unlink(missing_ok=True)
            if i == attempts - 1:
                raise RuntimeError(f"could not fetch a valid {url}") from err
            time.sleep(10 * (i + 1) ** 2)


def ena_fastq_urls(run: str, attempts: int = 10) -> list[str]:
    """Resolve an ENA run's FASTQ URLs (portal API, then path probing)."""
    if run.startswith("ERR"):
        stems = [f"{run[:6]}/{run[-3:]}", f"{run[:6]}/{int(run[-1]):03d}", run[:6]]
    else:
        stems = [f"{run[:6]}/{int(run[-1]):03d}", run[:6], f"{run[:6]}/{run[-3:]}"]
    api = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport"
        f"?accession={run}&result=read_run&fields=fastq_ftp&format=tsv"
    )
    for i in range(attempts):
        try:
            txt = sh(f'curl -fsS --max-time 60 "{api}"')
        except RuntimeError:
            txt = ""
        urls = [
            "https://" + u.strip()
            for u in re.split(r"[;\t\n]", txt)
            if re.fullmatch(r"ftp\.sra\.ebi\.ac\.uk/.+\.fastq\.gz", u.strip())
        ]
        if len(urls) >= 2:
            return urls
        for stem in stems:
            found = []
            for mate in (1, 2):
                url = (
                    f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{stem}/{run}/"
                    f"{run}_{mate}.fastq.gz"
                )
                probe = subprocess.run(
                    f'curl -fsI --retry 2 --connect-timeout 10 --max-time 20 "{url}"',
                    shell=True,
                    capture_output=True,
                    check=False,
                )
                if probe.returncode == 0:
                    found.append(url)
            if len(found) == 2:
                return found
        time.sleep(min(120, 5 * (i + 1) ** 2))
    raise RuntimeError(f"no FASTQ URLs for {run}")


class AtlasRunner:
    def __init__(self, ref: pathlib.Path, threads: int, work: pathlib.Path):
        self.ref = ref
        self.threads = threads
        self.work = work
        self.contig_len: dict[str, int] = {}
        # Derived from --ref, not hardcoded: the index belongs to whichever
        # reference was passed, and naming it calb.fa.fai meant --ref was
        # honoured by bwa while the contig lengths silently came from the
        # C. albicans index, or, as here, were simply missing.
        fai = ref.with_name(ref.name + ".fai")
        if not fai.exists():
            raise SystemExit(
                f"{fai} is missing; run: samtools faidx {ref}"
            )
        for line in fai.open(encoding="utf-8"):
            name, length = line.split("\t")[:2]
            self.contig_len[name] = int(length)
        self.genome_bp = sum(self.contig_len.values())

    def process(
        self, run: str, study: str, out_dir: pathlib.Path, tmp_root: pathlib.Path
    ) -> dict:
        win_out = out_dir / f"{run}.windows.tsv"
        qc_out = out_dir / f"{run}.qc.json"
        if win_out.exists() and qc_out.exists() and win_out.stat().st_size > 0:
            try:
                qc = json.loads(qc_out.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                pass  # truncated QC from a killed run: fall through and redo
            else:
                print(f"  {run}: already done, skipping", flush=True)
                return qc

        d = tmp_root / run
        d.mkdir(parents=True, exist_ok=True)
        t0 = time.time()
        try:
            for url in ena_fastq_urls(run):
                dest = d / os.path.basename(url)
                if dest.exists() and dest.stat().st_size > 0 and gzip_ok(dest):
                    continue
                dest.unlink(missing_ok=True)
                fetch_fastq(url, dest)

            r1 = d / f"{run}_1.fastq.gz"
            r2 = d / f"{run}_2.fastq.gz"
            if not r1.exists() or not r2.exists():
                raise RuntimeError(f"{run}: missing mate FASTQ after download")

            n1 = int(sh(f"gzip -dc {r1} | wc -l"))
            n2 = int(sh(f"gzip -dc {r2} | wc -l"))
            if n1 != n2 or n1 % 4:
                raise RuntimeError(f"{run}: mates not synchronised ({n1} vs {n2})")
            pairs = n1 // 4
            keep = min(10_000, max(1, int(READ_PAIR_CAP * 10_000 / pairs)))
            print(f"  {run}: {pairs:,} pairs, keeping {keep / 100:.2f}%", flush=True)
            for mate in (1, 2):
                src = d / f"{run}_{mate}.fastq.gz"
                dst = d / f"{run}_{mate}.cap.fastq.gz"
                if dst.exists() and gzip_ok(dst):
                    continue
                dst.unlink(missing_ok=True)
                sh(
                    f"gzip -dc {src} | awk -v t={keep} -v seed=42 "
                    f"'NR%4==1 {{seed=(seed*48271)%2147483647; "
                    f"keep=(seed%10000)<t}} keep' | gzip > {dst}"
                )

            bam = d / f"{run}.bam"
            sh(
                f"bwa mem -t {self.threads} -R '@RG\\tID:{run}\\tSM:{run}' "
                f"{self.ref} {d}/{run}_1.cap.fastq.gz {d}/{run}_2.cap.fastq.gz "
                f"| samtools sort -@ 2 -o {bam} -"
            )
            sh(f"samtools index {bam}")

            awk = (
                f'{{ w=int(($2-1)/{WINDOW}); k=$1"\\t"w; '
                f"if ($3>={MIN_DEPTH}) deep[k]++; tot+=$3; n++ }} "
                f'END {{ for (k in deep) {{ split(k,a,"\\t"); '
                f'print a[1]"\\t"(a[2]*{WINDOW})"\\t"((a[2]+1)*{WINDOW})"\\t"deep[k] }} '
                f'printf("MEANDEPTH %.2f\\n", tot/n) > "/dev/stderr" }}'
            )
            result = subprocess.run(
                "set -o pipefail; "
                f"samtools depth -a {bam} | awk '{awk}' | sort -k1,1 -k2,2n",
                shell=True,
                executable="/bin/bash",
                capture_output=True,
                text=True,
                check=False,
            )
            if result.returncode != 0:
                raise RuntimeError(f"{run}: depth failed\n{result.stderr[-1000:]}")
            depth = next(
                (
                    line.split()[1]
                    for line in result.stderr.splitlines()
                    if line.startswith("MEANDEPTH")
                ),
                "NA",
            )

            sh(
                f"bcftools mpileup -f {self.ref} -a AD,DP -q 20 -Q 20 -Ou {bam} "
                f"| bcftools call -mv -Ov -o {d}/raw.vcf"
            )
            sh(
                f"bcftools filter -i 'QUAL>={MIN_QUAL} && FORMAT/DP>={MIN_VAR_DP}' "
                f"-s LOWQUAL -Ov -o {d}/filt.vcf {d}/raw.vcf"
            )
            txt = sh(f"bcftools query -f '%CHROM\\t%POS\\t%FILTER[\\t%GT]\\n' {d}/filt.vcf")

            het: dict = defaultdict(int)
            hom: dict = defaultdict(int)
            for line in txt.splitlines():
                fields = line.split("\t")
                if len(fields) < 4 or fields[2] not in ("PASS", "."):
                    continue
                chrom, pos, gt = fields[0], int(fields[1]), fields[3]
                w = (pos - 1) // WINDOW
                alleles = [a for a in re.split(r"[/|]", gt) if a != "."]
                if len(alleles) >= 2 and len(set(alleles)) >= 2:
                    het[(chrom, w)] += 1
                elif len(alleles) >= 2 and len(set(alleles)) == 1 and alleles[0] != "0":
                    hom[(chrom, w)] += 1

            rows = []
            for line in result.stdout.splitlines():
                chrom, start_s, end_s, covered_s = line.split("\t")
                start, end, covered = int(start_s), int(end_s), int(covered_s)
                end = min(end, self.contig_len[chrom])
                length = end - start
                if length <= 0 or covered < MIN_FRACTION * length:
                    continue
                w = start // WINDOW
                n_het = het[(chrom, w)]
                rows.append(
                    (run, study, chrom, start, end, covered, n_het, hom[(chrom, w)], int(n_het == 0))
                )

            # Refuse before writing anything: a zero-row window file would
            # be globbed as "already done" on the next resume, and a zero
            # LOH count would merge into the atlas as a measurement rather
            # than as the absence of one.
            covered_fraction = (
                sum(row[4] - row[3] for row in rows) / self.genome_bp
                if self.genome_bp
                else 0.0
            )
            if covered_fraction < CATASTROPHIC_COVERAGE_FLOOR:
                raise RuntimeError(
                    f"{run}: only {covered_fraction:.1%} of the genome passed "
                    f"the depth floor ({len(rows)} windows); expected "
                    f">={CATASTROPHIC_COVERAGE_FLOOR:.0%}. Alignment did not happen. "
                    "Nothing written."
                )

            with win_out.open("w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh, delimiter="\t")
                writer.writerow(
                    ["run", "study", "contig", "start", "end", "covered_bp", "het", "hom", "loh"]
                )
                writer.writerows(rows)

            genome_covered = sum(row[4] - row[3] for row in rows)
            qc = {
                "run": run,
                "study": study,
                "read_pairs": pairs,
                "kept_pct": round(keep / 100, 2),
                "mean_depth": float(depth) if depth != "NA" else -1.0,
                "windows": len(rows),
                "genome_coverage": round(genome_covered / self.genome_bp, 4),
                "genome_bp_covered": genome_covered,
                "het_sites": sum(row[6] for row in rows),
                "hom_sites": sum(row[7] for row in rows),
                "loh_windows": sum(row[8] for row in rows),
                "minutes": round((time.time() - t0) / 60, 1),
            }
            qc_out.write_text(json.dumps(qc, indent=1), encoding="utf-8")
            print(
                f"  {run}: {qc['mean_depth']:.1f}x, {len(rows)} windows, "
                f"{qc['genome_coverage']:.1%} covered, {qc['het_sites']} het, "
                f"{qc['loh_windows']} LOH windows, {qc['minutes']:.1f} min",
                flush=True,
            )
            return qc
        finally:
            shutil.rmtree(d, ignore_errors=True)


def load_manifest(path: pathlib.Path) -> dict[str, tuple[str, str]]:
    manifest: dict[str, tuple[str, str]] = {}
    with path.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            manifest[row["run"]] = (row["partition"], row["study"])
    return manifest


def present_runs(root: pathlib.Path) -> set[str]:
    windows = root / "windows"
    if not windows.exists():
        return set()
    return {p.name.replace(".windows.tsv", "") for p in windows.glob("*.windows.tsv")}


def write_qc_table(out_dir: pathlib.Path) -> None:
    rows = []
    for qc_path in sorted(out_dir.glob("*.qc.json")):
        rows.append(json.loads(qc_path.read_text(encoding="utf-8")))
    rows.sort(key=lambda r: r["run"])
    with (out_dir.parent / "run_qc.tsv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=QC_FIELDS, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in QC_FIELDS})


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--partition",
        # "T" is the C. tropicalis atlas, whose kernels label their
        # partition T=; the Park-Miller subsample, cap, filters and 10 kb
        # reduction here are already identical to those kernels, so the
        # only thing that was in the way of reusing this runner for them
        # was this list.
        choices=("A", "B", "C", "D", "T"),
        required=True,
    )
    parser.add_argument("runs", nargs="*", help="run accessions (default: from manifest)")
    parser.add_argument("--missing-only", action="store_true", help="only runs absent from atlas_a/atlas_b")
    parser.add_argument("--manifest", type=pathlib.Path, default=pathlib.Path("data/validation/atlas_partition_manifest.tsv"))
    parser.add_argument("--ref", type=pathlib.Path, default=pathlib.Path("data/reference/calb.fa"))
    parser.add_argument("--out-root", type=pathlib.Path, default=pathlib.Path("data/atlas_continuation"))
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    manifest = load_manifest(args.manifest)
    selected = [r for r in args.runs]
    if args.missing_only or not selected:
        # Kaggle continuation outputs (atlas_a2/atlas_b2) are canonical once
        # downloaded; counting only atlas_a/atlas_b here would re-run the
        # 20 continuation runs this script exists to recover.
        have = present_runs(pathlib.Path("data/atlas_a")) | present_runs(pathlib.Path("data/atlas_b"))
        have |= present_runs(pathlib.Path("data/atlas_a2")) | present_runs(pathlib.Path("data/atlas_b2"))
        have |= present_runs(args.out_root / args.partition)
        selected = [
            run for run, (part, _study) in sorted(manifest.items())
            if part == args.partition and run not in have
        ]
    if not selected:
        print("nothing to do: no selected runs missing")
        return 0

    out_windows = args.out_root / args.partition / "windows"
    out_windows.mkdir(parents=True, exist_ok=True)
    tmp_root = args.out_root / args.partition / "tmp"
    tmp_root.mkdir(parents=True, exist_ok=True)
    runner = AtlasRunner(args.ref, args.threads, tmp_root)

    failures: list[str] = []
    for i, run in enumerate(selected, 1):
        if run not in manifest:
            print(f"[{i}/{len(selected)}] {run}: not in manifest, skipping", flush=True)
            failures.append(run)
            continue
        part, study = manifest[run]
        if part != args.partition:
            print(f"[{i}/{len(selected)}] {run}: manifest partition {part} != {args.partition}, skipping", flush=True)
            failures.append(run)
            continue
        print(f"[{i}/{len(selected)}] {run} ({study})", flush=True)
        try:
            runner.process(run, study, out_windows, tmp_root)
        except Exception as err:  # record and continue, mirroring the kernels
            failures.append(run)
            print(f"  FAILED: {err}", flush=True)
        write_qc_table(out_windows)

    print(f"done: failures={failures}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
