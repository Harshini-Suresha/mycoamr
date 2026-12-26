"""Trace every atlas number in the manuscript to a committed table and its code.

Closes the ROADMAP item "Archive both the atlas tables and the code that
produces each result". Archiving a table is not enough on its own: a reader
who meets "998 observed polymorphic windows vs null mean 1430.9" needs to
know which file that came from and which script wrote it, without reading
the whole repository to find out.

The claim-to-artifact mapping below is curated, because deciding which table
backs which sentence takes judgement. Everything else is computed: hashes,
sizes, row counts and whether the file is committed. A claim whose artifact
is missing or untracked is reported as a gap rather than quietly skipped, so
this script fails loudly if the archive regresses.

Usage::

    python examples/atlas_provenance.py --out data/validation
    python examples/atlas_provenance.py --check    # exit 1 on any gap
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import subprocess
from pathlib import Path

#: claim -> (artifacts that back it, script that produced them)
#:
#: Scripts are repository-relative. Where a result comes from a library
#: module rather than a script, the module is named instead.
CLAIMS: tuple[tuple[str, tuple[str, ...], str], ...] = (
    (
        (
            "Capability rows re-derived from source: MycoSNP-NF ships "
            "sample_ploidy 1 and a 0.8 alt-fraction filter, correcting a "
            "Table 2 row that was wrong in our favour; TheiaEuk calls snippy "
            "4.6.0, and snippy reports 0 heterozygous of 27,355 calls while "
            "emitting 135,987 of 169,048 heterozygous pre-filter"
        ),
        (
            "data/validation/workflow_ploidy_verification.md",
            ("data/validation/genotype_benchmarks/"
            "snippy_genotype_measurement.corrected.json"),
            ("data/validation/genotype_benchmarks/"
            "mycosnp_attempt4_inconclusive.json"),
        ),
        ("data/validation/genotype_benchmarks/"
        "mycoamr-snippy-genotype-benchmark.log"),
    ),
    (
        (
            "Truth set: 14 rows, 2 TP / 0 FP / 0 FN / 4 TN, precision and "
            "recall 1.000 with a Wilson 95% interval of 0.34-1.00; ablation "
            "dropping the conflict rule holds recall and halves precision "
            "to 0.500, F1 1.000 to 0.667"
        ),
        (
            "data/validation/truth_report_complete.json",
            "data/validation/truth_report_complete.md",
        ),
        "examples/truth_set_report.py",
    ),
    (
        (
            "ERG11 average precision, post hoc companion to v1.28: ESM-2 "
            "0.2675 against a no-skill floor of 0.2182, position-only "
            "baseline 0.8651"
        ),
        (
            "data/validation/erg11_auprc.json",
            "data/validation/erg11_auprc.md",
        ),
        "examples/erg11_auprc.py",
    ),
    (
        (
            "Buffered prevalence across all 285 resistance observations in "
            "157 isolates: 121 (42.5%) retain a wild-type copy, 120 (42.1%) "
            "do not, 44 (15.4%) uncertain"
        ),
        (
            "data/validation/buffered_prevalence.json",
            "data/validation/buffered_prevalence.md",
        ),
        "examples/buffered_prevalence.py",
    ),
    (
        (
            "Union-denominator bias: DeepVariant vs FreeBayes agree at 94.480% "
            "on shared sites but 15.444% over the union, shared being 16.3% of "
            "it; posterior confidence 0.9585 / 0.9833 / 0.9921 by caller count"
        ),
        (
            "data/validation/orthogonal_union_concordance_genome_wide.md",
            "data/validation/orthogonal_union_concordance_panel.md",
        ),
        "examples/orthogonal_union_concordance.py",
    ),
    (
        (
            "Caller sensitivity, registered v1.27: bcftools against FreeBayes "
            "on one BAM, 57,791 shared SNVs, buffering call flips at 48, "
            "discordance 0.0008; verdict NEGATIVE"
        ),
        (
            "data/validation/caller_sensitivity.json",
            "data/validation/caller_sensitivity.md",
        ),
        "examples/compare_caller_sensitivity.py",
    ),
    (
        (
            "FUNGAR v2.0.3 head-to-head on 8 isolates: 43 loci reported, 39 "
            "shared, 4 FUNGAR-only, 8 mycoamr-only; labelled subset n=4 ties "
            "at 2 TP / 0 FP / 0 FN / 2 TN"
        ),
        (
            "data/validation/fungar_benchmark.json",
            "data/validation/fungar_benchmark.md",
            "data/validation/fungar_benchmark_protocol.md",
        ),
        "examples/fungar_benchmark_report.py",
    ),
    (
        (
            "ChroQueTas v1.0.1 on MEGAHIT assemblies of 4 isolates: 0 of 44 "
            "protein-isolate combinations scored, insertion guard tripped by "
            "the terminal stop codon"
        ),
        (
            "data/validation/chroqueta_assembly_comparison.json",
            "data/validation/chroqueta_assembly_comparison.md",
        ),
        "notes/chroqueta-scope.md steps 1-4 (local rerun)",
    ),
    (
        (
            "LOH mean tract length fits at 100 kb in 6/6 held-out folds, never "
            "the assumed 1 Mb; 0.115 nats/window gain, 385 of 113,680 windows "
            "(0.34%) change call"
        ),
        (
            "data/validation/loh_tract_length.json",
            "data/validation/loh_tract_length.md",
        ),
        "examples/loh_tract_length.py",
    ),
    (
        "90 logged runs, 81 usable at >=90% coverage (A 42/45, B 39/45)",
        (
            "data/atlas_merged/atlas_summary.md",
            "data/atlas_merged/run_qc_A.tsv",
            "data/atlas_merged/run_qc_B.tsv",
            "data/validation/atlas_partition_manifest.tsv",
        ),
        "examples/merge_atlas.py (partitions from examples/run_atlas_continuation.py)",
    ),
    (
        "115,103 merged window rows",
        ("data/atlas_merged/atlas_windows.tsv.gz",),
        "examples/merge_atlas.py",
    ),
    (
        (
            "1,432 recurrent windows (n_runs >= 5), median LOH rate 3.8%; "
            "2 windows >= 90% LOH; 21 overlapping panel genes. NOTE: the "
            "manuscript's 1,432 and 3.8% are BEFORE the mappability "
            "withholding; the committed table and summary hold the figures "
            "after it, 1,405 windows and 3.7%, because 1,432 - 27 = 1,405. "
            "Both are correct and the manuscript states the withholding "
            "separately, but a reader comparing the two directly would "
            "otherwise read a mismatch. The panel-overlap count, 21, is the "
            "same either way, as all 21 panel windows were retained."
        ),
        (
            "data/atlas_merged/atlas_recurrent_windows.tsv",
            "data/atlas_merged/atlas_summary.md",
        ),
        "examples/merge_atlas.py",
    ),
    (
        (
            "27 of 1,432 recurrent windows withheld as mappability-suspect, "
            "taking windows at >= 70% LOH from 11 to 0"
        ),
        ("data/atlas_merged/atlas_mappability_suspect_windows.tsv",),
        "examples/merge_atlas.py",
    ),
    (
        "590 of 814 A-discovery candidates (72.5%) replicate in held-out B",
        (
            "data/validation/atlas_holdout_ab.md",
            "data/validation/atlas_holdout_ab.json",
        ),
        "examples/heldout_atlas_validation.py",
    ),
    (
        "Pilot held-out replication (superseded by the frozen A/B analysis)",
        (
            "data/validation/atlas_holdout_pilot.md",
            "data/validation/atlas_holdout_pilot.json",
        ),
        "examples/heldout_atlas_validation.py",
    ),
    (
        (
            "Partition-A primary: 814 observed vs null mean 1367.0, "
            "two-sided p = 0.002 at B=1,000; panel enrichment p = 0.52"
        ),
        (
            "data/validation/atlas_negative_controls_A.md",
            "data/validation/atlas_negative_controls_A.json",
            "data/validation/atlas_negative_controls_protocol.md",
        ),
        "examples/atlas_negative_controls.py",
    ),
    (
        (
            "Partition-A B=10,000 sensitivity: 814 vs null mean 1366.9, "
            "p = 0.0002; panel enrichment p = 0.54"
        ),
        (
            "data/validation/atlas_negative_controls_A10k.md",
            "data/validation/atlas_negative_controls_A10k.json",
        ),
        "examples/atlas_negative_controls.py",
    ),
    (
        (
            "Full-atlas descriptive re-run: 998 observed vs null mean 1430.9, "
            "p = 0.002 (B=1,000) and 0.0002 (B=10,000); panel enrichment "
            "p = 0.61"
        ),
        (
            "data/validation/atlas_negative_controls_full.md",
            "data/validation/atlas_negative_controls_full.json",
            "data/validation/atlas_negative_controls_full10k.md",
            "data/validation/atlas_negative_controls_full10k.json",
        ),
        "examples/atlas_negative_controls.py",
    ),
    (
        "Coverage-quartile stratification (11/11/10/10 runs)",
        (
            "data/validation/atlas_negative_controls_A10k_stratified.md",
            "data/validation/atlas_negative_controls_A10k_stratified.json",
        ),
        "examples/atlas_negative_controls.py",
    ),
    (
        (
            "Covariate-matched null mean 1254.6 (observed 814, p = 0.0002); "
            "panel enrichment p = 0.67; block permutation null mean 1222.4"
        ),
        (
            "data/validation/atlas_negative_controls_A10k_stratified_gc_matched.md",
            "data/validation/atlas_negative_controls_A10k_stratified_gc_matched.json",
            "data/validation/atlas_negative_controls_A10k_stratified_gc_matched_v2.md",
            "data/validation/atlas_negative_controls_A10k_stratified_gc_matched_v2.json",
        ),
        "examples/atlas_negative_controls.py",
    ),
    (
        (
            "Cross-sectional candidate (v1.13): PRJNA865384, 83 C. tropicalis "
            "runs all with public FASTQ, 77 aliases matching the paper's "
            "isolate IDs; 2 of 9 requirements blocking"
        ),
        (
            (
                "data/validation/cross_sectional_candidate/"
                "ctropicalis_candidate.json"
            ),
        ),
        "examples/cross_sectional_candidate_ctropicalis.py",
    ),
    (
        (
            "Repeat-aware nulls (v1.12): annotated-repeat match null mean "
            "1365.4 (obs/exp 0.596) and five-way match 1226.0 (0.664), "
            "observed 814, p = 0.0002 for both"
        ),
        (
            (
                "data/validation/"
                "atlas_negative_controls_A10k_stratified_gc_matched_v3_repeat.md"
            ),
            (
                "data/validation/atlas_negative_controls_A10k_stratified"
                "_gc_matched_v3_repeat.json"
            ),
        ),
        "examples/atlas_negative_controls.py",
    ),
    (
        (
            "Block-size sensitivity: null mean 1225.7 at 3 windows and "
            "1209.7 at 10 windows (observed 814, p = 0.0002 for both)"
        ),
        (
            (
                "data/validation/"
                "atlas_negative_controls_A10k_stratified_gc_matched_v2_bs3.md"
            ),
            (
                "data/validation/"
                "atlas_negative_controls_A10k_stratified_gc_matched_v2_bs3.json"
            ),
            (
                "data/validation/"
                "atlas_negative_controls_A10k_stratified_gc_matched_v2_bs10.md"
            ),
            (
                "data/validation/"
                "atlas_negative_controls_A10k_stratified_gc_matched_v2_bs10.json"
            ),
        ),
        "examples/atlas_negative_controls.py",
    ),
    (
        "94-run descriptive expansion (partitions C, D, E)",
        (
            "data/atlas_expansion_merged/atlas_windows.tsv.gz",
            "data/atlas_expansion_merged/atlas_summary.md",
            "data/atlas_expansion_merged/atlas_recurrent_windows.tsv",
            "data/validation/atlas_expansion_manifest.tsv",
            "data/validation/atlas_expansion_e_manifest.tsv",
        ),
        "examples/merge_atlas.py (partitions from examples/run_atlas_continuation.py)",
    ),
    (
        (
            "83 C. tropicalis isolates joined to ENA runs; "
            "17 non-susceptible, 11 resistant, matching Keighley et al.'s "
            "own counts"
        ),
        (
            "data/keighley2022_ctropicalis_mic.tsv",
            "data/keighley2022_cohort.tsv",
        ),
        "examples/build_ctropicalis_mic_table.py",
    ),
    (
        (
            "15 C. tropicalis panel genes located in ASM633v3, 14 confirmed "
            "against Table S3, 3 reachable only through a locus tag"
        ),
        ("data/reference/ctropicalis_panel_loci.tsv",),
        "examples/make_ctropicalis_panel_loci.py",
    ),
    (
        (
            "cross-sectional replication endpoint, v1.13 (unbuffered count "
            "vs log2 fluconazole MIC, 52-isolate survey frame and all 83)"
        ),
        (
            "data/validation/ctropicalis_cross_sectional.md",
            "data/validation/ctropicalis_cross_sectional.json",
        ),
        (
            "examples/cross_sectional_endpoint.py "
            "(VCFs from kaggle/make_ctropicalis_kernels.py, "
            "integrated by kaggle/watch_ctropicalis.py)"
        ),
    ),
)


def sha256_committed(rel: str) -> tuple[str, str]:
    """SHA-256 of the file's *committed* bytes, with the source used.

    Not the working copy. This repository sets ``core.autocrlf=input`` and
    several atlas tables were written with CRLF line endings, so git stores
    LF while the file on disk has CRLF; ``git diff`` hides the difference.
    Hashing the working copy would publish a digest that nobody could
    reproduce from a fresh clone, which defeats the point of recording one.
    The index is preferred over HEAD so a table staged in the same commit as
    this report is hashed as it will be committed.
    """
    for spec, label in ((f":{rel}", "index"), (f"HEAD:{rel}", "HEAD")):
        result = subprocess.run(
            ["git", "cat-file", "blob", spec],
            capture_output=True,
            check=False,
        )
        if result.returncode == 0:
            return hashlib.sha256(result.stdout).hexdigest(), label
    digest = hashlib.sha256()
    path = Path(rel)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest(), "working copy (NOT COMMITTED)"


def row_count(path: Path) -> int | None:
    """Data rows, header excluded. None for anything but a table."""
    name = path.name
    if not (name.endswith(".tsv") or name.endswith(".tsv.gz")):
        return None
    opener = gzip.open if name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:  # type: ignore[operator]
        total = sum(1 for _ in handle)
    return max(0, total - 1)


def tracked(paths: list[str]) -> set[str]:
    """Which of these paths git has under version control."""
    if not paths:
        return set()
    result = subprocess.run(
        ["git", "ls-files", "--", *paths],
        capture_output=True,
        text=True,
        check=False,
    )
    return {line for line in result.stdout.splitlines() if line}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("data/validation"))
    parser.add_argument(
        "--check",
        action="store_true",
        help="exit non-zero if any claimed artifact is missing or untracked",
    )
    parser.add_argument(
        "--allow-missing",
        action="append",
        default=[],
        metavar="PATH",
        help=(
            "artifact expected to be pending (e.g. outputs of kernels still "
            "running); reported as PENDING and excluded from gaps. Repeatable."
        ),
    )
    args = parser.parse_args()

    every = [a for _, artifacts, _ in CLAIMS for a in artifacts]
    under_git = tracked(every)

    entries: list[dict[str, object]] = []
    gaps: list[str] = []
    for claim, artifacts, producer in CLAIMS:
        files: list[dict[str, object]] = []
        for rel in artifacts:
            path = Path(rel)
            if not path.exists():
                if rel in args.allow_missing:
                    files.append({"path": rel, "status": "PENDING (allowed)"})
                    continue
                gaps.append(f"{rel}: missing from the working tree")
                files.append({"path": rel, "status": "MISSING"})
                continue
            if rel not in under_git:
                gaps.append(f"{rel}: present but not tracked by git")
            digest, source = sha256_committed(rel)
            files.append(
                {
                    "path": rel,
                    "status": "tracked" if rel in under_git else "UNTRACKED",
                    "bytes": path.stat().st_size,
                    "sha256": digest,
                    "sha256_of": source,
                    "rows": row_count(path),
                }
            )
        entries.append({"claim": claim, "producer": producer, "artifacts": files})

    report = {
        "claims": len(CLAIMS),
        "artifacts": len(set(every)),
        "gaps": gaps,
        "entries": entries,
        "note": (
            "The claim-to-artifact mapping is curated; hashes, sizes, row "
            "counts and tracked status are computed. Hashes are of the "
            "COMMITTED bytes (git index, else HEAD), not the working copy: "
            "core.autocrlf=input means several atlas tables sit on disk with "
            "CRLF while git stores LF, so a working-copy digest would not "
            "reproduce from a clone. Row counts are read from the working "
            "copy and are unaffected by line endings."
        ),
    }

    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "atlas_provenance.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )

    lines = [
        "# Atlas provenance: every number to a committed table and its code",
        "",
        (
            "Generated by `examples/atlas_provenance.py`. The mapping from "
            "claim to artifact is curated; hashes, sizes, row counts and "
            "tracked status are computed. Run with `--check` to fail if any "
            "claimed artifact goes missing or untracked."
        ),
        "",
        f"- Claims traced: {len(CLAIMS)}",
        f"- Distinct artifacts: {len(set(every))}",
        f"- Gaps: {len(gaps) if gaps else 'none'}",
        "",
    ]
    if gaps:
        lines += ["**Gaps**", ""] + [f"- {g}" for g in gaps] + [""]
    for entry in entries:
        lines += [
            f"## {entry['claim']}",
            "",
            f"Produced by `{entry['producer']}`.",
            "",
            "| artifact | status | rows | bytes | sha256 (committed) |",
            "|---|---|---:|---:|---|",
        ]
        for f in entry["artifacts"]:  # type: ignore[index]
            rows = f.get("rows")
            lines.append(
                f"| `{f['path']}` | {f['status']} | "
                f"{rows if rows is not None else '-'} | "
                f"{f.get('bytes', '-')} | `{str(f.get('sha256', '-'))[:16]}…` |"
            )
        lines.append("")
    lines += [str(report["note"]), ""]
    (args.out / "atlas_provenance.md").write_text("\n".join(lines), encoding="utf-8")

    print(f"{len(CLAIMS)} claims, {len(set(every))} artifacts")
    if gaps:
        print(f"  {len(gaps)} gap(s):")
        for gap in gaps:
            print(f"    {gap}")
        if args.check:
            return 1
    else:
        print("  no gaps: every claimed artifact exists and is tracked")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
