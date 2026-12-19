"""The pre-registered cross-sectional endpoint, on the Keighley 2022 cohort.

`ANALYSIS_PLAN.md` v1.13 registers: the unbuffered resistance-variant count
against log2 fluconazole MIC, Spearman, with the isolate-cluster bootstrap.
Primary on the national-survey frame, secondary on all 83 and labelled
enrichment-affected. A failure to replicate is a reportable result.

**Why this is not `python -m mycoamr.cohort`.** That report is built for a
serial design: its primary endpoint is a within-patient change between a
baseline and an endpoint isolate, and everything hangs off
``manifest.series``. This cohort has none -- "all study isolates were the
'first' isolate recovered from the patient" -- so run against it the cohort
report truthfully says ``0 series with endpoints`` and computes no primary.
The cross-sectional quantity does appear there, as
``rho_unbuffered_vs_mic`` inside ``_confounder_sensitivity``, but that block
is labelled post hoc and outside the BH family, which is correct for the Ford
cohort and wrong here: for this cohort the same number is the registered
primary. Reporting a pre-registered endpoint out of a block headed "post hoc
sensitivity -- not pre-registered" would misstate its standing, so the
endpoint is computed here instead, from the same library functions.

Every statistic comes from ``mycoamr.cohort.stats`` unchanged:
:func:`spearman`, :func:`cluster_bootstrap` with one cluster per isolate
(each patient contributed exactly one, so the clusters are singletons and the
isolate-cluster bootstrap is the patient-cluster bootstrap), and
:func:`permutation_p` for the two-sided test.

Usage:
    python examples/cross_sectional_endpoint.py \\
        --results data/kaggle_downloads/ctropicalis_1/vcf \\
        --results data/kaggle_downloads/ctropicalis_2/vcf \\
        --out data/validation/ctropicalis_cross_sectional.md
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import sys
from collections.abc import Sequence
from typing import Any

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from mycoamr.annotate.match import ResistanceIndex
from mycoamr.cohort.manifest import Isolate, load_manifest
from mycoamr.cohort.metrics import analyse
from mycoamr.cohort.report import find_coverage, find_vcf, read_depths
from mycoamr.cohort.stats import (
    cluster_bootstrap,
    permutation_p,
    spearman,
)
from mycoamr.databases import fungamr

REPO = pathlib.Path(__file__).resolve().parents[1]
SPECIES = "Candida tropicalis"
#: ASM633v3, measured from the FASTA this cohort is called against.
GENOME_BP = 14_630_139
MANIFEST = REPO / "data" / "keighley2022_cohort.tsv"

#: The registered frames. The primary is a reconstruction of the paper's
#: "50 from two national Australian surveys", which Table S1 does not let us
#: recover exactly; see ANALYSIS_DEVIATIONS.md, 2026-12-19.
PRIMARY_FRAME = "national_survey"
FRAMES: dict[str, tuple[str, ...]] = {
    "primary_national_survey": (PRIMARY_FRAME,),
    "secondary_all_isolates": ("national_survey", "australia_other", "enriched"),
}


def plan_sha256() -> str | None:
    plan = REPO / "ANALYSIS_PLAN.md"
    if not plan.exists():
        return None
    return hashlib.sha256(plan.read_bytes()).hexdigest()


def frame_of(isolate: Isolate, frames: dict[str, str]) -> str:
    return frames.get(isolate.run, "")


def read_frames(path: pathlib.Path) -> dict[str, str]:
    """``run_accession -> survey_frame`` from the manifest's extra column."""
    import csv

    with path.open(newline="") as fh:
        return {
            row["run_accession"]: row.get("survey_frame", "")
            for row in csv.DictReader(fh, delimiter="\t")
        }


def endpoint(
    rows: Sequence[tuple[str, float, float]],
    *,
    label: str,
) -> dict[str, Any]:
    """Spearman, isolate-cluster bootstrap and permutation p for one frame.

    ``rows`` is ``(run, unbuffered, log2_mic)``. Each isolate is its own
    cluster, so :func:`cluster_bootstrap` is given one single-pair group per
    isolate: that is the isolate-cluster bootstrap the plan registers, and
    using the clustered function rather than the plain one keeps the code
    honest about which unit is being resampled even where the two coincide.
    """
    unbuffered = [r[1] for r in rows]
    log2_mic = [r[2] for r in rows]
    rho = spearman(unbuffered, log2_mic) if len(rows) >= 3 else float("nan")
    grouped = [[(r[1], r[2])] for r in rows]
    boot = cluster_bootstrap(grouped)
    return {
        "label": label,
        "endpoint": "unbuffered resistance-variant count vs log2 fluconazole MIC",
        "n": len(rows),
        "rho": None if math.isnan(rho) else rho,
        "p": permutation_p(unbuffered, log2_mic) if len(rows) >= 3 else None,
        "ci": boot["ci"],
        "ci_unit": boot["unit"],
        "ci_valid_resamples": boot["n_valid"],
        "unbuffered_values": sorted({int(u) for u in unbuffered}),
        "distinct_mic_values": len({round(m, 6) for m in log2_mic}),
        "test": "two-sided permutation, 10,000 permutations",
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=pathlib.Path, action="append", required=True)
    parser.add_argument("--depths", type=pathlib.Path, action="append", default=None)
    parser.add_argument("--manifest", type=pathlib.Path, default=MANIFEST)
    parser.add_argument(
        "--out",
        type=pathlib.Path,
        default=REPO / "data/validation/ctropicalis_cross_sectional.md",
    )
    parser.add_argument("--json", type=pathlib.Path, default=None)
    args = parser.parse_args(argv)

    isolates = load_manifest(args.manifest)
    frames = read_frames(args.manifest)
    records, _ = fungamr.load()
    index = ResistanceIndex(list(records), species=SPECIES)

    depth_paths = args.depths
    if depth_paths is None:
        depth_paths = [
            r.parent / "depths.tsv"
            for r in args.results
            if (r.parent / "depths.tsv").exists()
        ] or None
    depths = read_depths(depth_paths) if depth_paths else {}

    analysed: dict[str, Any] = {}
    missing: list[str] = []
    for isolate in isolates:
        vcf = find_vcf(args.results, isolate.run)
        if vcf is None:
            missing.append(isolate.run)
            continue
        analysed[isolate.run] = analyse(
            isolate.run,
            vcf,
            index,
            coverage_path=find_coverage(args.results, isolate.run),
            genome_bp=GENOME_BP,
            species=SPECIES,
            mean_depth=depths.get(isolate.run),
        )

    report: dict[str, Any] = {
        "cohort": "Keighley et al. 2022, J Fungi 8:896 (PRJNA865384)",
        "species": SPECIES,
        "reference": "GCF_000006335.3 (ASM633v3), C. tropicalis MYA-3404",
        "plan_sha256": plan_sha256(),
        "isolates_expected": len(isolates),
        "isolates_analysed": len(analysed),
        "missing_vcfs": missing,
        "frames": {},
    }

    for name, wanted in FRAMES.items():
        rows = [
            (
                i.run,
                float(analysed[i.run].metrics.unbuffered),
                math.log2(i.mic),
            )
            for i in isolates
            if i.run in analysed
            and i.mic
            and i.mic > 0
            and frame_of(i, frames) in wanted
        ]
        report["frames"][name] = endpoint(rows, label=name)

    report["frames"]["secondary_all_isolates"]["caveat"] = (
        "Enrichment-affected: the authors added azole-resistant Singaporean "
        "isolates on purpose and their limitations concede a selection bias."
    )
    report["frames"]["primary_national_survey"]["caveat"] = (
        "The national-survey frame is reconstructed by year of isolation and "
        "has 52 isolates, not the 50 the paper reports; Table S1 names no "
        "survey. See ANALYSIS_DEVIATIONS.md, 2026-12-19. Its MIC spread is "
        "narrow: most isolates sit at 0.5-2 mg/L."
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(render(report))
    if args.json:
        args.json.write_text(json.dumps(report, indent=2) + "\n")

    print(f"{len(analysed)}/{len(isolates)} isolates analysed")
    for name, block in report["frames"].items():
        print(
            f"  {name}: n={block['n']} rho={block['rho']} "
            f"p={block['p']} CI={block['ci']}"
        )
    print(f"wrote {args.out}")
    return 0


def _fmt(value: object, digits: int = 3) -> str:
    if value is None:
        return "not computed"
    if isinstance(value, float):
        return f"{value:.{digits}f}"
    if isinstance(value, list):
        return "(" + ", ".join(_fmt(v, digits) for v in value) + ")"
    return str(value)


def render(report: dict[str, Any]) -> str:
    lines = [
        "# Cross-sectional replication in *Candida tropicalis*",
        "",
        f"Cohort: {report['cohort']}  ",
        f"Reference: {report['reference']}  ",
        f"`ANALYSIS_PLAN.md` SHA-256: `{report['plan_sha256']}`",
        "",
        "Pre-registered in `ANALYSIS_PLAN.md` v1.13 before any read was",
        "downloaded. The direction was registered in advance precisely so",
        "that a failure to replicate would be reportable, and it is reported",
        "here whichever way it came out.",
        "",
        (
            f"{report['isolates_analysed']} of "
            f"{report['isolates_expected']} isolates analysed."
        ),
        "",
    ]
    if report["missing_vcfs"]:
        lines += [
            f"**{len(report['missing_vcfs'])} isolate(s) have no VCF** and "
            "are excluded: " + ", ".join(report["missing_vcfs"]),
            "",
        ]
    for name, block in report["frames"].items():
        lines += [
            f"## {name.replace('_', ' ')}",
            "",
            f"- endpoint: {block['endpoint']}",
            f"- n: {block['n']}",
            f"- Spearman rho: {_fmt(block['rho'])}",
            f"- p: {_fmt(block['p'])} ({block['test']})",
            (
                f"- 95% CI: {_fmt(block['ci'])} — {block['ci_unit']}, "
                f"{block['ci_valid_resamples']} valid resamples"
            ),
            f"- unbuffered counts observed: {block['unbuffered_values']}",
            f"- distinct MIC values: {block['distinct_mic_values']}",
            "",
            block.get("caveat", ""),
            "",
        ]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    sys.exit(main())
