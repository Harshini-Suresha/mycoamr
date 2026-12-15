"""Report completion state for the publication-preparation phases.

This is intentionally a readiness report, not a success claim. It checks
local artifacts and leaves external publication, package registry, CRAN,
Kaggle and journal actions explicit.
"""

from __future__ import annotations

import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
EXPECTED_ATLAS_RUNS = 90
ATLAS_MIN_COVERAGE = 0.90


def exists(path: str) -> bool:
    return (ROOT / path).exists()


def load_json(path: pathlib.Path) -> dict:
    if not path.exists():
        return {}
    with path.open(encoding="utf-8") as handle:
        value = json.load(handle)
    return value if isinstance(value, dict) else {}


def _atlas_qc_rows() -> list[dict]:
    """Rows of the merged 90-run atlas QC manifests (A and B partitions)."""
    rows: list[dict] = []
    for label in ("A", "B"):
        path = ROOT / "data" / "atlas_merged" / f"run_qc_{label}.tsv"
        if not path.exists():
            continue
        lines = path.read_text(encoding="utf-8").splitlines()
        header = lines[0].split("\t") if lines else []
        for line in lines[1:]:
            if line.strip():
                rows.append(dict(zip(header, line.split("\t"), strict=False)))
    return rows


def main() -> int:
    # The complete 90-run atlas lives in data/atlas_merged/ (run_qc_A/B);
    # the repository-root windows/ directory is the superseded 45-run pilot.
    atlas_dir = ROOT / "data" / "atlas_merged"
    atlas_qc = _atlas_qc_rows()
    atlas_tables = sorted(atlas_dir.glob("atlas_?.windows.tsv.gz"))
    atlas_coverage_qualified = sum(
        float(row.get("genome_coverage", 0) or 0) >= ATLAS_MIN_COVERAGE
        for row in atlas_qc
    )
    cohort = load_json(
        ROOT / "data" / "validation" / "cohort_recovered_batches_1_to_3.json"
    )
    truth = load_json(ROOT / "data" / "validation" / "truth_report_complete.json")
    atlas_holdout = load_json(
        ROOT / "data" / "validation" / "atlas_holdout_ab.json"
    )
    truth_variant = truth.get("variant", {})
    truth_baseline = truth.get("database_match_ablation", {})
    orthogonal_runs = list(
        (ROOT / "data" / "validation" / "orthogonal").glob("*/concordance.json")
    )

    phase1 = {
        "tests": "not measured by this report script",
        "ci_workflow": exists(".github/workflows/ci.yml"),
        "release_workflow": exists(".github/workflows/release.yml"),
        "github_public": None,
        "pypi_release": None,
        "zenodo_doi": None,
        "clean_environment_instructions": exists("docs/CLEAN_ENVIRONMENT.md"),
    }
    phase2 = {
        "r_package": exists("r/mycoamr/DESCRIPTION"),
        "r_documentation": exists("r/mycoamr/man/annotate_vcf.Rd"),
        "r_clean_install": "not measured by this report script",
        "cross_language_parity_example": exists("examples/cross_language_parity.R"),
    }
    phase3 = {
        "atlas_expected_runs": EXPECTED_ATLAS_RUNS,
        "atlas_min_coverage": ATLAS_MIN_COVERAGE,
        "atlas_runs_with_qc": len(atlas_qc),
        "atlas_coverage_qualified_runs": atlas_coverage_qualified,
        "atlas_window_tables": len(atlas_tables),
        "atlas_complete": len(atlas_qc) >= EXPECTED_ATLAS_RUNS,
        "atlas_holdout_candidates": atlas_holdout.get("candidate_count"),
        "atlas_holdout_replicated": atlas_holdout.get("replicated_count"),
        "cohort_isolates_expected": cohort.get("isolates_expected"),
        "cohort_isolates_analysed": cohort.get("isolates_analysed"),
        "cohort_isolates_missing": len(cohort.get("missing", [])),
        "cohort_series_total": len(cohort.get("series", [])),
        "cohort_series_complete": sum(
            series.get("complete") is True for series in cohort.get("series", [])
        ),
        "cohort_primary_rho": cohort.get("primary", {}).get("rho"),
        "truth_rows_evaluated": truth.get("evaluated"),
        "truth_rows_skipped": len(truth.get("skipped", [])),
        "truth_variant_tp_fp_fn_tn": [
            truth_variant.get(key) for key in ("tp", "fp", "fn", "tn")
        ],
        "truth_database_ablation_tp_fp_fn_tn": [
            truth_baseline.get(key) for key in ("tp", "fp", "fn", "tn")
        ],
        "orthogonal_validation_runs": len(orthogonal_runs),
        "orthogonal_validation": exists("examples/orthogonal_validation.py"),
        "synthetic_calibration": exists("examples/synthetic_calibration.py"),
        "truth_set": exists("data/truth_set.tsv"),
        "cohort_preregistration": exists("ANALYSIS_PLAN.md"),
        "kaggle_output_status": "remote state is not queried by this local report",
    }

    out = {"phase1": phase1, "phase2": phase2, "phase3": phase3}
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
