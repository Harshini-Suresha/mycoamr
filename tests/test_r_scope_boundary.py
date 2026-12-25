"""The R package's deliberate scope boundary, asserted rather than implied.

Decision (2026-12-20): scope, don't chase parity. The R package wraps
annotation/reporting, cohort analysis and calibration (17 exports); the
LOH atlas is not wrapped because it has no Python library API to wrap
(`examples/` scripts only), and the Python top-level surface (51 names)
is deliberately larger. This test pins that boundary so drift in either
direction is a deliberate, reviewed change -- in the NAMESPACE, the READMEs
and here, together.
"""

from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

#: The complete, deliberate R export surface.
EXPECTED_R_EXPORTS = {
    "annotate_calls_df",
    "annotate_vcf",
    "benchmark_scenarios",
    "calibration_scores",
    "cohort_load_manifest",
    "cohort_report",
    "dosage_p_no_wild_type_copy",
    "mycoamr_python_version",
    "panel_genes",
    "panel_species",
    "reliability_table",
    "simulate_loh_vcf",
    "simulate_zygosity_counts",
    "synthetic_calibration_grid",
    "wilson_interval",
    "zygosity_posterior_from_counts",
    "zygosity_presets",
}


def _namespace_exports() -> set[str]:
    exports = set()
    for line in (REPO / "r/mycoamr/NAMESPACE").read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line.startswith("export(") and line.endswith(")"):
            exports.add(line[len("export(") : -1])
    return exports


def test_r_exports_match_the_documented_boundary():
    assert _namespace_exports() == EXPECTED_R_EXPORTS


def test_every_r_export_is_defined_in_the_r_source():
    source = (REPO / "r/mycoamr/R/mycoamr.R").read_text(encoding="utf-8")
    for name in EXPECTED_R_EXPORTS:
        assert f"{name} <- function" in source or f"{name} = function" in source, name


def test_boundary_is_stated_in_both_readmes():
    root_readme = (REPO / "README.md").read_text(encoding="utf-8")
    r_readme = (REPO / "r/mycoamr/README.md").read_text(encoding="utf-8")
    phrase = "R package scope"
    assert phrase in root_readme
    assert "not exposed here" in r_readme  # the atlas sentence
    assert "16" in root_readme


def test_python_surface_is_larger_by_design_not_by_accident():
    import mycoamr

    # The boundary is a decision, recorded here so a future export audit
    # starts from it rather than rediscovering the gap as a defect.
    assert len(mycoamr.__all__) > len(EXPECTED_R_EXPORTS)
