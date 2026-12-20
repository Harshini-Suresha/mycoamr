"""Tests for examples/score_deepvariant_truth.py.

The script scores pre-called DeepVariant VCFs against bcftools
primaries using mycoamr.benchmark.concordance. These tests pin its
wiring (paths, per-run concordance shape, aggregate arithmetic) on
synthetic VCFs in a tmp dir; the real-data outputs under
data/validation/deepvariant_truth/ are checked for consistency
with the manifest of runs the script declares.
"""

import importlib.util
import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
SCRIPT = REPO / "examples" / "score_deepvariant_truth.py"


def _load_module():
    spec = importlib.util.spec_from_file_location("score_deepvariant_truth", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _vcf(rows):
    header = (
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    )
    return header + "".join(rows)


def test_declared_runs_match_committed_summary():
    module = _load_module()
    summary = json.loads(
        (REPO / "data/validation/deepvariant_truth/summary.json").read_text(
            encoding="utf-8"
        )
    )
    assert set(summary["runs"]) == set(module.RUNS)
    assert set(module.PRIMARY) == set(module.RUNS)


def test_declared_primary_vcfs_are_present_when_the_data_is() -> None:
    """Every declared primary VCF exists, once the bulk inputs are fetched.

    The VCFs live under a gitignored calling directory, so a fresh
    checkout does not have them and this check has nothing to verify
    there. It is skipped only when *none* of them is present, which is
    the signal that the data was never fetched. If some exist and others
    do not, the declaration is wrong and the test says so rather than
    skipping, since that is the failure worth catching.
    """
    module = _load_module()
    paths = list(module.PRIMARY.values())
    assert paths, "no primary VCFs are declared"
    if not any(path.exists() for path in paths):
        pytest.skip("bulk calling outputs not fetched in this checkout")
    missing = sorted(str(path) for path in paths if not path.exists())
    assert not missing, "declared but absent: " + "; ".join(missing)


def test_score_writes_concordance_for_synthetic_vcfs(tmp_path, monkeypatch):
    module = _load_module()
    if module.shutil.which("bcftools") is None:
        pytest.skip("bcftools not on PATH")
    run = "SYNTH1"
    primary_rows = [
        "chr1\t100\t.\tA\tT\t50\tPASS\t.\tGT:AD\t0/1:50,50\n",
        "chr1\t200\t.\tA\tT\t50\tPASS\t.\tGT:AD\t1/1:0,80\n",
        "chr1\t300\t.\tA\tT\t50\tPASS\t.\tGT:AD\t0/1:40,60\n",
    ]
    dv_rows = [
        "chr1\t100\t.\tA\tT\t50\tPASS\t.\tGT:AD\t0/1:48,52\n",
        "chr1\t200\t.\tA\tT\t50\tPASS\t.\tGT:AD\t1/1:2,78\n",
        "chr1\t400\t.\tA\tT\t50\tPASS\t.\tGT:AD\t0/1:30,30\n",
    ]
    primary = tmp_path / "primary.vcf"
    primary.write_text(_vcf(primary_rows), encoding="utf-8")
    truth_dir = tmp_path / "truth"
    truth_dir.mkdir()
    (truth_dir / f"{run}.deepvariant.vcf").write_text(_vcf(dv_rows), encoding="utf-8")
    monkeypatch.setattr(module, "PRIMARY", {run: primary})
    monkeypatch.setattr(module, "TRUTH_DIR", truth_dir)
    monkeypatch.setattr(module, "REPO", tmp_path)
    # score() looks for the .deepvariant.vcf.gz name; point it at the
    # plain-text file by creating the gzipped copy bcftools can read.
    import gzip

    with gzip.open(truth_dir / f"{run}.deepvariant.vcf.gz", "wt") as fh:
        fh.write(_vcf(dv_rows))

    result = module.score(run)
    assert result["shared"] == 2
    assert result["exact_genotype_shared"] == 2
    assert result["only_first"] == 1  # chr1:300 primary-only
    assert result["only_second"] == 1  # chr1:400 DeepVariant-only
    payload = json.loads(
        (truth_dir / run / "concordance.json").read_text(encoding="utf-8")
    )
    assert payload["run"] == run
    assert payload["comparisons"]["primary_vs_deepvariant"]["shared"] == 2
    assert (truth_dir / run / "concordance.md").exists()
