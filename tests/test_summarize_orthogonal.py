import json
from pathlib import Path

from examples.summarize_orthogonal import render_markdown, summarize


def _comparison(shared: int, exact: int, rho: float) -> dict[str, float]:
    return {
        "sites_first": shared + 10,
        "sites_second": shared + 20,
        "shared": shared,
        "only_first": 10,
        "only_second": 20,
        "exact_genotype_shared": exact,
        "exact_genotype_rate": exact / shared,
        "allele_level_shared": exact,
        "allele_level_rate": exact / shared,
        "heterozygous_first": shared,
        "heterozygous_second": shared,
        "af_pairs": shared,
        "af_spearman": rho,
    }


def _write(directory: Path, name: str, comparisons: dict[str, dict]) -> None:
    run_dir = directory / name
    run_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "bam": f"{name}.bam",
        "reference": "calb.fa",
        "primary": f"{name}.vcf",
        "callers": ["freebayes", "gatk"],
        "comparisons": comparisons,
    }
    (run_dir / "concordance.json").write_text(
        json.dumps(payload), encoding="utf-8"
    )


def test_freebayes_only_and_all_callers(tmp_path: Path) -> None:
    _write(
        tmp_path,
        "run1",
        {
            "primary_vs_freebayes": _comparison(100, 99, 0.9),
            "primary_vs_gatk": _comparison(80, 78, 0.8),
            "primary_vs_deepvariant": _comparison(90, 88, 0.85),
            "freebayes_vs_gatk": _comparison(70, 69, 0.7),
            "freebayes_vs_deepvariant": _comparison(60, 59, 0.75),
        },
    )
    _write(tmp_path, "run2", {"primary_vs_freebayes": _comparison(50, 50, 0.95)})

    report = summarize(tmp_path)

    assert report["run_count"] == 2
    assert set(report["comparisons"]) == {
        "primary_vs_freebayes",
        "primary_vs_gatk",
        "primary_vs_deepvariant",
        "freebayes_vs_gatk",
        "freebayes_vs_deepvariant",
    }
    assert report["shared_sites"] == 150
    assert report["weighted_exact_genotype_rate"] == 149 / 150
    assert report["comparisons"]["primary_vs_gatk"]["run_count"] == 1
    assert report["comparisons"]["freebayes_vs_gatk"]["run_count"] == 1

    markdown = render_markdown(report)
    assert "## bcftools vs FreeBayes" in markdown
    assert "## bcftools vs GATK" in markdown
    assert "## bcftools vs DeepVariant" in markdown
    assert "## FreeBayes vs GATK" in markdown
    assert "## FreeBayes vs DeepVariant" in markdown
    assert "| run2 |" in markdown and "| run1 |" in markdown
