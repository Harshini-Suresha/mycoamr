"""Smoke test for the ``python -m mycoamr.cohort`` entry point.

__main__.py had zero coverage: it is the documented way to run the
cohort report (and the Kaggle README's example command), so its
argparse wiring, report writing and exit code are pinned here with
the same tiny-fixture pattern as test_cohort_consecutive_pairs.py.
"""

import json

import pytest

from mycoamr.cohort.__main__ import main

VCF_BODY = (
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=ANN,Number=.,Type=String,Description="Functional annotations: '
    "'Allele|Annotation|Annotation_Impact|Gene_Name|Gene_ID|Feature_Type|"
    "Feature_ID|Transcript_BioType|Rank|HGVS.c|HGVS.p|cDNA.pos|CDS.pos|AA.pos|"
    "Distance|ERRORS'\">\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tISO\n"
    "chr5\t1000\t.\tA\tT\t900\tPASS\tANN=T|missense_variant|MODERATE|ERG11|g|"
    "transcript|t|protein_coding|1/1|c.395A>T|p.Tyr132Phe|395|395|132||"
    "\tGT:AD\t0/1:95,105\n"
)

DB_HEADER = "\t".join(
    [
        "first author name", "journal", "year", "pubmedid", "species",
        "gene or protein name", "drug", "mutation", "confidence score", "MIC",
        "strain origin if available", "notes", "clinical_outcome",
        "species_synonyms", "ortho_homolog", "drug_usage", "host",
        "Strongest resistance evidence reported",
        "Strongest sensitivity evidence reported", "ortho_mut", "ortho_res",
        "mutation_type", "mutation_composition",
        "accession number for protein name", "source of accession number",
        "strain_ID", "curator", "ref_seq_uniprot_accession", "Verification", "ID",
    ]
)


@pytest.fixture
def cohort_inputs(tmp_path, monkeypatch):
    results = tmp_path / "vcf"
    results.mkdir()
    manifest_rows = [
        ("S1", "1", "p", "1"),
        ("S2", "2", "p", "2"),
        ("T1", "1", "q", "1"),
        ("T2", "2", "q", "4"),
    ]
    for run, *_ in manifest_rows:
        (results / f"{run}.csq.vcf").write_text(VCF_BODY, encoding="utf-8")
    manifest = tmp_path / "cohort.tsv"
    manifest.write_text(
        "run_accession\tisolate\tpatient\tfluconazole_mic_ug_ml\n"
        + "".join("\t".join(row) + "\n" for row in manifest_rows),
        encoding="utf-8",
    )
    records = tmp_path / "db.tsv"
    records.write_text(f"{DB_HEADER}\n", encoding="utf-8")
    plan = tmp_path / "ANALYSIS_PLAN.md"
    plan.write_text("# plan\n", encoding="utf-8")
    # Same stub as the consecutive-pairs test: pin wiring, not statsmodels.
    monkeypatch.setattr(
        "mycoamr.cohort.report.mixed_effects",
        lambda rows, **_kw: {"available": False, "reason": "stubbed in test"},
    )
    return results, manifest, records, plan


def test_cohort_main_writes_reports(cohort_inputs, tmp_path, capsys):
    results, manifest, records, plan = cohort_inputs
    out_md = tmp_path / "report.md"
    out_json = tmp_path / "report.json"
    code = main([
        "--results", str(results),
        "--manifest", str(manifest),
        "--records", str(records),
        "--plan", str(plan),
        "--out", str(out_md),
        "--json", str(out_json),
        "--quiet",
    ])
    assert code == 0
    assert out_md.exists() and out_json.exists()
    report = json.loads(out_json.read_text(encoding="utf-8"))
    assert report["isolates_analysed"] == 4
    assert report["primary"]["n"] == 2
    assert "cohort" in out_md.read_text(encoding="utf-8").lower()


def test_cohort_main_missing_manifest_returns_1(tmp_path, capsys):
    results = tmp_path / "vcf"
    results.mkdir()
    code = main([
        "--results", str(results),
        "--manifest", str(tmp_path / "absent.tsv"),
        "--out", str(tmp_path / "r.md"),
        "--json", str(tmp_path / "r.json"),
        "--quiet",
    ])
    assert code == 1
    assert "error:" in capsys.readouterr().err
