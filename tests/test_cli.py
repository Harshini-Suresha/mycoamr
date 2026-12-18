"""CLI surface tests: panel/db/thresholds subcommands and error paths.

The annotate happy paths are covered in test_report.py and
test_zygosity_buffering.py; these pin the subcommands and failure
modes that coverage showed unexercised (cli.py was at 75%).
"""

import json

import pytest

from mycoamr.cli import main

SPECIES = "Candida albicans"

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
def vcf_file(tmp_path):
    path = tmp_path / "iso.vcf"
    path.write_text(VCF_BODY, encoding="utf-8")
    return path


@pytest.fixture
def db_file(tmp_path):
    cells = dict.fromkeys(DB_HEADER.split("\t"), "")
    cells.update(
        {
            "species": SPECIES,
            "gene or protein name": "Erg11",
            "drug": "Fluconazole",
            "mutation": "Y132F",
            "confidence score": "1.0",
            "mutation_type": "SNPs",
            "mutation_composition": "single",
            "ID": "r1",
        }
    )
    row = "\t".join(cells[c] for c in DB_HEADER.split("\t"))
    path = tmp_path / "db.tsv"
    path.write_text(f"{DB_HEADER}\n{row}\n", encoding="utf-8")
    return path


def test_panel_known_species(capsys):
    assert main(["panel", "--species", SPECIES]) == 0
    out = capsys.readouterr().out
    assert SPECIES in out
    assert "ERG11" in out


def test_panel_unknown_species_returns_1(capsys):
    assert main(["panel", "--species", "No such fungus"]) == 1
    err = capsys.readouterr().err
    assert "No curated panel" in err
    assert "Available:" in err  # available panels are listed


def test_thresholds_lists_presets_with_default(capsys):
    assert main(["thresholds"]) == 0
    out = capsys.readouterr().out
    assert "(default)" in out
    assert "hom_ref <=" in out


def test_db_summary_with_species_filter(db_file, capsys):
    code = main(["db", "--database", str(db_file), "--species", SPECIES])
    assert code == 0
    out = capsys.readouterr().out
    assert "FungAMR" in out
    assert f"{SPECIES}: 1 records" in out


def test_db_summary_top_species(db_file, capsys):
    assert main(["db", "--database", str(db_file)]) == 0
    out = capsys.readouterr().out
    assert "top species" in out
    assert SPECIES in out


def test_annotate_missing_file_returns_2(tmp_path, db_file, capsys):
    code = main([
        "annotate", str(tmp_path / "absent.vcf"),
        "--species", SPECIES, "--database", str(db_file),
    ])
    assert code == 2
    assert "no such file" in capsys.readouterr().err


def test_annotate_invalid_loh_hmm_parameter_returns_2(vcf_file, db_file, capsys):
    code = main([
        "annotate", str(vcf_file),
        "--species", SPECIES, "--database", str(db_file),
        "--loh-posterior", "--loh-hmm-mean-tract", "0",
    ])
    assert code == 2
    assert "loh_hmm_mean_tract must be a positive integer" in capsys.readouterr().err


def test_annotate_json_to_output_file(vcf_file, db_file, tmp_path):
    out = tmp_path / "report.json"
    code = main([
        "annotate", str(vcf_file),
        "--species", SPECIES, "--database", str(db_file),
        "--format", "json", "-o", str(out), "-q",
    ])
    assert code == 0
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["calls"]
    assert any("ERG11" in json.dumps(call) for call in data["calls"])


def test_version_flag(capsys):
    with pytest.raises(SystemExit) as excinfo:
        main(["--version"])
    assert excinfo.value.code == 0
    assert "mycoamr" in capsys.readouterr().out
