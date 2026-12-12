"""Tests for rendering and the CLI."""

import json

import pytest

from mycoamr.annotate import ResistanceIndex, annotate
from mycoamr.cli import main
from mycoamr.model import (
    Confidence,
    MutationType,
    ResistanceRecord,
    Substitution,
)
from mycoamr.report import TSV_COLUMNS, ReportContext, to_dict, to_json, to_text, to_tsv
from mycoamr.variants import read_vcf
from mycoamr.zygosity import LOHMap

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
    "chr4\t2000\t.\tG\tA\t880\tPASS\tANN=A|stop_gained|HIGH|ERG251|g2|"
    "transcript|t2|protein_coding|1/1|c.434G>A|p.Trp145Ter|434|434|145||"
    "\tGT:AD\t0/1:98,102\n"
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


def _calls_and_reports(vcf_file):
    variants, read_report = read_vcf(vcf_file)
    record = ResistanceRecord(
        species=SPECIES,
        gene="Erg11",
        drug="Fluconazole",
        mutation=Substitution("Y", 132, "F"),
        mutation_type=MutationType.SNP,
        confidence=Confidence(1),
        source_db="test",
    )
    index = ResistanceIndex([record], SPECIES)
    calls, annotation_report = annotate(variants, index)
    return calls, read_report, annotation_report


@pytest.fixture
def context():
    return ReportContext(
        isolate_id="ISO", species=SPECIES, vcf_path="iso.vcf",
        database_release="FungAMR_070425",
    )


class TestLohExposure:
    def test_exposure_appears_only_with_an_assessed_map(self, vcf_file, context):
        calls, read_report, annotation_report = _calls_and_reports(vcf_file)
        assert (
            "loh_exposure"
            not in to_dict(calls, context, read_report, annotation_report)
        )
        out = to_dict(
            calls,
            context,
            read_report,
            annotation_report,
            loh_map=LOHMap([("chr5", 0, 500)]),
        )
        assert [row["gene"] for row in out["loh_exposure"]] == ["ERG11", "ERG251"]

    def test_most_exposed_locus_ranks_first(self, vcf_file, context):
        calls, read_report, annotation_report = _calls_and_reports(vcf_file)
        loh_map = LOHMap([("chr4", 2000, 2100), ("chr5", 0, 500)])
        out = to_dict(
            calls, context, read_report, annotation_report, loh_map=loh_map
        )
        first, second = out["loh_exposure"]
        assert first["gene"] == "ERG251"
        assert first["inside_tract"] is True
        assert second["gene"] == "ERG11"
        assert second["distance_bp"] == 500

    def test_text_section_states_the_limit(self, vcf_file, context):
        calls, read_report, annotation_report = _calls_and_reports(vcf_file)
        text = to_text(
            calls,
            context,
            read_report,
            annotation_report,
            loh_map=LOHMap([("chr5", 0, 500)]),
        )
        assert "LOH EXPOSURE" in text
        assert "descriptive, not a probability" in text
        assert "does not establish that any boundary will move" in text

    def test_json_carries_the_section(self, vcf_file, context):
        calls, read_report, annotation_report = _calls_and_reports(vcf_file)
        payload = json.loads(
            to_json(
                calls,
                context,
                read_report,
                annotation_report,
                loh_map=LOHMap([("chr5", 0, 500)]),
            )
        )
        assert payload["loh_exposure"][0]["chrom"] == "chr5"
        assert payload["loh_exposure"][0]["state"].startswith("500 bp")

    def test_unassessed_map_does_not_render_a_section(self, vcf_file, context):
        calls, read_report, annotation_report = _calls_and_reports(vcf_file)
        out = to_dict(
            calls,
            context,
            read_report,
            annotation_report,
            loh_map=LOHMap.unassessed(),
        )
        assert "loh_exposure" not in out


class TestTsv:
    def test_header_and_rows(self, vcf_file):
        calls, _, _ = _calls_and_reports(vcf_file)
        lines = to_tsv(calls).strip().split("\n")
        assert lines[0].split("\t") == list(TSV_COLUMNS)
        assert len(lines) == len(calls) + 1

    def test_zygosity_precedes_the_verdict(self):
        """A reader scanning left to right meets zygosity before 'novel'."""
        assert TSV_COLUMNS.index("zygosity") < TSV_COLUMNS.index("novel")
        assert TSV_COLUMNS.index("allele_fraction") < TSV_COLUMNS.index("novel")

    def test_af_provenance_is_a_column(self, vcf_file):
        calls, _, _ = _calls_and_reports(vcf_file)
        rows = to_tsv(calls).strip().split("\n")
        header = rows[0].split("\t")
        values = dict(zip(header, rows[1].split("\t"), strict=True))
        assert values["af_source"] == "FORMAT/AD"
        assert values["af_measured"] == "true"

    def test_caveats_are_present_not_summarised(self, vcf_file):
        calls, _, _ = _calls_and_reports(vcf_file)
        assert "heterozygous_evidence_gap" in to_tsv(calls)


class TestJson:
    def test_round_trips(self, vcf_file, context):
        calls, rr, ar = _calls_and_reports(vcf_file)
        data = json.loads(to_json(calls, context, rr, ar))
        assert data["species"] == SPECIES
        assert len(data["calls"]) == len(calls)

    def test_carries_threshold_provenance(self, vcf_file, context):
        calls, rr, ar = _calls_and_reports(vcf_file)
        data = to_dict(calls, context, rr, ar)
        thresholds = data["provenance"]["zygosity_thresholds"]
        assert thresholds["het_min"] == 0.15
        assert "Scott" in thresholds["source"]

    def test_carries_coverage(self, vcf_file, context):
        calls, rr, ar = _calls_and_reports(vcf_file)
        data = to_dict(calls, context, rr, ar)
        assert data["vcf_summary"]["measured_af_coverage"] == 1.0
        assert data["annotation_summary"]["matched"] == 1


class TestText:
    def test_includes_provenance(self, vcf_file, context):
        calls, rr, ar = _calls_and_reports(vcf_file)
        text = to_text(calls, context, rr, ar)
        assert "FungAMR_070425" in text
        assert "Scott et al." in text
        # The peer-reviewed doi, not the preprint's: the preprint was
        # published as Microb Genom 2026;12(2) while this was being written.
        assert "10.1099/mgen.0.001659" in text
        assert "FORMAT/AD" in text

    def test_always_states_limitations(self, vcf_file, context):
        calls, rr, ar = _calls_and_reports(vcf_file)
        text = to_text(calls, context, rr, ar)
        assert "WHAT THIS RESULT DOES NOT SHOW" in text
        assert "does not predict MIC" in text

    def test_limitations_are_generated_from_the_data(self, vcf_file, context):
        """A limitation appears only when the thing it describes happened."""
        calls, rr, ar = _calls_and_reports(vcf_file)
        text = to_text(calls, context, rr, ar)
        assert "heterozygous call(s) matched database records" in text
        assert "no measured allele fraction" not in text  # coverage was 100%

    def test_shows_the_name_a_gene_was_called_by(self, vcf_file, context):
        """Resolution must be visible, not silent."""
        variants, rr = read_vcf(vcf_file)
        record = ResistanceRecord(
            species=SPECIES, gene="Cyp51", drug="Fluconazole",
            mutation=Substitution("Y", 132, "F"),
            mutation_type=MutationType.SNP, confidence=Confidence(1),
            source_db="test",
        )
        calls, ar = annotate(variants, ResistanceIndex([record], SPECIES))
        text = to_text(calls, context, rr, ar)
        assert "ERG11" in text

    def test_reports_erg251_as_novel(self, vcf_file, context):
        calls, rr, ar = _calls_and_reports(vcf_file)
        text = to_text(calls, context, rr, ar)
        assert "ERG251" in text
        assert "NOVEL" in text

    def test_empty_calls_render_without_crashing(self, context):
        text = to_text([], context)
        assert "none" in text


class TestCli:
    def test_annotate_text(self, vcf_file, db_file, capsys):
        code = main(
            [
                "annotate", str(vcf_file), "--species", SPECIES,
                "--database", str(db_file), "--quiet",
            ]
        )
        assert code == 0
        out = capsys.readouterr().out
        assert "ERG11 Y132F" in out
        assert "ERG251" in out

    def test_annotate_json(self, vcf_file, db_file, capsys):
        code = main(
            [
                "annotate", str(vcf_file), "--species", SPECIES,
                "--database", str(db_file), "--format", "json", "--quiet",
            ]
        )
        assert code == 0
        data = json.loads(capsys.readouterr().out)
        assert data["species"] == SPECIES

    def test_annotate_tsv_to_file(self, vcf_file, db_file, tmp_path):
        out = tmp_path / "calls.tsv"
        code = main(
            [
                "annotate", str(vcf_file), "--species", SPECIES,
                "--database", str(db_file), "--format", "tsv",
                "-o", str(out), "--quiet",
            ]
        )
        assert code == 0
        assert out.read_text().startswith("gene\t")

    def test_missing_vcf_is_an_error_not_a_crash(self, capsys):
        assert main(["annotate", "/nope.vcf", "--species", SPECIES]) == 2
        assert "no such file" in capsys.readouterr().err

    def test_warns_when_species_has_no_records(self, vcf_file, db_file, capsys):
        main(
            [
                "annotate", str(vcf_file), "--species", "Nonexistent species",
                "--database", str(db_file), "--quiet",
            ]
        )
        assert "no records" in capsys.readouterr().err

    def test_panel(self, capsys):
        assert main(["panel", "--species", SPECIES]) == 0
        out = capsys.readouterr().out
        assert "ERG251" in out
        assert "absent from FungAMR" in out

    def test_panel_unknown_species(self, capsys):
        assert main(["panel", "--species", "Nope"]) == 1

    def test_thresholds_lists_citations(self, capsys):
        assert main(["thresholds"]) == 0
        out = capsys.readouterr().out
        assert "scott2025-calling" in out
        assert "Scott et al. 2025" in out

    def test_db_summary(self, db_file, capsys):
        assert main(["db", "--database", str(db_file)]) == 0
        out = capsys.readouterr().out
        assert "CC BY-NC-ND 4.0" in out
        assert "negative evidence" in out

    def test_licence_is_stated_in_help(self, capsys):
        with pytest.raises(SystemExit):
            main(["--help"])
        assert "CC BY-NC-ND" in capsys.readouterr().out


class TestSystematicIdReporting:
    def test_report_warns_loudly(self, context):
        from mycoamr.annotate import AnnotationReport

        ar = AnnotationReport(species=SPECIES, systematic_ids=7)
        text = to_text([], context, None, ar)
        assert "WARNING" in text
        assert "CANNOT MATCH" in text
        assert "C5_00660C_A" in text

    def test_no_warning_when_none_present(self, vcf_file, context):
        calls, rr, ar = _calls_and_reports(vcf_file)
        assert ar.systematic_ids == 0
        assert "CANNOT MATCH" not in to_text(calls, context, rr, ar)

    def test_json_carries_the_count(self, context):
        from mycoamr.annotate import AnnotationReport

        data = to_dict([], context, None, AnnotationReport(SPECIES, systematic_ids=3))
        assert data["annotation_summary"]["systematic_ids_unmatchable"] == 3
