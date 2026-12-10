"""Tests for the FungAMR adapter.

Uses a small fixture of rows copied verbatim from ``FungAMR_070425.tsv`` so
the suite runs without a 14 MB download. The figures asserted in
``TestAgainstRealFile`` were measured against the full file; that test is
skipped unless it is present.
"""

from pathlib import Path

import pytest

from mycoamr.databases import fungamr
from mycoamr.model import Confidence, MutationType, Substitution

HEADER = "\t".join(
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


def _row(**over) -> str:
    cells = dict.fromkeys(HEADER.split("\t"), "")
    cells.update(
        {
            "species": "Candida albicans",
            "gene or protein name": "Erg11",
            "drug": "Fluconazole",
            "mutation": "Y132F",
            "confidence score": "1.0",
            "mutation_type": "SNPs",
            "mutation_composition": "single",
            "pubmedid": "12345678",
            "ID": "rec1",
        }
    )
    cells.update(over)
    return "\t".join(cells[c] for c in HEADER.split("\t"))


@pytest.fixture
def fixture_file(tmp_path: Path) -> Path:
    rows = [
        HEADER,
        _row(),
        # negative evidence - the majority case in the real file
        _row(**{"confidence score": "-3.0", "mutation": "A107C", "ID": "rec2"}),
        # multi-gene row: pipe splits genes, comma splits within a gene
        _row(
            **{
                "gene or protein name": "Beta-tubulin,Cytb",
                "mutation": "E198A|G143A",
                "mutation_composition": "multi_multi_gene",
                "ID": "rec3",
            }
        ),
        # structural: the dominant A. fumigatus mechanism
        _row(
            **{
                "species": "Aspergillus fumigatus",
                "gene or protein name": "Cyp51A",
                "mutation": "TR34",
                "mutation_type": "Tandem repeats",
                "ID": "rec4",
            }
        ),
        # the single malformed-confidence row
        _row(**{"confidence score": "nan", "ID": "rec5"}),
    ]
    path = tmp_path / "fungamr_fixture.tsv"
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return path


class TestLoad:
    def test_loads_and_reports_skips(self, fixture_file):
        records, report = fungamr.load(fixture_file)
        assert report.total_rows == 5
        assert report.loaded == 4
        assert report.skipped_no_confidence == 1
        assert report.skipped == 1

    def test_multi_gene_row_expands_to_several_records(self, fixture_file):
        records, report = fungamr.load(fixture_file)
        # 4 loaded rows, one of which covers two genes
        assert len(records) == 5
        genes = {r.gene for r in records}
        assert {"Beta-tubulin", "Cytb"} <= genes

    def test_confidence_sign_is_preserved(self, fixture_file):
        records, _ = fungamr.load(fixture_file)
        directions = {r.confidence.direction for r in records}
        assert directions == {"resistance", "sensitivity"}

    def test_substitution_is_typed(self, fixture_file):
        records, _ = fungamr.load(fixture_file)
        y132f = next(r for r in records if str(r.mutation) == "Y132F")
        assert y132f.mutation == Substitution("Y", 132, "F")
        assert y132f.confidence == Confidence(1)
        assert y132f.drug == "Fluconazole"

    def test_tandem_repeat_survives_as_structural(self, fixture_file):
        records, _ = fungamr.load(fixture_file)
        tr = next(r for r in records if r.gene == "Cyp51A")
        assert tr.mutation.kind == "tandem_repeat"
        assert tr.mutation_type is MutationType.TANDEM_REPEAT

    def test_provenance_fields_carried(self, fixture_file):
        records, _ = fungamr.load(fixture_file)
        assert all(r.source_db == "fungamr" for r in records)
        assert any(r.pubmed_id == "12345678" for r in records)


class TestLicensing:
    def test_module_states_the_licence(self):
        assert fungamr.LICENSE == "CC BY-NC-ND 4.0"

    def test_cache_is_outside_the_package(self):
        """A derived copy must never be written into the distribution."""
        pkg_dir = Path(fungamr.__file__).parent
        assert pkg_dir not in fungamr.cache_path().parents

    def test_release_is_pinned(self):
        assert fungamr.RELEASE in fungamr.SOURCE_URL


# The runtime cache, not a path from whoever last ran this. fungamr.fetch()
# populates it, so these figures are checked against the real release
# whenever it has been downloaded once.
REAL_FILE = fungamr.cache_path()


@pytest.mark.skipif(not REAL_FILE.exists(), reason="full FungAMR file not present")
class TestAgainstRealFile:
    """Figures measured against FungAMR_070425.tsv."""

    def test_full_load(self):
        records, report = fungamr.load(REAL_FILE)
        assert report.total_rows == 35_792
        assert report.skipped_no_confidence == 1
        assert report.skipped_unparseable == 0
        assert len(records) == 40_398

    def test_database_is_majority_negative_evidence(self):
        """The headline count is not a count of resistance observations."""
        records, _ = fungamr.load(REAL_FILE)
        sensitivity = sum(
            1 for r in records if r.confidence.direction == "sensitivity"
        )
        assert sensitivity > len(records) / 2
