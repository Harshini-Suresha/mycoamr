"""Gene tokens in FungAMR that name more than one gene, or no gene at all.

Every decision here is grounded in the rows themselves rather than in what
the token looks like, because the punctuation is not consistent. A slash
means "or" in one place and "and" in another, and one token is not a gene.
"""

import pytest

from mycoamr.annotate import Caveat, ResistanceIndex
from mycoamr.databases import fungamr
from mycoamr.panels import (
    ambiguous_attribution,
    combined_deletion,
    is_aneuploidy_record,
)

REAL = fungamr.cache_path()


class TestDisjunctions:
    """`Fks1 or Fks2`: the source could not say which paralogue."""

    def test_expands_to_both(self):
        assert ambiguous_attribution("Fks1 or Fks2") == ("Fks1", "Fks2")

    def test_slash_form_too(self):
        assert ambiguous_attribution("Fks1/Fks2") == ("Fks1", "Fks2")

    def test_case_insensitive(self):
        assert ambiguous_attribution("FKS1 OR FKS2") == ("Fks1", "Fks2")

    def test_an_ordinary_gene_is_not_a_disjunction(self):
        assert ambiguous_attribution("Fks1") is None
        assert ambiguous_attribution("ERG11") is None


class TestConjunctions:
    """`Hxt4/6/7`: three transporters deleted together in one construct.

    Reading this slash as "or" would assert that deleting Hxt4 alone confers
    the phenotype, which the study does not show.
    """

    def test_expands_to_the_set(self):
        assert combined_deletion("Hxt4/6/7") == ("Hxt4", "Hxt6", "Hxt7")
        assert combined_deletion("Hxt6/7") == ("Hxt6", "Hxt7")

    def test_is_not_treated_as_a_disjunction(self):
        assert ambiguous_attribution("Hxt4/6/7") is None

    def test_an_ordinary_gene_is_not_a_conjunction(self):
        assert combined_deletion("Fks1") is None


class TestNotAGene:
    """`Chr3/Chr5/Chr7` with mutation Trisomy is an aneuploidy record."""

    def test_recognised(self):
        assert is_aneuploidy_record("Chr3/Chr5/Chr7")

    def test_generalises_to_other_chromosome_lists(self):
        assert is_aneuploidy_record("Chr1/Chr2")
        assert is_aneuploidy_record("chromosome4/chromosome5")

    def test_a_single_chromosome_counts_too(self):
        """FungAMR records aneuploidy against one chromosome as well.

        Chr1 through Chr9, ChrR, ChrV and ChrIV all appear in the gene
        column, with mutations like Chr5x1 and 'Segmental duplication'.
        """
        for t in ("Chr3", "ChrR", "ChrV", "ChrIV", "Chr 6", "Chromosome"):
            assert is_aneuploidy_record(t), t

    def test_comma_separated_lists(self):
        assert is_aneuploidy_record("Chr1,Chr4")

    def test_bracketed_detail(self):
        assert is_aneuploidy_record("Chr5 [Chr5L&I5L]")

    def test_cytochrome_b_survives(self):
        """The reason the rule is anchored rather than a substring test.

        Cytochrome b contains "chr" and is a real gene -- the QoI target,
        carrying G143A and F129L. Discarding it would throw away the
        best-attested resistance mutation in the mould literature.
        """
        assert not is_aneuploidy_record("Cytochrome b")

    def test_genes_are_not_swept_up(self):
        for g in ("ERG11", "Fks1", "Fks1 or Fks2", "Hxt4/6/7", "", "Chs1"):
            assert not is_aneuploidy_record(g)


@pytest.mark.skipif(not REAL.exists(), reason="FungAMR release not cached")
class TestAgainstTheRealRelease:
    """The figures these decisions were made from."""

    @pytest.fixture(scope="class")
    @staticmethod
    def records():
        recs, _ = fungamr.load()
        return recs

    def test_aneuploidy_records_are_kept_out_of_the_gene_index(self, records):
        idx = ResistanceIndex(records, "Candida albicans")
        assert idx.aneuploidy_records > 1
        assert not any(is_aneuploidy_record(g) for g in idx.genes)

    def test_cytochrome_b_is_still_indexed(self, records):
        """G143A is the canonical QoI resistance mutation."""
        idx = ResistanceIndex(records, "Aspergillus fumigatus")
        assert any(
            g.lower() == "cytochrome b" for g in idx.genes
        ), sorted(idx.genes)[:20]

    def test_fks2_s629p_exists_only_through_the_expansion(self, records):
        """Without it the record is lost: confidence 8, anidulafungin."""
        idx = ResistanceIndex(records, "Nakaseomyces glabratus")
        hits = idx.lookup("Fks2", "S629P")
        assert len(hits) == 4
        assert max(h.confidence.score for h in hits) == 8
        assert idx.attribution_is_ambiguous("Fks2", "S629P")

    def test_fks1_s629p_is_not_flagged_because_it_is_attested_directly(
        self, records
    ):
        """112 records, of which only 4 come from the ambiguous token.

        One direct attribution is enough; a well-attested mutation must not
        be flagged merely because one further paper was vague about which
        paralogue it sequenced.
        """
        idx = ResistanceIndex(records, "Nakaseomyces glabratus")
        assert len(idx.lookup("Fks1", "S629P")) == 112
        assert not idx.attribution_is_ambiguous("Fks1", "S629P")

    def test_the_expansion_does_not_inflate_the_record_count(self, records):
        """One source row stays one record, however many genes it reaches."""
        idx = ResistanceIndex(records, "Nakaseomyces glabratus")
        direct = sum(
            1
            for r in records
            if r.species.strip().lower() == "nakaseomyces glabratus"
            and not is_aneuploidy_record(r.gene)
        )
        assert len(idx) == direct

    def test_every_caveat_still_has_an_explanation(self):
        from mycoamr.annotate.match import _CAVEAT_TEXT

        for c in Caveat:
            assert c in _CAVEAT_TEXT, c
