"""Tests for gene identity resolution.

The species/name pairs here are all real: every one occurs in
``FungAMR_070425.tsv``.
"""

import pytest

from mycoamr.panels import (
    KNOWN_PARALOGS,
    RULES,
    are_same_gene,
    canonical_gene,
    explain,
    paralogs_for,
)


class TestSynonyms:
    @pytest.mark.parametrize("name", ["Erg11", "Erg16", "Cyp51", "Cyp51A"])
    def test_all_cyp51_aliases_collapse_in_candida_albicans(self, name):
        """All four occur for C. albicans and are the same single-copy gene."""
        assert canonical_gene(name, "Candida albicans") == "ERG11"

    def test_case_is_ignored_on_input(self):
        assert canonical_gene("ERG11", "Candida albicans") == "ERG11"
        assert canonical_gene("erg11", "Candida albicans") == "ERG11"

    def test_gsc1_is_fks1(self):
        assert canonical_gene("Gsc1", "Candida albicans") == "FKS1"
        assert canonical_gene("Fks1", "Candida albicans") == "FKS1"

    def test_fca1_is_fcy1(self):
        assert canonical_gene("Fca1", "Candida albicans") == "FCY1"

    def test_aliases_hold_across_the_scoped_species(self):
        for species in ["Candida tropicalis", "Nakaseomyces glabratus"]:
            assert canonical_gene("Erg11", species) == "ERG11"


class TestParalogsAreNotMerged:
    """The failure this module exists to prevent."""

    def test_aspergillus_cyp51_paralogs_stay_distinct(self):
        assert canonical_gene("Cyp51A", "Aspergillus fumigatus") == "Cyp51A"
        assert canonical_gene("Cyp51B", "Aspergillus fumigatus") == "Cyp51B"
        assert not are_same_gene("Cyp51A", "Cyp51B", "Aspergillus fumigatus")

    def test_three_way_paralogy_in_a_flavus(self):
        names = ["Cyp51A", "Cyp51B", "Cyp51C"]
        resolved = {canonical_gene(n, "Aspergillus flavus") for n in names}
        assert resolved == set(names)

    def test_same_string_resolves_differently_by_species(self):
        """Cyp51A is an alias in Candida and a distinct gene in Aspergillus."""
        assert canonical_gene("Cyp51A", "Candida albicans") == "ERG11"
        assert canonical_gene("Cyp51A", "Aspergillus fumigatus") == "Cyp51A"

    def test_fusarium_paralogs_listed(self):
        assert "Cyp51A" in paralogs_for("Fusarium graminearum")
        assert "Cyp51B" in paralogs_for("Fusarium graminearum")

    def test_no_rule_claims_a_known_paralog_pair(self):
        """Guards against a future rule quietly swallowing a paralogue."""
        for species, paralog_names in KNOWN_PARALOGS.items():
            resolved = {canonical_gene(n, species) for n in paralog_names}
            assert len(resolved) == len(paralog_names), (
                f"a rule merged paralogues in {species}: {resolved}"
            )


class TestConservativeDefault:
    def test_unknown_name_resolves_to_itself(self):
        assert canonical_gene("Tac1", "Candida albicans") == "Tac1"

    def test_unknown_species_gets_no_merging(self):
        """A species outside the curated scope keeps names apart."""
        assert canonical_gene("Cyp51", "Zymoseptoria tritici") == "Cyp51"
        assert canonical_gene("Erg11", "Some unlisted species") == "Erg11"

    def test_promoter_is_not_the_gene(self):
        """Promoter entries have their own records; TR34 is not a coding variant."""
        assert canonical_gene("Cyp51 promoter", "Candida albicans") == "Cyp51 promoter"
        assert canonical_gene("PbCyp51 promoter", "Candida albicans") == (
            "PbCyp51 promoter"
        )

    def test_empty_input_is_safe(self):
        assert canonical_gene("", "Candida albicans") == ""
        assert canonical_gene("  ", "Candida albicans") == ""


class TestRuleIntegrity:
    def test_every_rule_carries_a_note(self):
        """A rule without a reason cannot be reviewed."""
        assert all(r.note.strip() for r in RULES)

    def test_canonical_name_is_among_its_own_aliases(self):
        for rule in RULES:
            assert rule.canonical.lower() in rule.aliases

    def test_species_scoping_is_explicit(self):
        """No rule is species-independent; that would risk paralogue merging."""
        assert all(rule.species for rule in RULES)

    def test_aliases_do_not_overlap_between_rules(self):
        seen: set[str] = set()
        for rule in RULES:
            overlap = seen & rule.aliases
            assert not overlap, f"ambiguous alias(es): {overlap}"
            seen |= rule.aliases


class TestExplain:
    def test_explains_a_merge(self):
        text = explain("Gsc1", "Candida albicans")
        assert "FKS1" in text and "glucan synthase" in text

    def test_explains_a_paralogue_kept_apart(self):
        text = explain("Cyp51A", "Aspergillus fumigatus")
        assert "distinct gene" in text

    def test_explains_a_feature(self):
        assert "feature" in explain("Cyp51 promoter", "Candida albicans")

    def test_explains_an_unknown(self):
        assert "no curated synonym rule" in explain("Tac1", "Candida albicans")
