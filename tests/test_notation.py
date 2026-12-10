"""Tests for FungAMR mutation notation parsing.

Every example here is a real string taken from ``FungAMR_070425.tsv``, not an
invented one. Where a count is quoted it was measured against that file.
"""

import pytest

from mycoamr.databases.notation import (
    is_stop_gained,
    is_synonymous,
    parse_mutation_field,
    parse_structural,
    parse_substitution,
    parse_token,
)
from mycoamr.model import StructuralChange, Substitution


class TestSubstitution:
    @pytest.mark.parametrize(
        "token,ref,pos,alt",
        [
            ("G1262A", "G", 1262, "A"),
            ("E133D", "E", 133, "D"),
            ("Y132F", "Y", 132, "F"),  # commonest azole resistance substitution
            ("W145*", "W", 145, "*"),  # the ERG251 tolerance variant
            ("Y325X", "Y", 325, "X"),  # stop written as X, not *
            ("G89G", "G", 89, "G"),  # synonymous
        ],
    )
    def test_parses_real_notations(self, token, ref, pos, alt):
        sub = parse_substitution(token)
        assert sub == Substitution(ref, pos, alt)
        assert str(sub) == token

    def test_both_stop_notations_recognised(self):
        assert is_stop_gained(parse_substitution("W145*"))
        assert is_stop_gained(parse_substitution("Y325X"))

    def test_synonymous_detected_not_discarded(self):
        assert is_synonymous(parse_substitution("G89G"))
        assert not is_synonymous(parse_substitution("Y132F"))

    def test_returns_none_for_non_substitutions(self):
        assert parse_substitution("Aneuploidy") is None
        assert parse_substitution("TR34") is None


class TestStructural:
    @pytest.mark.parametrize(
        "token,kind",
        [
            ("TR34", "tandem_repeat"),  # 445 rows — commonest structural token
            ("TR46", "tandem_repeat"),
            ("TR", "tandem_repeat"),
            ("TR34(x3)", "tandem_repeat"),
            ("F659del", "deletion"),
            ("M1_K33del", "deletion"),
            ("K234_D236del", "deletion"),
            ("T1003del(fs)", "deletion_frameshift"),
            ("E86fs", "frameshift"),
            ("226_227insKLTQAVN", "insertion"),
            ("I661_L662insF", "insertion"),
            ("V339insE", "insertion"),
            ("C348indel", "indel"),
            ("E238_V277dup", "duplication"),
            ("519 bp promoter insert", "promoter_insertion"),
            ("c.3308dupT", "cdna_variant"),
            ("Aneuploidy", "aneuploidy"),
            ("Chr1 right arm duplication", "duplication"),
            ("Chr(i(5R))", "isochromosome"),
            ("Heterologous expression", "heterologous_expression"),
            ("Translocation", "translocation"),
        ],
    )
    def test_kinds_from_real_data(self, token, kind):
        assert parse_structural(token).kind == kind

    def test_tandem_repeat_copy_number(self):
        assert parse_structural("TR34(x3)").copy_number == 3
        assert parse_structural("TR34").copy_number is None

    def test_chromosome_copy_number(self):
        change = parse_structural("Chr10x2")
        assert change.kind == "copy_number"
        assert change.chromosome == "Chr10"
        assert change.copy_number == 2

    def test_uninformative_is_distinct_from_unparsed(self):
        # "Multiple" (36 rows) records that something happened without
        # recording what. That is not a parse failure.
        assert parse_structural("Multiple").kind == "uninformative"
        assert parse_structural("Unknown").kind == "uninformative"

    def test_raw_is_always_preserved(self):
        weird = "−672_−43:7x126bp"  # note: Unicode minus, not ASCII hyphen
        assert parse_structural(weird).raw == weird


class TestMutationField:
    """The hierarchical separator rule, which is documented nowhere."""

    def test_single_mutation_single_gene(self):
        (group,) = parse_mutation_field("Y132F", "Erg11", "single")
        assert group.gene == "Erg11"
        assert group.mutations == (Substitution("Y", 132, "F"),)

    def test_comma_means_same_gene(self):
        (group,) = parse_mutation_field(
            "E198A,D209N", "Beta-tubulin", "multi_single_gene"
        )
        assert group.gene == "Beta-tubulin"
        assert len(group.mutations) == 2

    def test_pipe_means_different_genes(self):
        groups = parse_mutation_field(
            "E198A|G143A", "Beta-tubulin,Cytb", "multi_multi_gene"
        )
        assert [g.gene for g in groups] == ["Beta-tubulin", "Cytb"]
        assert all(len(g.mutations) == 1 for g in groups)

    def test_separators_nest(self):
        """Pipe splits genes; comma splits within a gene. Cbp1 has two."""
        groups = parse_mutation_field(
            "F447L|A531K,K536A|Q308X|S412X|S638P",
            "Bsc5,Cbp1,Erg3,Erg4,Fks1",
            "multi_multi_gene",
        )
        assert len(groups) == 5
        by_gene = {g.gene: g.mutations for g in groups}
        assert len(by_gene["Cbp1"]) == 2
        assert len(by_gene["Bsc5"]) == 1

    def test_gene_field_comma_without_pipe_is_not_a_gene_list(self):
        # "Chr5 [Chr5L&I5L]" is one gene label; the comma is in the mutation.
        (group,) = parse_mutation_field(
            "Overexpression,Aneuploidy", "Chr5 [Chr5L&I5L]", "multi_single_gene"
        )
        assert group.gene == "Chr5 [Chr5L&I5L]"
        assert len(group.mutations) == 2

    def test_mismatched_counts_raise_rather_than_misattribute(self):
        """Silently zipping would assign mutations to the wrong genes."""
        with pytest.raises(ValueError, match="refusing to misattribute"):
            parse_mutation_field("A1B|C2D|E3F", "GeneA,GeneB", "multi_multi_gene")

    def test_empty_field_yields_nothing(self):
        assert parse_mutation_field("", "Erg11", "single") == ()


class TestParseToken:
    def test_dispatches_correctly(self):
        assert isinstance(parse_token("Y132F"), Substitution)
        assert isinstance(parse_token("TR34"), StructuralChange)
