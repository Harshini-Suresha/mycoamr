"""Tests for compound heterozygosity and phase.

Two heterozygous mutations in one gene are two different facts depending on
phase: in cis one wild-type copy remains, in trans none does. No antifungal
resistance tool the author knows of makes this distinction, because it only
arises in a diploid.
"""

import pytest

from mycoamr.model import Substitution
from mycoamr.variants import AFSource, Variant
from mycoamr.variants.consequence import Consequence
from mycoamr.zygosity import (
    CompoundHet,
    Phase,
    alt_haplotypes,
    analyse,
    is_phased,
    phase_of,
)


def het(gene, sub, pos=100, gt="0/1", impact=None):
    return Variant(
        chrom="chr1", pos=pos, ref="A", alt="T", genotype=gt,
        allele_fraction=0.5, af_source=AFSource.FORMAT_AD, filter_="PASS",
        consequences=(
            Consequence(gene, "missense_variant", substitution=sub,
                        impact=impact),
        ),
    )


class TestIsPhased:
    @pytest.mark.parametrize("gt", ["0|1", "1|0", "1|1", "0|0"])
    def test_pipe_is_phased(self, gt):
        assert is_phased(gt)

    @pytest.mark.parametrize("gt", ["0/1", "1/1", "./.", None, ""])
    def test_slash_is_not(self, gt):
        assert not is_phased(gt)


class TestAltHaplotypes:
    def test_alt_on_second_haplotype(self):
        assert alt_haplotypes("0|1") == frozenset({1})

    def test_alt_on_first_haplotype(self):
        assert alt_haplotypes("1|0") == frozenset({0})

    def test_both_haplotypes(self):
        assert alt_haplotypes("1|1") == frozenset({0, 1})

    def test_unphased_returns_none(self):
        """So an unphased call can never be mistaken for a phased one."""
        assert alt_haplotypes("0/1") is None

    @pytest.mark.parametrize("gt", [".|.", "0|.", None, "1"])
    def test_uninformative_returns_none(self, gt):
        assert alt_haplotypes(gt) is None


class TestPhaseOf:
    def test_same_haplotype_is_cis(self):
        assert phase_of("0|1", "0|1") is Phase.CIS
        assert phase_of("1|0", "1|0") is Phase.CIS

    def test_opposite_haplotypes_is_trans(self):
        assert phase_of("1|0", "0|1") is Phase.TRANS
        assert phase_of("0|1", "1|0") is Phase.TRANS

    def test_unphased_is_unresolved(self):
        assert phase_of("0/1", "0/1") is Phase.UNRESOLVED

    def test_one_unphased_is_unresolved(self):
        assert phase_of("0|1", "0/1") is Phase.UNRESOLVED

    def test_different_phase_sets_are_not_comparable(self):
        assert phase_of("0|1", "0|1", "100", "200") is Phase.DIFFERENT_PHASE_SETS

    def test_same_phase_set_compares_normally(self):
        assert phase_of("0|1", "1|0", "100", "100") is Phase.TRANS


class TestWhatPhaseMeans:
    """The point of the module."""

    def test_cis_leaves_a_wild_type_copy(self):
        assert Phase.CIS.wild_type_copy_remains is True

    def test_trans_leaves_none(self):
        assert Phase.TRANS.wild_type_copy_remains is False

    def test_unresolved_is_none_not_false(self):
        """Unknown is not the same as "yes" and not the same as "no"."""
        assert Phase.UNRESOLVED.wild_type_copy_remains is None

    def test_trans_is_functionally_homozygous(self):
        c = CompoundHet("ERG11", (), Phase.TRANS)
        assert c.functionally_homozygous

    def test_cis_is_not(self):
        c = CompoundHet("ERG11", (), Phase.CIS)
        assert not c.functionally_homozygous

    def test_unresolved_is_not_claimed_as_homozygous(self):
        c = CompoundHet("ERG11", (), Phase.UNRESOLVED)
        assert not c.functionally_homozygous

    def test_every_phase_explains_itself(self):
        for p in Phase:
            assert len(p.meaning) > 40


class TestAnalyse:
    def test_a_single_variant_is_not_compound(self):
        report = analyse([het("ERG11", Substitution("Y", 132, "F"))])
        assert report.compound_genes == []

    def test_two_variants_in_one_gene_are(self):
        report = analyse([
            het("ERG11", Substitution("Y", 132, "F"), pos=100),
            het("ERG11", Substitution("K", 143, "R"), pos=200),
        ])
        assert len(report.compound_genes) == 1
        assert report.compound_genes[0].gene == "ERG11"
        assert report.compound_genes[0].n_variants == 2

    def test_two_variants_in_different_genes_are_not(self):
        report = analyse([
            het("ERG11", Substitution("Y", 132, "F"), pos=100),
            het("TAC1", Substitution("A", 736, "V"), pos=200),
        ])
        assert report.compound_genes == []

    def test_trans_is_detected(self):
        report = analyse([
            het("ERG11", Substitution("Y", 132, "F"), pos=100, gt="1|0"),
            het("ERG11", Substitution("K", 143, "R"), pos=200, gt="0|1"),
        ])
        (c,) = report.compound_genes
        assert c.phase is Phase.TRANS
        assert c.functionally_homozygous
        assert c.wild_type_copy_remains is False

    def test_cis_is_detected(self):
        report = analyse([
            het("ERG11", Substitution("Y", 132, "F"), pos=100, gt="0|1"),
            het("ERG11", Substitution("K", 143, "R"), pos=200, gt="0|1"),
        ])
        (c,) = report.compound_genes
        assert c.phase is Phase.CIS
        assert c.wild_type_copy_remains is True

    def test_unphased_stays_unresolved(self):
        report = analyse([
            het("ERG11", Substitution("Y", 132, "F"), pos=100),
            het("ERG11", Substitution("K", 143, "R"), pos=200),
        ])
        (c,) = report.compound_genes
        assert c.phase is Phase.UNRESOLVED
        assert c.wild_type_copy_remains is None

    def test_one_trans_pair_is_enough(self):
        """A single trans pair removes the last wild-type copy."""
        report = analyse([
            het("TAC1", Substitution("A", 1, "V"), pos=100, gt="0|1"),
            het("TAC1", Substitution("A", 2, "V"), pos=200, gt="0|1"),
            het("TAC1", Substitution("A", 3, "V"), pos=300, gt="1|0"),
        ])
        (c,) = report.compound_genes
        assert c.phase is Phase.TRANS

    def test_homozygous_variants_are_not_compound_het(self):
        v = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="1/1",
            allele_fraction=1.0, af_source=AFSource.FORMAT_AD, filter_="PASS",
            consequences=(
                Consequence("ERG11", "missense_variant",
                            substitution=Substitution("Y", 132, "F")),
            ),
        )
        report = analyse([v, v])
        assert report.compound_genes == []

    def test_genes_of_interest_filters(self):
        variants = [
            het("ERG11", Substitution("Y", 132, "F"), pos=100),
            het("ERG11", Substitution("K", 143, "R"), pos=200),
            het("SWI4", Substitution("K", 87, "R"), pos=300),
            het("SWI4", Substitution("A", 125, "V"), pos=400),
        ]
        report = analyse(variants, genes_of_interest={"ERG11"})
        assert [c.gene for c in report.compound_genes] == ["ERG11"]

    def test_gene_resolver_merges_synonyms(self):
        """GSC1 and FKS1 are one gene; they must not form two groups."""
        variants = [
            het("GSC1", Substitution("F", 641, "S"), pos=100),
            het("FKS1", Substitution("S", 645, "P"), pos=200),
        ]
        report = analyse(
            variants, resolve_gene=lambda n: "FKS1" if n == "GSC1" else n
        )
        assert len(report.compound_genes) == 1
        assert report.compound_genes[0].n_variants == 2

    def test_without_a_resolver_synonyms_split(self):
        variants = [
            het("GSC1", Substitution("F", 641, "S"), pos=100),
            het("FKS1", Substitution("S", 645, "P"), pos=200),
        ]
        assert analyse(variants).compound_genes == []

    def test_non_coding_variants_are_ignored(self):
        v = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=0.5, af_source=AFSource.FORMAT_AD, filter_="PASS",
            consequences=(Consequence("ERG11", "intron_variant"),),
        )
        assert analyse([v, v]).compound_genes == []

    def test_phased_input_is_reported(self):
        unphased = [
            het("ERG11", Substitution("Y", 132, "F"), pos=100),
            het("ERG11", Substitution("K", 143, "R"), pos=200),
        ]
        assert not analyse(unphased).phased_input
        phased = [
            het("ERG11", Substitution("Y", 132, "F"), pos=100, gt="0|1"),
            het("ERG11", Substitution("K", 143, "R"), pos=200, gt="0|1"),
        ]
        assert analyse(phased).phased_input


class TestAnnotatorAssumedPhase:
    """bcftools csq -p a builds haplotypes regardless of phase."""

    def test_compound_consequence_on_unphased_input_is_flagged(self):
        report = analyse([
            het("ERG11", Substitution("Y", 132, "F"), pos=100,
                impact="COMPOUND"),
            het("ERG11", Substitution("K", 143, "R"), pos=200),
        ])
        (c,) = report.compound_genes
        assert c.annotator_assumed_phase
        assert "assumed haplotype" in c.explain()

    def test_not_flagged_when_phase_is_real(self):
        report = analyse([
            het("ERG11", Substitution("Y", 132, "F"), pos=100, gt="0|1",
                impact="COMPOUND"),
            het("ERG11", Substitution("K", 143, "R"), pos=200, gt="0|1"),
        ])
        assert not report.compound_genes[0].annotator_assumed_phase


class TestReportSummary:
    def test_nothing_found(self):
        assert "no gene" in analyse([]).summary

    def test_trans_is_called_out(self):
        report = analyse([
            het("ERG11", Substitution("Y", 132, "F"), pos=100, gt="1|0"),
            het("ERG11", Substitution("K", 143, "R"), pos=200, gt="0|1"),
        ])
        assert "no wild-type copy remains" in report.summary

    def test_unresolved_is_called_out(self):
        report = analyse([
            het("ERG11", Substitution("Y", 132, "F"), pos=100),
            het("ERG11", Substitution("K", 143, "R"), pos=200),
        ])
        assert "unresolved" in report.summary
        assert "no phase in the input" in report.summary

    def test_partly_phased_input_is_not_called_unphased(self):
        """Saying "the input is unphased" would be false here."""
        report = analyse([
            # resolved pair, phased
            het("FKS1", Substitution("A", 1, "V"), pos=100, gt="0|1"),
            het("FKS1", Substitution("A", 2, "V"), pos=200, gt="0|1"),
            # unresolved pair, unphased, in another gene
            het("ERG11", Substitution("Y", 132, "F"), pos=300),
            het("ERG11", Substitution("K", 143, "R"), pos=400),
        ])
        assert report.phased_input
        assert "no phase in the input" not in report.summary
        assert "not resolved for every pair" in report.summary


class TestGeneNameResolutionReachesTheTransition:
    """A gene the annotator and the panel spell differently must still phase.

    ``CompoundHet.gene`` is whatever name the grouping was given, while
    ``transitions.phase_for`` matches on ``AnnotatedCall.canonical_gene``. If
    the cohort groups by the raw consequence name, the two never meet for a
    gene with two names and the phase is dropped in silence -- no error, no
    refusal, just a heterozygote scored as buffered. In the Ford/McTaggart
    VCFs the real cases are ``FCA1``/``FCY1`` (flucytosine) and
    ``GSC1``/``FKS1`` (echinocandins); the azole panel genes are spelled the
    same, which is why this stayed invisible.
    """

    def test_without_a_resolver_the_group_keeps_the_annotator_name(self):
        variants = [
            het("FCA1", Substitution("A", 1, "T"), pos=100),
            het("FCA1", Substitution("G", 2, "C"), pos=200),
        ]
        report = analyse(variants)
        assert [c.gene for c in report.compound_genes] == ["FCA1"]

    def test_a_resolver_canonicalises_the_group_name(self):
        from mycoamr.panels import canonical_gene

        variants = [
            het("FCA1", Substitution("A", 1, "T"), pos=100),
            het("FCA1", Substitution("G", 2, "C"), pos=200),
        ]
        report = analyse(
            variants,
            None,
            lambda n: canonical_gene(n, "Candida albicans"),
        )
        assert [c.gene for c in report.compound_genes] == ["FCY1"], (
            "the panel calls this gene FCY1; a compound het grouped under the "
            "annotator's FCA1 can never be matched by canonical_gene"
        )

    def test_the_cohort_pipeline_resolves_gene_names(self):
        """The regression: the cohort used to call analyse() with no resolver."""
        import inspect

        from mycoamr.cohort import metrics

        source = inspect.getsource(metrics.analyse)
        assert "phase_analyse(variants)" not in source, (
            "cohort.metrics.analyse must pass a resolve_gene callable to "
            "phase_analyse, or the phase of any gene whose consequence name "
            "differs from its panel name is silently lost"
        )
        assert "canonical_gene" in source

    def test_two_names_for_one_gene_group_together(self):
        """FCA1 and FCY1 in one isolate are one gene, not two."""
        from mycoamr.panels import canonical_gene

        variants = [
            het("FCA1", Substitution("A", 1, "T"), pos=100),
            het("FCY1", Substitution("G", 2, "C"), pos=200),
        ]
        report = analyse(
            variants,
            None,
            lambda n: canonical_gene(n, "Candida albicans"),
        )
        assert len(report.compound_genes) == 1
        assert report.compound_genes[0].gene == "FCY1"
        assert report.compound_genes[0].n_variants == 2
