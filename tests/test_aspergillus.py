"""Tests for the second species, and the bugs adding it exposed.

*Aspergillus fumigatus* was chosen as the second panel deliberately: it is
haploid where the design assumed diploid, it has genuine Cyp51A/Cyp51B
paralogues, and its canonical mechanisms are promoter tandem repeats in
combination with substitutions. Each of those stressed a different assumption,
and two of them broke.
"""

import pytest

from mycoamr.annotate import Caveat, ResistanceIndex, annotate
from mycoamr.model import (
    Confidence,
    MutationType,
    ResistanceRecord,
    StructuralChange,
    Substitution,
    Zygosity,
)
from mycoamr.panels import (
    ASPERGILLUS_FUMIGATUS,
    CANDIDA_ALBICANS,
    canonical_gene,
    get_panel,
)
from mycoamr.variants import AFSource, Variant
from mycoamr.variants.consequence import Consequence

SPECIES = "Aspergillus fumigatus"
L98H = Substitution("L", 98, "H")
TR34 = StructuralChange(kind="tandem_repeat", raw="TR34")


def record(mutation, co=(), score=1, gene="Cyp51A", drug="Itraconazole"):
    return ResistanceRecord(
        species=SPECIES,
        gene=gene,
        drug=drug,
        mutation=mutation,
        mutation_type=MutationType.SNP,
        confidence=Confidence(score),
        source_db="test",
        co_mutations=co,
    )


def variant(gene, sub, af=0.99, gt="1/1"):
    return Variant(
        chrom="chr4", pos=100, ref="T", alt="A", genotype=gt,
        allele_fraction=af, af_source=AFSource.FORMAT_AD, filter_="PASS",
        consequences=(
            Consequence(gene, "missense_variant", substitution=sub),
        ),
    )


class TestStructuralChangeStringification:
    """A latent bug: structural changes were keyed by their dataclass repr.

    TR34 is the commonest structural token in FungAMR (445 rows). Before
    StructuralChange.__str__ existed, a lookup for it returned nothing, so the
    dominant azole resistance mechanism in this species was unfindable.
    """

    def test_str_is_the_original_notation(self):
        assert str(TR34) == "TR34"
        assert str(StructuralChange("copy_number", "Chr10x2")) == "Chr10x2"

    def test_lookup_by_notation_works(self):
        index = ResistanceIndex([record(TR34)], SPECIES)
        assert index.lookup("Cyp51A", "TR34")


class TestCombinationRequirements:
    """The bug this species exposed.

    The literature is explicit that neither TR34 nor L98H confers resistance
    alone. FungAMR agrees: L98H as a single mutation appears 4 times, all at
    confidence 8 (weakest), while L98H,TR34 appears 226 times with far
    stronger evidence. Flattening combinations into independent per-mutation
    records lent L98H alone 463 records, 74 of them at strength <=3.
    """

    def test_record_knows_it_needs_a_partner(self):
        rec = record(L98H, co=("TR34",))
        assert rec.requires_combination
        assert rec.missing_from({"L98H"}) == ("TR34",)
        assert not rec.satisfied_by({"L98H"})
        assert rec.satisfied_by({"L98H", "TR34"})

    def test_single_mutation_record_needs_nothing(self):
        assert not record(L98H).requires_combination
        assert record(L98H).satisfied_by(set())

    def test_l98h_alone_does_not_inherit_combination_evidence(self):
        index = ResistanceIndex(
            [record(L98H, co=("TR34",), score=1), record(L98H, score=8)],
            SPECIES,
        )
        (call,), report = annotate(
            [variant("Cyp51A", L98H)], index,
            restrict_to_genes_of_interest=False,
        )
        # Only the standalone record applies.
        assert len(call.call.matched) == 1
        assert call.best_evidence.confidence.score == 8
        assert len(call.requires_more) == 1
        assert Caveat.COMBINATION_INCOMPLETE in call.caveats

    def test_with_the_partner_present_the_evidence_applies(self):
        index = ResistanceIndex([record(L98H, co=("TR34",), score=1)], SPECIES)
        variants = [variant("Cyp51A", L98H), variant("Cyp51A", TR34)]
        calls, report = annotate(
            variants, index, restrict_to_genes_of_interest=False
        )
        l98h = next(c for c in calls if str(c.call.mutation) == "L98H")
        assert l98h.best_evidence.confidence.score == 1
        assert Caveat.COMBINATION_INCOMPLETE not in l98h.caveats

    def test_known_only_in_combination_is_distinct_from_novel(self):
        """The mutation IS catalogued - just not on its own."""
        index = ResistanceIndex([record(L98H, co=("TR34",))], SPECIES)
        (call,), report = annotate(
            [variant("Cyp51A", L98H)], index,
            restrict_to_genes_of_interest=False,
        )
        assert call.known_only_in_combination
        assert call.missing_partners == frozenset({"TR34"})
        assert report.known_only_in_combination == 1

    def test_missing_partners_are_named(self):
        index = ResistanceIndex(
            [record(L98H, co=("TR34", "S297T"))], SPECIES
        )
        (call,), _ = annotate(
            [variant("Cyp51A", L98H)], index,
            restrict_to_genes_of_interest=False,
        )
        assert call.missing_partners == frozenset({"TR34", "S297T"})


class TestHaploidy:
    """The design assumed diploid; this species is haploid."""

    def test_panel_declares_ploidy(self):
        assert ASPERGILLUS_FUMIGATUS.ploidy == 1
        assert ASPERGILLUS_FUMIGATUS.is_haploid
        assert CANDIDA_ALBICANS.ploidy == 2
        assert not CANDIDA_ALBICANS.is_haploid

    def test_intermediate_af_is_not_called_heterozygous_evidence(self):
        """Same allele fraction, different meaning by organism."""
        index = ResistanceIndex([record(L98H)], SPECIES)
        (call,), _ = annotate(
            [variant("Cyp51A", L98H, af=0.50, gt="0/1")], index,
            restrict_to_genes_of_interest=False,
        )
        assert Caveat.INTERMEDIATE_AF_IN_HAPLOID in call.caveats
        assert Caveat.HETEROZYGOUS_EVIDENCE_GAP not in call.caveats

    def test_diploid_species_still_gets_the_evidence_gap(self):
        from mycoamr.model import Substitution as S

        ca_record = ResistanceRecord(
            species="Candida albicans", gene="Erg11", drug="Fluconazole",
            mutation=S("Y", 132, "F"), mutation_type=MutationType.SNP,
            confidence=Confidence(1), source_db="test",
        )
        index = ResistanceIndex([ca_record], "Candida albicans")
        (call,), _ = annotate(
            [variant("ERG11", S("Y", 132, "F"), af=0.50, gt="0/1")], index
        )
        assert Caveat.HETEROZYGOUS_EVIDENCE_GAP in call.caveats
        assert Caveat.INTERMEDIATE_AF_IN_HAPLOID not in call.caveats

    def test_the_caveat_explains_what_it_means_instead(self):
        text = Caveat.INTERMEDIATE_AF_IN_HAPLOID.explanation
        assert "mixed infection" in text
        assert "aneuploid" in text


class TestParalogsInTheSecondSpecies:
    def test_cyp51a_and_cyp51b_are_never_merged(self):
        assert canonical_gene("Cyp51A", SPECIES) == "Cyp51A"
        assert canonical_gene("Cyp51B", SPECIES) == "Cyp51B"

    def test_both_are_in_the_panel_as_separate_genes(self):
        names = {g.name for g in ASPERGILLUS_FUMIGATUS.genes}
        assert {"Cyp51A", "Cyp51B"} <= names

    def test_the_candida_rule_does_not_leak_here(self):
        """ERG11 collapsing is scoped to single-copy species only."""
        assert canonical_gene("Cyp51A", "Candida albicans") == "ERG11"
        assert canonical_gene("Cyp51A", SPECIES) == "Cyp51A"


class TestPanelIntegrity:
    def test_registered_and_findable(self):
        assert get_panel(SPECIES) is ASPERGILLUS_FUMIGATUS
        assert get_panel("aspergillus FUMIGATUS") is ASPERGILLUS_FUMIGATUS

    def test_every_gene_cites_a_verifiable_source(self):
        """Sources are FungAMR PMIDs, not recalled citations."""
        for gene in ASPERGILLUS_FUMIGATUS.genes:
            assert "PMID:" in gene.source

    def test_names_are_canonical(self):
        for gene in ASPERGILLUS_FUMIGATUS.genes:
            assert canonical_gene(gene.name, SPECIES) == gene.name

    def test_agricultural_fungicide_classes_present(self):
        from mycoamr.panels import QOI, SDHI

        assert {g.name for g in ASPERGILLUS_FUMIGATUS.for_drug_class(QOI)} == {
            "Cytochrome b"
        }
        assert {g.name for g in ASPERGILLUS_FUMIGATUS.for_drug_class(SDHI)} == {
            "SdhB"
        }

    def test_non_cyp51a_routes_are_covered(self):
        """20-50% of azole-resistant isolates have no Cyp51A mutation."""
        azole = {g.name for g in ASPERGILLUS_FUMIGATUS.for_drug_class("azole")}
        assert "Hmg1" in azole
        assert "HapE" in azole
