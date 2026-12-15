"""Tests for the core data model."""

import pytest

from mycoamr.model import (
    Call,
    Confidence,
    MutationType,
    Phenotype,
    ResistanceRecord,
    Sample,
    Substitution,
    Zygosity,
)


class TestConfidence:
    def test_sign_gives_direction(self):
        assert Confidence(1).direction == "resistance"
        assert Confidence(-3).direction == "sensitivity"

    def test_magnitude_gives_strength(self):
        assert Confidence(-3).strength == 3
        assert Confidence(3).strength == 3

    def test_strongest_and_weakest_meanings(self):
        assert "engineered" in Confidence(1).meaning
        assert "no further validation" in Confidence(8).meaning

    def test_negative_dms_score_keeps_its_meaning(self):
        # -3 is 58% of FungAMR. It means DMS showed NO resistance.
        c = Confidence(-3)
        assert c.direction == "sensitivity"
        assert "competition assay" in c.meaning

    @pytest.mark.parametrize("bad", [0, 9, -9, 100])
    def test_rejects_out_of_range(self, bad):
        with pytest.raises(ValueError):
            Confidence(bad)


class TestSubstitution:
    def test_roundtrips_fungamr_notation(self):
        assert str(Substitution("G", 1262, "A")) == "G1262A"

    def test_emits_hgvs(self):
        assert Substitution("E", 133, "D").to_hgvs() == "p.E133D"


def _record(score: int) -> ResistanceRecord:
    return ResistanceRecord(
        species="Candida albicans",
        gene="ERG11",
        drug="fluconazole",
        mutation=Substitution("Y", 132, "F"),
        mutation_type=MutationType.SNP,
        confidence=Confidence(score),
        source_db="fungamr",
    )


class TestCall:
    def test_unmatched_variant_is_novel(self):
        call = Call(
            gene="ERG251",
            mutation=Substitution("W", 145, "*"),
            zygosity=Zygosity.HETEROZYGOUS,
            allele_fraction=0.48,
        )
        assert call.is_novel
        assert call.phenotypes == set()

    def test_posterior_fields_are_carried_and_validated(self):
        call = Call(
            gene="ERG11",
            mutation=Substitution("Y", 132, "F"),
            zygosity=Zygosity.HETEROZYGOUS,
            allele_fraction=0.5,
            zygosity_posterior=[0.1, 0.8, 0.1],
            loh_posterior=0.25,
        )
        assert call.zygosity_posterior == (0.1, 0.8, 0.1)
        assert call.loh_posterior == 0.25

        bare = Call(
            gene="ERG11",
            mutation=Substitution("Y", 132, "F"),
            zygosity=Zygosity.HETEROZYGOUS,
            allele_fraction=0.5,
        )
        assert bare.zygosity_posterior is None
        assert bare.loh_posterior is None

        with pytest.raises(ValueError, match="sum to 1"):
            Call(
                gene="ERG11", mutation=Substitution("Y", 132, "F"),
                zygosity=Zygosity.HETEROZYGOUS, allele_fraction=0.5,
                zygosity_posterior=(0.5, 0.5, 0.5),
            )
        with pytest.raises(ValueError, match="loh_posterior"):
            Call(
                gene="ERG11", mutation=Substitution("Y", 132, "F"),
                zygosity=Zygosity.HETEROZYGOUS, allele_fraction=0.5,
                loh_posterior=1.5,
            )

    def test_conflicting_sources_are_reported_not_resolved(self):
        call = Call(
            gene="ERG11",
            mutation=Substitution("Y", 132, "F"),
            zygosity=Zygosity.HETEROZYGOUS,
            allele_fraction=0.5,
            matched=(_record(1), _record(-3)),
        )
        assert call.phenotypes == {Phenotype.RESISTANCE, Phenotype.SENSITIVITY}


class TestSample:
    def test_heterozygous_subset_is_what_other_tools_lose(self):
        het = Call("ERG251", Substitution("W", 145, "*"), Zygosity.HETEROZYGOUS, 0.48)
        hom = Call("ERG11", Substitution("Y", 132, "F"), Zygosity.HOMOZYGOUS_ALT, 0.99)
        sample = Sample("isolate_120", "Candida albicans", 2, [het, hom])

        assert sample.heterozygous() == [het]
        assert len(sample.novel()) == 2

    def test_erg251_case_is_representable(self):
        """The motivating case: heterozygous nonsense, absent from FungAMR.

        A tool that collapsed this to a haploid call, or that reported
        "no resistance mutations found", would lose the finding entirely.
        """
        sample = Sample(
            isolate_id="120",
            species="Candida albicans",
            declared_ploidy=2,
            calls=[
                Call(
                    gene="ERG251",
                    mutation=Substitution("W", 145, "*"),
                    zygosity=Zygosity.HETEROZYGOUS,
                    allele_fraction=0.48,
                    matched=(),
                )
            ],
            reference_genome="SC5314_A21",
        )
        (call,) = sample.heterozygous()
        assert call.is_novel
        assert str(call.mutation) == "W145*"
        assert sample.declared_ploidy == 2
