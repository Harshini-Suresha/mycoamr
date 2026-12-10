"""Tests for annotation, panels, and the caveats attached to calls."""

import pytest

from mycoamr.annotate import Caveat, ResistanceIndex, annotate
from mycoamr.model import (
    Confidence,
    MutationType,
    ResistanceRecord,
    Substitution,
    Zygosity,
)
from mycoamr.panels import CANDIDA_ALBICANS, get_panel
from mycoamr.variants import AFSource, Variant
from mycoamr.variants.consequence import Consequence

SPECIES = "Candida albicans"


def record(gene="Erg11", mutation=None, score=1, drug="Fluconazole"):
    return ResistanceRecord(
        species=SPECIES,
        gene=gene,
        drug=drug,
        mutation=mutation or Substitution("Y", 132, "F"),
        mutation_type=MutationType.SNP,
        confidence=Confidence(score),
        source_db="test",
    )


def variant(gene="ERG11", sub=None, af=0.5, source=AFSource.FORMAT_AD, gt="0/1"):
    sub = sub or Substitution("Y", 132, "F")
    return Variant(
        chrom="chr1",
        pos=100,
        ref="A",
        alt="T",
        genotype=gt,
        allele_fraction=af,
        af_source=source,
        filter_="PASS",
        consequences=(
            Consequence(
                gene=gene,
                annotation="missense_variant",
                hgvs_p=f"p.{sub}",
                substitution=sub,
            ),
        ),
    )


class TestIndex:
    def test_filters_by_species(self):
        other = ResistanceRecord(
            species="Aspergillus fumigatus",
            gene="Cyp51A",
            drug="Itraconazole",
            mutation=Substitution("Y", 132, "F"),
            mutation_type=MutationType.SNP,
            confidence=Confidence(1),
            source_db="test",
        )
        idx = ResistanceIndex([record(), other], SPECIES)
        assert len(idx) == 1

    def test_resolves_gene_names_on_the_database_side(self):
        """A record stored as Cyp51 is found when looking up ERG11."""
        idx = ResistanceIndex([record(gene="Cyp51")], SPECIES)
        assert idx.lookup("ERG11", Substitution("Y", 132, "F"))

    def test_resolves_gene_names_on_the_query_side(self):
        idx = ResistanceIndex([record(gene="Erg11")], SPECIES)
        assert idx.lookup("Cyp51", Substitution("Y", 132, "F"))

    def test_merges_synonymous_gene_records(self):
        """Erg11 and Cyp51 records for one mutation land in one bucket."""
        idx = ResistanceIndex([record(gene="Erg11"), record(gene="Cyp51")], SPECIES)
        assert len(idx.lookup("ERG11", Substitution("Y", 132, "F"))) == 2

    def test_knows_gene(self):
        idx = ResistanceIndex([record()], SPECIES)
        assert idx.knows_gene("Cyp51")
        assert not idx.knows_gene("ERG251")


class TestMatching:
    def test_matches_and_reports(self):
        idx = ResistanceIndex([record()], SPECIES)
        calls, report = annotate([variant()], idx)
        assert report.matched == 1
        (call,) = calls
        assert not call.is_novel
        assert call.canonical_gene == "ERG11"
        assert call.drugs == frozenset({"Fluconazole"})

    def test_best_evidence_is_the_strongest_resistance_record(self):
        idx = ResistanceIndex([record(score=5), record(score=1)], SPECIES)
        (call,), _ = annotate([variant()], idx)
        assert call.best_evidence.confidence.score == 1

    def test_best_evidence_ignores_sensitivity_records(self):
        idx = ResistanceIndex([record(score=-3)], SPECIES)
        (call,), _ = annotate([variant()], idx)
        assert call.best_evidence is None
        assert call.call.matched

    def test_duplicate_transcripts_produce_one_call(self):
        sub = Substitution("Y", 132, "F")
        v = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=0.5, af_source=AFSource.FORMAT_AD, filter_="PASS",
            consequences=(
                Consequence("ERG11", "missense_variant", substitution=sub),
                Consequence("Cyp51", "missense_variant", substitution=sub),
            ),
        )
        calls, _ = annotate([v], ResistanceIndex([record()], SPECIES))
        assert len(calls) == 1, "synonymous gene names must not double-report"


class TestTheErg251Case:
    """The failure an end-to-end run found, and the panel fixes.

    ERG251 was shown in 2025 to drive azole tolerance and has zero rows in
    FungAMR. A database-driven annotator discards variants in genes it has
    never heard of, so it reports nothing for exactly the finding that
    motivates this package.
    """

    def _erg251_variant(self):
        return variant(gene="ERG251", sub=Substitution("W", 145, "*"), af=0.51)

    def test_erg251_is_absent_from_the_database(self):
        idx = ResistanceIndex([record()], SPECIES)
        assert not idx.knows_gene("ERG251")

    def test_but_it_is_in_the_panel(self):
        gene = CANDIDA_ALBICANS.get("ERG251")
        assert gene is not None
        assert gene.in_fungamr is False
        assert gene in CANDIDA_ALBICANS.absent_from_fungamr()

    def test_so_the_variant_is_reported_not_dropped(self):
        idx = ResistanceIndex([record()], SPECIES)
        calls, report = annotate([self._erg251_variant()], idx)
        assert len(calls) == 1
        assert calls[0].canonical_gene == "ERG251"
        assert calls[0].is_novel
        assert report.novel_in_panel_gene_absent_from_db == 1

    def test_database_only_mode_still_drops_it(self):
        """Shows what the default is protecting against."""
        idx = ResistanceIndex([record()], SPECIES)
        calls, _ = annotate(
            [self._erg251_variant()], idx, genes_of_interest=idx.genes
        )
        assert calls == []

    def test_its_zygosity_is_preserved(self):
        """Heterozygous is the state that drives tolerance; it must survive."""
        idx = ResistanceIndex([record()], SPECIES)
        (call,), _ = annotate([self._erg251_variant()], idx)
        assert call.zygosity is Zygosity.HETEROZYGOUS

    def test_irrelevant_genes_are_still_filtered(self):
        """The panel widens the net deliberately, not indiscriminately."""
        idx = ResistanceIndex([record()], SPECIES)
        noise = variant(gene="SomeRandomGene", sub=Substitution("K", 34, "Q"))
        calls, report = annotate([noise], idx)
        assert calls == []
        assert report.gene_not_in_database == 1


class TestCaveats:
    def test_heterozygous_match_carries_the_evidence_gap(self):
        idx = ResistanceIndex([record()], SPECIES)
        (call,), _ = annotate([variant(af=0.5)], idx)
        assert Caveat.HETEROZYGOUS_EVIDENCE_GAP in call.caveats

    def test_homozygous_match_does_not(self):
        idx = ResistanceIndex([record()], SPECIES)
        (call,), _ = annotate([variant(af=0.99, gt="1/1")], idx)
        assert Caveat.HETEROZYGOUS_EVIDENCE_GAP not in call.caveats

    def test_conflicting_evidence_is_reported_not_resolved(self):
        idx = ResistanceIndex([record(score=1), record(score=-3)], SPECIES)
        (call,), _ = annotate([variant()], idx)
        assert Caveat.CONFLICTING_EVIDENCE in call.caveats
        assert len(call.phenotypes) == 2

    def test_unmeasured_allele_fraction_is_flagged(self):
        idx = ResistanceIndex([record()], SPECIES)
        v = variant(af=None, source=AFSource.GENOTYPE_ONLY)
        (call,), _ = annotate([v], idx)
        assert Caveat.AF_NOT_MEASURED in call.caveats

    def test_haploid_genotype_is_flagged_as_a_pipeline_signal(self):
        idx = ResistanceIndex([record()], SPECIES)
        (call,), _ = annotate([variant(af=1.0, gt="1")], idx)
        assert Caveat.HAPLOID_GENOTYPE_CALL in call.caveats

    def test_minor_population_is_flagged(self):
        idx = ResistanceIndex([record()], SPECIES)
        (call,), _ = annotate([variant(af=0.08)], idx)
        assert Caveat.POSSIBLE_MINOR_POPULATION in call.caveats

    def test_failed_filters_flagged(self):
        idx = ResistanceIndex([record()], SPECIES)
        v = variant()
        v = Variant(**{**v.__dict__, "filter_": "LowQual"})
        (call,), _ = annotate([v], idx)
        assert Caveat.FAILED_FILTERS in call.caveats

    def test_every_caveat_has_an_explanation(self):
        for caveat in Caveat:
            assert caveat.explanation.strip()

    def test_explain_mentions_zygosity_and_provenance(self):
        idx = ResistanceIndex([record()], SPECIES)
        (call,), _ = annotate([variant(af=0.5)], idx)
        text = call.explain()
        assert "het" in text
        assert "FORMAT/AD" in text


class TestPanel:
    def test_panel_exists_for_candida_albicans(self):
        assert get_panel("Candida albicans") is CANDIDA_ALBICANS
        assert get_panel("candida ALBICANS") is CANDIDA_ALBICANS

    def test_missing_panel_is_none_not_empty(self):
        """'No panel curated' differs from 'no resistance genes'."""
        assert get_panel("Totally Unknown species") is None

    def test_every_gene_cites_a_source(self):
        assert all(g.source.strip() for g in CANDIDA_ALBICANS.genes)

    def test_drug_classes_are_queryable(self):
        from mycoamr.panels import ECHINOCANDINS

        names = {g.name for g in CANDIDA_ALBICANS.for_drug_class(ECHINOCANDINS)}
        assert "FKS1" in names
        assert "ERG11" not in names

    def test_names_are_canonical(self):
        """A panel listing a non-canonical name would never match."""
        from mycoamr.panels import canonical_gene

        for gene in CANDIDA_ALBICANS.genes:
            assert canonical_gene(gene.name, CANDIDA_ALBICANS.species) == gene.name


class TestReportHonesty:
    def test_variants_without_consequences_are_counted(self):
        idx = ResistanceIndex([record()], SPECIES)
        bare = Variant(
            chrom="chr1", pos=1, ref="A", alt="T", genotype="0/1",
            allele_fraction=0.5, af_source=AFSource.FORMAT_AD,
        )
        calls, report = annotate([bare], idx)
        assert calls == []
        assert report.no_consequence == 1

    def test_counts_add_up(self):
        idx = ResistanceIndex([record()], SPECIES)
        variants = [
            variant(),
            variant(gene="ERG251", sub=Substitution("W", 145, "*")),
            variant(gene="Nonsense", sub=Substitution("K", 9, "Q")),
        ]
        calls, report = annotate(variants, idx)
        assert report.calls_out == len(calls)
        assert report.interpretable + report.novel_in_panel_gene_absent_from_db >= 2


class TestSystematicIdWarning:
    """Fail loudly, not silently."""

    def _systematic_variant(self):
        return variant(gene="C5_00660C_A", sub=Substitution("Y", 132, "F"))

    def test_systematic_ids_are_counted(self):
        idx = ResistanceIndex([record()], SPECIES)
        _, report = annotate(
            [self._systematic_variant()], idx,
            restrict_to_genes_of_interest=False,
        )
        assert report.systematic_ids == 1

    def test_they_do_not_match(self):
        """The point of the warning: these cannot match, so the result lies."""
        idx = ResistanceIndex([record()], SPECIES)
        calls, _ = annotate(
            [self._systematic_variant()], idx,
            restrict_to_genes_of_interest=False,
        )
        assert all(c.is_novel for c in calls)

    def test_gene_names_do_not_trigger_the_warning(self):
        idx = ResistanceIndex([record()], SPECIES)
        _, report = annotate([variant()], idx)
        assert report.systematic_ids == 0
