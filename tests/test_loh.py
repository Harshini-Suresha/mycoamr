"""Tests for LOH scanning and the two haploid panels."""

import pytest

from mycoamr.model import Zygosity
from mycoamr.panels import (
    CANDIDA_ALBICANS,
    CANDIDOZYMA_AURIS,
    NAKASEOMYCES_GLABRATUS,
    PANELS,
    canonical_gene,
    get_panel,
    paralogs_for,
)
from mycoamr.variants import AFSource, Variant
from mycoamr.zygosity import SCOTT_2025_COUNTING, merge_adjacent, scan


def variant(chrom, pos, af, measured=True):
    return Variant(
        chrom=chrom, pos=pos, ref="A", alt="T", genotype="0/1",
        allele_fraction=af,
        af_source=AFSource.FORMAT_AD if measured else AFSource.GENOTYPE_ONLY,
        filter_="PASS",
    )


def genome(het_fraction=0.75, loh_region=None, per_chrom=400, step=500):
    """Synthetic genome-wide variants, optionally with an LOH tract."""
    import random

    random.seed(7)
    out = []
    for chrom in ("chr1", "chr2", "chr3"):
        for i in range(per_chrom):
            pos = i * step + 1
            in_loh = (
                loh_region is not None
                and chrom == loh_region[0]
                and loh_region[1] <= pos <= loh_region[2]
            )
            if in_loh:
                af = 1.0
            else:
                af = 0.5 if random.random() < het_fraction else 1.0
            out.append(variant(chrom, pos, af))
    return out


class TestRefusals:
    """``usable=False`` and "no LOH found" are different statements."""

    def test_haploid_species_refused(self):
        report = scan(genome(), "Aspergillus fumigatus", ploidy=1)
        assert not report.usable
        assert "haploid" in report.refusal
        assert report.candidates == []

    def test_sparse_vcf_refused(self):
        """A resistance-gene VCF cannot support a genome-wide statistic."""
        report = scan(genome()[:12], "Candida albicans", ploidy=2)
        assert not report.usable
        assert "genome-wide" in report.refusal

    def test_no_variants_refused(self):
        report = scan([], "Candida albicans", ploidy=2)
        assert not report.usable
        assert "no variants" in report.refusal

    def test_fully_homozygous_input_refused(self):
        """Either not a het diploid, or a haploid-mode VCF."""
        variants = [variant("chr1", i * 500 + 1, 1.0) for i in range(400)]
        report = scan(variants, "Candida albicans", ploidy=2)
        assert not report.usable
        assert "zero" in report.refusal

    def test_summary_states_the_refusal(self):
        report = scan([], "Candida albicans", ploidy=2)
        assert report.summary.startswith("LOH not assessed")


class TestDetection:
    def test_recovers_a_seeded_tract(self):
        report = scan(
            genome(loh_region=("chr3", 100_000, 200_000)),
            "Candida albicans",
            ploidy=2,
        )
        assert report.usable
        assert merge_adjacent(report.candidates) == [("chr3", 100_000, 200_000)]

    def test_no_false_positives_without_a_tract(self):
        report = scan(genome(), "Candida albicans", ploidy=2)
        assert report.usable
        assert report.candidates == []

    def test_baseline_is_reported(self):
        report = scan(genome(het_fraction=0.75), "Candida albicans", ploidy=2)
        assert report.genome_median_het_fraction == pytest.approx(0.75, abs=0.1)

    def test_depletion_ratio_is_configurable(self):
        """An analytical choice, overridable like the zygosity windows."""
        variants = genome(loh_region=("chr3", 100_000, 200_000))
        strict = scan(variants, "Candida albicans", ploidy=2, depletion_ratio=0.0)
        loose = scan(variants, "Candida albicans", ploidy=2, depletion_ratio=0.9)
        assert len(loose.candidates) >= len(strict.candidates)

    def test_uses_the_counting_thresholds_by_default(self):
        """The narrower window exists for exactly this statistic."""
        import inspect

        default = inspect.signature(scan).parameters["thresholds"].default
        assert default is SCOTT_2025_COUNTING

    def test_min_markers_excludes_thin_windows(self):
        report = scan(
            genome(), "Candida albicans", ploidy=2, min_markers=1000
        )
        assert not report.usable


class TestWindows:
    def test_het_fraction(self):
        from mycoamr.zygosity import Window

        w = Window("chr1", 0, 10_000, heterozygous=3, homozygous=1, unknown=5)
        assert w.informative == 4
        assert w.het_fraction == pytest.approx(0.75)

    def test_empty_window_has_no_fraction(self):
        from mycoamr.zygosity import Window

        w = Window("chr1", 0, 10_000, 0, 0, 7)
        assert w.het_fraction is None

    def test_unmeasured_af_falls_back_to_genotype(self):
        variants = [
            variant("chr1", i * 500 + 1, None, measured=False)
            for i in range(400)
        ]
        report = scan(variants, "Candida albicans", ploidy=2)
        # GT was 0/1, so these count as heterozygous rather than vanishing.
        assert report.windows_informative > 0


class TestMergeAdjacent:
    def test_empty(self):
        assert merge_adjacent([]) == []

    def test_separate_chromosomes_not_merged(self):
        report = scan(
            genome(loh_region=("chr3", 100_000, 200_000)),
            "Candida albicans",
            ploidy=2,
        )
        tracts = merge_adjacent(report.candidates)
        assert all(t[0] == "chr3" for t in tracts)


class TestHaploidPanels:
    @pytest.mark.parametrize(
        "panel", [CANDIDOZYMA_AURIS, NAKASEOMYCES_GLABRATUS]
    )
    def test_declared_haploid(self, panel):
        assert panel.ploidy == 1
        assert panel.is_haploid

    def test_candida_albicans_remains_the_only_diploid(self):
        """Which is why the diploid case is the underserved one."""
        diploid = [p for p in PANELS.values() if not p.is_haploid]
        assert diploid == [CANDIDA_ALBICANS]

    @pytest.mark.parametrize(
        "species",
        ["Candidozyma auris", "Nakaseomyces glabratus"],
    )
    def test_registered_and_findable(self, species):
        assert get_panel(species) is not None
        assert get_panel(species.upper()) is not None

    @pytest.mark.parametrize(
        "panel", [CANDIDOZYMA_AURIS, NAKASEOMYCES_GLABRATUS]
    )
    def test_sources_are_verifiable_pmids(self, panel):
        for gene in panel.genes:
            assert "PMID:" in gene.source

    @pytest.mark.parametrize(
        "panel", [CANDIDOZYMA_AURIS, NAKASEOMYCES_GLABRATUS]
    )
    def test_names_are_canonical(self, panel):
        for gene in panel.genes:
            assert canonical_gene(gene.name, panel.species) == gene.name


class TestGlabratusFksParalogs:
    """FKS2 carries more echinocandin evidence than FKS1 here.

    Merging them would misattribute the commoner mechanism to the wrong gene.
    """

    @pytest.mark.parametrize("name", ["Fks1", "Fks2", "Fks3"])
    def test_stay_distinct(self, name):
        assert canonical_gene(name, "Nakaseomyces glabratus") == name

    def test_all_three_protected(self):
        assert set(paralogs_for("Nakaseomyces glabratus")) == {
            "Fks1", "Fks2", "Fks3",
        }

    def test_all_three_in_the_panel(self):
        names = {g.name for g in NAKASEOMYCES_GLABRATUS.genes}
        assert {"Fks1", "Fks2", "Fks3"} <= names

    def test_the_candida_gsc1_rule_does_not_leak_here(self):
        assert canonical_gene("Gsc1", "Candida albicans") == "FKS1"
        assert canonical_gene("Fks1", "Nakaseomyces glabratus") == "Fks1"

    def test_saccharomyces_fks_paralogs_protected_too(self):
        assert set(paralogs_for("Saccharomyces cerevisiae")) == {"Fks1", "Fks2"}


class TestPanelContent:
    def test_glabratus_erg11_is_noted_as_minor(self):
        """41 records against Pdr1's 1,232 - an ERG11 panel misses most."""
        erg11 = NAKASEOMYCES_GLABRATUS.get("Erg11")
        assert "minor" in erg11.role

    def test_msh2_is_flagged_as_a_rate_effect(self):
        """Hypermutation raises the rate of resistance, not resistance."""
        msh2 = NAKASEOMYCES_GLABRATUS.get("Msh2")
        assert "RATE" in msh2.role or "rate" in msh2.role

    def test_auris_tac1b_is_not_albicans_tac1(self):
        tac1b = CANDIDOZYMA_AURIS.get("Tac1B")
        assert tac1b is not None
        assert CANDIDOZYMA_AURIS.get("TAC1") is None

    def test_auris_note_records_the_aneuploidy_route(self):
        assert "aneuploid" in CANDIDOZYMA_AURIS.note.lower()

    def test_auris_note_records_why_haploidy_matters(self):
        assert "buffered" in CANDIDOZYMA_AURIS.note


class TestLOHMap:
    """Carrying LOH through to individual calls."""

    def test_contains(self):
        from mycoamr.zygosity import LOHMap

        m = LOHMap([("chr3", 100_000, 200_000)])
        assert m.contains("chr3", 150_000)
        assert not m.contains("chr3", 250_000)
        assert not m.contains("chr1", 150_000)

    def test_half_open_interval(self):
        from mycoamr.zygosity import LOHMap

        m = LOHMap([("chr1", 100, 200)])
        assert m.contains("chr1", 100)
        assert not m.contains("chr1", 200)

    def test_empty_map_answers_false(self):
        from mycoamr.zygosity import LOHMap

        m = LOHMap([])
        assert not m.contains("chr1", 1)
        assert not m

    def test_unassessed_is_distinct_from_empty(self):
        """"LOH not assessed" and "no LOH found" are different facts."""
        from mycoamr.zygosity import LOHMap

        assert LOHMap([]).assessed
        assert not LOHMap.unassessed().assessed

    def test_from_report_preserves_refusal(self):
        from mycoamr.zygosity import LOHMap

        report = scan([], "Candida albicans", ploidy=2)
        m = LOHMap.from_report(report)
        assert not m.assessed

    def test_from_report_carries_tracts(self):
        from mycoamr.zygosity import LOHMap

        report = scan(
            genome(loh_region=("chr3", 100_000, 200_000)),
            "Candida albicans", ploidy=2,
        )
        m = LOHMap.from_report(report)
        assert m.assessed
        assert m.contains("chr3", 150_000)

    def test_tract_for_names_the_tract(self):
        from mycoamr.zygosity import LOHMap

        m = LOHMap([("chr3", 100_000, 200_000)])
        assert m.tract_for("chr3", 150_000) == ("chr3", 100_000, 200_000)
        assert m.tract_for("chr3", 1) is None


class TestLOHLinkedToCalls:
    """The finding the whole chain exists to produce."""

    def _call_in_tract(self, pos):
        from mycoamr.annotate import ResistanceIndex, annotate
        from mycoamr.model import (
            Confidence, MutationType, ResistanceRecord, Substitution,
        )
        from mycoamr.variants.consequence import Consequence
        from mycoamr.zygosity import LOHMap

        sub = Substitution("Y", 132, "F")
        v = Variant(
            chrom="chr3", pos=pos, ref="A", alt="T", genotype="1/1",
            allele_fraction=0.99, af_source=AFSource.FORMAT_AD, filter_="PASS",
            consequences=(
                Consequence("ERG11", "missense_variant", substitution=sub),
            ),
        )
        rec = ResistanceRecord(
            species="Candida albicans", gene="Erg11", drug="Fluconazole",
            mutation=sub, mutation_type=MutationType.SNP,
            confidence=Confidence(1), source_db="test",
        )
        index = ResistanceIndex([rec], "Candida albicans")
        return annotate(
            [v], index, loh=LOHMap([("chr3", 100_000, 200_000)])
        )

    def test_homozygous_in_tract_is_flagged_as_loh_derived(self):
        from mycoamr.annotate import Caveat

        (call,), report = self._call_in_tract(150_000)
        assert call.call.in_known_loh_region
        assert Caveat.HOMOZYGOUS_BY_LOH in call.caveats
        assert report.homozygous_by_loh == 1

    def test_outside_a_tract_is_not_flagged(self):
        from mycoamr.annotate import Caveat

        (call,), report = self._call_in_tract(500_000)
        assert not call.call.in_known_loh_region
        assert Caveat.HOMOZYGOUS_BY_LOH not in call.caveats
        assert report.homozygous_by_loh == 0

    def test_the_caveat_explains_the_mechanism(self):
        from mycoamr.annotate import Caveat

        text = Caveat.HOMOZYGOUS_BY_LOH.explanation
        assert "losing the other haplotype" in text
        assert "buffering" in text

    def test_annotation_without_loh_flags_nothing(self):
        """An unassessed map must not silently imply absence."""
        from mycoamr.annotate import ResistanceIndex, annotate
        from mycoamr.model import (
            Confidence, MutationType, ResistanceRecord, Substitution,
        )
        from mycoamr.variants.consequence import Consequence

        sub = Substitution("Y", 132, "F")
        v = Variant(
            chrom="chr3", pos=150_000, ref="A", alt="T", genotype="1/1",
            allele_fraction=0.99, af_source=AFSource.FORMAT_AD, filter_="PASS",
            consequences=(
                Consequence("ERG11", "missense_variant", substitution=sub),
            ),
        )
        rec = ResistanceRecord(
            species="Candida albicans", gene="Erg11", drug="Fluconazole",
            mutation=sub, mutation_type=MutationType.SNP,
            confidence=Confidence(1), source_db="test",
        )
        calls, report = annotate(
            [v], ResistanceIndex([rec], "Candida albicans")
        )
        assert report.in_loh_tract == 0
        assert not calls[0].call.in_known_loh_region


class TestLOHInReports:
    def test_text_report_states_a_refusal(self):
        from mycoamr.report import ReportContext, to_text

        report = scan([], "Candida albicans", ploidy=2)
        text = to_text([], ReportContext("ISO", "Candida albicans", "x.vcf"),
                       None, None, report)
        assert "LOSS OF HETEROZYGOSITY" in text
        assert "not assessed" in text

    def test_text_report_lists_tracts(self):
        from mycoamr.report import ReportContext, to_text

        report = scan(
            genome(loh_region=("chr3", 100_000, 200_000)),
            "Candida albicans", ploidy=2,
        )
        text = to_text([], ReportContext("ISO", "Candida albicans", "x.vcf"),
                       None, None, report)
        assert "chr3:100000-200000" in text

    def test_json_carries_tracts_and_usability(self):
        from mycoamr.report import ReportContext, to_dict

        report = scan(
            genome(loh_region=("chr3", 100_000, 200_000)),
            "Candida albicans", ploidy=2,
        )
        data = to_dict([], ReportContext("ISO", "Candida albicans", "x.vcf"),
                       None, None, report)
        assert data["loh"]["usable"] is True
        assert data["loh"]["tracts"][0]["chrom"] == "chr3"

    def test_tsv_has_an_loh_column_before_the_verdict(self):
        from mycoamr.report import TSV_COLUMNS

        assert "in_loh_tract" in TSV_COLUMNS
        assert TSV_COLUMNS.index("in_loh_tract") < TSV_COLUMNS.index("novel")
