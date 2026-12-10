"""Tests for CGD identifier resolution.

The fixture rows are copied from the real
``C_albicans_SC5314_version_A22-s09-m01-r01_chromosomal_feature.tab``,
including the ERG251/ERG25 collision and the nameless B haplotype. Figures
quoted in docstrings were measured against that file.
"""

from pathlib import Path

import pytest

from mycoamr.annotate import ResistanceIndex, annotate
from mycoamr.databases import cgd
from mycoamr.databases.cgd import Ambiguous, GeneResolver, Resolution
from mycoamr.model import (
    Confidence,
    MutationType,
    ResistanceRecord,
    Substitution,
)
from mycoamr.variants import AFSource, Variant
from mycoamr.variants.consequence import Consequence

SPECIES = "Candida albicans"


def _row(feature, gene, aliases, ftype="ORF|Verified", chrom="Ca22chr5A"):
    cols = [""] * 18
    cols[0], cols[1], cols[2], cols[3], cols[4] = (
        feature, gene, aliases, ftype, chrom,
    )
    return "\t".join(cols)


#: Real rows. ERG251 is the standard name of C4_01530C_A *and* an alias of
#: ERG25 - the collision that would silently misattribute the 2025 tolerance
#: finding to the wrong gene.
FIXTURE_ROWS = (
    "! File name: fixture\n"
    "! Genome version: A22-s09-m01-r01\n"
    + _row(
        "C5_00660C_A", "ERG11",
        "orf19.8538|ERG16|CYP51|P45014DM|CaO19.922|orf19.922|C5_00660C_B"
        "|C5_00660C|CAWG_04460",
    ) + "\n"
    # The B haplotype is its own row with NO gene name.
    + _row("C5_00660C_B", "", "", "ORF", "Ca22chr5B") + "\n"
    + _row(
        "C4_01530C_A", "ERG251",
        "orf19.12101|ERG252|CaO19.4631|orf19.4631|C4_01530C_B|C4_01530C"
        "|CAWG_03631",
        chrom="Ca22chr4A",
    ) + "\n"
    + _row("C4_01530C_B", "", "", "ORF", "Ca22chr4B") + "\n"
    + _row(
        "CR_02370W_A", "ERG25",
        "orf19.11216|ERG251|CaO19.3732|orf19.3732|CR_02370W_B|CR_02370W",
        "ORF|Uncharacterized", "Ca22chrRA",
    ) + "\n"
    + _row(
        "C3_06360C_A", "CYP5",
        "CYP51|CPR51|CYP3|orf19.7421|C3_06360C_B|C3_06360C",
        chrom="Ca22chr3A",
    ) + "\n"
)


@pytest.fixture
def resolver(tmp_path) -> GeneResolver:
    path = tmp_path / "features.tab"
    path.write_text(FIXTURE_ROWS, encoding="utf-8")
    return GeneResolver(path)


class TestTheErg251Collision:
    """ERG251 is both a standard gene name and an alias of a different gene.

    A naive alias map resolves ERG251 to ERG25 and attributes the azole
    tolerance finding to the wrong gene. 261 aliases collide this way in the
    real file.
    """

    def test_standard_name_wins_over_alias(self, resolver):
        result = resolver.resolve("ERG251")
        assert isinstance(result, Resolution)
        assert result.gene_name == "ERG251"
        assert result.feature_name == "C4_01530C_A"
        assert result.matched_as == "standard_name"

    def test_not_resolved_to_erg25(self, resolver):
        assert resolver.gene_name_for("ERG251") != "ERG25"

    def test_erg25_still_resolves_to_itself(self, resolver):
        assert resolver.gene_name_for("ERG25") == "ERG25"


class TestHaplotypes:
    """CGD names the A haplotype and leaves B blank.

    6,694 of 6,699 _B features in the real file have no gene name. A variant
    called on haplotype B would never reach its gene, which for a
    zygosity-aware tool defeats the purpose.
    """

    def test_a_haplotype_resolves(self, resolver):
        result = resolver.resolve("C5_00660C_A")
        assert result.gene_name == "ERG11"
        assert result.haplotype == "A"

    def test_b_haplotype_resolves_to_the_same_gene(self, resolver):
        result = resolver.resolve("C5_00660C_B")
        assert result.gene_name == "ERG11"
        assert result.haplotype == "B"

    def test_bare_locus_resolves(self, resolver):
        result = resolver.resolve("C5_00660C")
        assert result.gene_name == "ERG11"
        assert result.haplotype is None

    def test_haplotype_is_reported_not_discarded(self, resolver):
        a = resolver.resolve("C4_01530C_A")
        b = resolver.resolve("C4_01530C_B")
        assert a.gene_name == b.gene_name == "ERG251"
        assert (a.haplotype, b.haplotype) == ("A", "B")


class TestAmbiguityIsRefused:
    def test_cyp51_is_ambiguous_in_cgd(self, resolver):
        """CGD lists CYP51 for ERG11 (azole target) and CYP5 (a cyclophilin)."""
        result = resolver.resolve("CYP51")
        assert isinstance(result, Ambiguous)
        assert len(result) == 2
        assert {c[1] for c in result.candidates} == {"ERG11", "CYP5"}

    def test_ambiguous_names_do_not_produce_a_gene(self, resolver):
        assert resolver.gene_name_for("CYP51") is None

    def test_unambiguous_alias_resolves(self, resolver):
        result = resolver.resolve("ERG16")
        assert result.gene_name == "ERG11"
        assert result.matched_as == "alias"

    def test_orf19_ids_resolve(self, resolver):
        assert resolver.gene_name_for("orf19.922") == "ERG11"
        assert resolver.gene_name_for("orf19.8538") == "ERG11"

    def test_unknown_name_returns_none(self, resolver):
        assert resolver.resolve("NotAGene") is None

    def test_case_insensitive(self, resolver):
        assert resolver.gene_name_for("erg11") == "ERG11"
        assert resolver.gene_name_for("c5_00660c_a") == "ERG11"


class TestReport:
    def test_counts_the_ambiguity_it_found(self, resolver):
        report = resolver.report()
        assert report.features == 6
        assert report.aliases_naming_several_features >= 1
        assert report.aliases_colliding_with_a_standard_name >= 1

    def test_release_is_pinned(self):
        assert cgd.RELEASE in cgd.SOURCE_URL

    def test_cache_is_outside_the_package(self):
        pkg_dir = Path(cgd.__file__).parent
        assert pkg_dir not in cgd.cache_path().parents

    def test_licence_position_is_recorded(self):
        """CGD states no licence; the fetch-only stance must be explicit."""
        assert "never redistributed" in cgd.LICENSE


class TestIntegrationWithAnnotation:
    def _systematic_variant(self, gene):
        sub = Substitution("Y", 132, "F")
        return Variant(
            chrom="chr5", pos=1000, ref="A", alt="T", genotype="0/1",
            allele_fraction=0.53, af_source=AFSource.FORMAT_AD, filter_="PASS",
            consequences=(
                Consequence(gene, "missense_variant", substitution=sub),
            ),
        )

    @pytest.fixture
    def index(self):
        return ResistanceIndex(
            [
                ResistanceRecord(
                    species=SPECIES, gene="Erg11", drug="Fluconazole",
                    mutation=Substitution("Y", 132, "F"),
                    mutation_type=MutationType.SNP, confidence=Confidence(1),
                    source_db="test",
                )
            ],
            SPECIES,
        )

    def test_without_a_resolver_the_match_is_missed(self, index):
        """Y132F - the commonest azole resistance mutation - reported novel."""
        calls, report = annotate(
            [self._systematic_variant("C5_00660C_A")], index,
            restrict_to_genes_of_interest=False,
        )
        assert report.systematic_ids == 1
        assert report.systematic_ids_resolved == 0
        assert all(c.is_novel for c in calls)

    def test_with_a_resolver_it_matches(self, index, resolver):
        calls, report = annotate(
            [self._systematic_variant("C5_00660C_A")], index,
            restrict_to_genes_of_interest=False, resolver=resolver,
        )
        assert report.systematic_ids_resolved == 1
        assert report.matched == 1
        assert calls[0].canonical_gene == "ERG11"

    def test_b_haplotype_also_matches(self, index, resolver):
        """The case CGD's A-centric naming would otherwise lose."""
        calls, report = annotate(
            [self._systematic_variant("C5_00660C_B")], index,
            restrict_to_genes_of_interest=False, resolver=resolver,
        )
        assert report.matched == 1
        assert calls[0].canonical_gene == "ERG11"

    def test_orf19_also_matches(self, index, resolver):
        calls, report = annotate(
            [self._systematic_variant("orf19.922")], index,
            restrict_to_genes_of_interest=False, resolver=resolver,
        )
        assert report.matched == 1
