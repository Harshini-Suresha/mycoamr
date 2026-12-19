"""The *Candida tropicalis* panel, and the gene naming it depends on.

This file exists because of a defect that actually shipped. Commit 15b0879
fixed ``cohort.metrics.analyse`` grouping phase by the gene name as called,
so ``FCA1``/``FCY1`` and ``GSC1``/``FKS1`` never matched and the phase was
dropped without a word. The *C. tropicalis* panel introduces a third such
pair, and a worse one: Keighley et al. 2022 -- the only cross-sectional
cohort for this species with per-isolate MICs, and the cohort
``ANALYSIS_PLAN.md`` v1.13 registers -- spells ``MRR1`` as ``MMR1``
throughout, while every database spells it ``MRR1``. Unresolved, the paper's
28 MMR1 polymorphisms and the panel's MRR1 entry never meet.

The pair is worse than the earlier ones because it is not a pure synonym:
``MMR1`` in *Saccharomyces cerevisiae* is a real and unrelated gene. So the
rule must merge in one species and must not in another, and both halves are
asserted here.
"""

from typing import ClassVar

import pytest

from mycoamr.panels import (
    AZOLES,
    CANDIDA_TROPICALIS,
    ECHINOCANDINS,
    SYSTEMATIC_ALIASES,
    are_same_gene,
    canonical_gene,
    explain,
    get_panel,
    paralogs_for,
)

SPECIES = "Candida tropicalis"

#: Every gene ``ANALYSIS_PLAN.md`` v1.13 registers as required of this panel.
REGISTERED = ("ERG11", "MRR1", "TAC1", "UPC2", "ERG3", "SNQ2", "TPO3")


class TestPanelIsReachable:
    def test_get_panel_finds_it_by_species(self):
        assert get_panel(SPECIES) is CANDIDA_TROPICALIS

    def test_species_lookup_is_case_and_space_insensitive(self):
        assert get_panel("  candida tropicalis  ") is CANDIDA_TROPICALIS

    def test_it_is_diploid(self):
        """The whole buffering question presupposes two copies."""
        assert CANDIDA_TROPICALIS.ploidy == 2
        assert not CANDIDA_TROPICALIS.is_haploid


class TestRegisteredCoverage:
    @pytest.mark.parametrize("gene", REGISTERED)
    def test_every_registered_gene_is_present(self, gene):
        """v1.13 named these seven as the minimum before the panel is used."""
        assert CANDIDA_TROPICALIS.get(gene) is not None

    def test_the_plan_registered_mmr1_and_the_panel_calls_it_mrr1(self):
        """The plan text says MMR1; this is the same gene, resolved.

        If this ever fails, the plan's requirement is being met in name
        only.
        """
        assert canonical_gene("MMR1", SPECIES) == "MRR1"
        assert CANDIDA_TROPICALIS.get(canonical_gene("MMR1", SPECIES)) is not None

    def test_every_gene_resolves_to_its_own_name(self):
        """A panel entry whose name is not canonical can never be matched.

        ``annotate.match`` keys on ``canonical_gene(name, species)``, so a
        panel gene that resolves to something else is unreachable: the
        annotator would look up a name the panel does not contain.
        """
        for gene in CANDIDA_TROPICALIS.genes:
            assert canonical_gene(gene.name, SPECIES) == gene.name, gene.name

    def test_the_azole_genes_outnumber_the_echinocandin_ones(self):
        """The registered endpoint is a fluconazole one."""
        azole = CANDIDA_TROPICALIS.for_drug_class(AZOLES)
        echino = CANDIDA_TROPICALIS.for_drug_class(ECHINOCANDINS)
        assert len(azole) > len(echino)
        assert {g.name for g in echino} == {"FKS1"}

    def test_fluconazole_target_bears_on_azoles(self):
        erg11 = CANDIDA_TROPICALIS.get("ERG11")
        assert erg11 is not None
        assert AZOLES in erg11.drug_classes


class TestDatabaseIndependence:
    """FungAMR knows six of these genes. The panel is not allowed to care."""

    #: The only *C. tropicalis* genes with FungAMR rows in FungAMR_070425.
    IN_FUNGAMR: ClassVar[set[str]] = {
        "ERG11",
        "FKS1",
        "MDR1",
        "ERG3",
        "CDR1",
        "CDR2",
    }

    def test_fungamr_flags_match_the_release(self):
        covered = {g.name for g in CANDIDA_TROPICALIS.genes if g.in_fungamr}
        assert covered == self.IN_FUNGAMR

    def test_most_of_the_panel_is_absent_from_fungamr(self):
        """If this were empty the panel would be adding nothing."""
        absent = CANDIDA_TROPICALIS.absent_from_fungamr()
        assert len(absent) > len(self.IN_FUNGAMR)

    @pytest.mark.parametrize("gene", ["MRR1", "TAC1", "UPC2", "SNQ2", "TPO3"])
    def test_the_registered_genes_fungamr_lacks_are_flagged_as_such(self, gene):
        entry = CANDIDA_TROPICALIS.get(gene)
        assert entry is not None
        assert entry.in_fungamr is False

    def test_every_gene_cites_a_source(self):
        for gene in CANDIDA_TROPICALIS.genes:
            assert gene.source.strip(), gene.name
            assert gene.role.strip(), gene.name


class TestMrr1NamingIsSpeciesScoped:
    """The half of the rule that merges, and the half that must not."""

    def test_mmr1_and_mrr1_are_one_gene_here(self):
        assert are_same_gene("MMR1", "MRR1", SPECIES)
        assert canonical_gene("Mmr1", SPECIES) == "MRR1"
        assert canonical_gene("mmr1", SPECIES) == "MRR1"

    def test_they_are_not_merged_in_saccharomyces(self):
        """S. cerevisiae MMR1 is a Myo2p receptor, not a transcription factor."""
        assert not are_same_gene("Mmr1", "Mrr1", "Saccharomyces cerevisiae")

    def test_saccharomyces_records_them_as_distinct(self):
        assert "Mmr1" in paralogs_for("Saccharomyces cerevisiae")
        assert "Mrr1" in paralogs_for("Saccharomyces cerevisiae")

    @pytest.mark.parametrize(
        "species", ["Candida albicans", "Candida parapsilosis", "Clavispora lusitaniae"]
    )
    def test_other_candida_species_are_not_swept_in(self, species):
        """FungAMR carries Mrr1 for these, and no MMR1 spelling at all.

        Widening the rule to them would assert a synonymy nothing in the
        record supports.
        """
        assert canonical_gene("Mmr1", species) == "Mmr1"

    def test_the_merge_is_explainable(self):
        text = explain("Mmr1", SPECIES)
        assert "MRR1" in text
        assert "cerevisiae" in text


class TestOtherNamesResolveHere:
    """The rules scoped to this species, exercised against it directly."""

    @pytest.mark.parametrize("alias", ["Erg11", "Erg16", "Cyp51", "Cyp51A"])
    def test_cyp51_aliases_reach_the_panel_entry(self, alias):
        resolved = canonical_gene(alias, SPECIES)
        assert resolved == "ERG11"
        assert CANDIDA_TROPICALIS.get(resolved) is not None

    def test_gsc1_is_not_merged_here(self):
        """The GSC1/FKS1 rule is scoped to other species, and stays so.

        Recorded rather than silently inherited: FungAMR carries no GSC1
        spelling for *C. tropicalis*, so there is nothing to merge, and
        broadening the rule on the assumption that there might be is how a
        curated synonym list stops being curated.
        """
        assert canonical_gene("Gsc1", SPECIES) == "Gsc1"
        assert canonical_gene("Fks1", SPECIES) == "Fks1"

    def test_efflux_paralogues_stay_apart(self):
        assert not are_same_gene("Cdr1", "Cdr2", SPECIES)
        assert not are_same_gene("Cdr1", "Mdr1", SPECIES)
        assert "Cdr1" in paralogs_for(SPECIES)
        assert "Cdr2" in paralogs_for(SPECIES)

    def test_mdr1_and_mrr1_are_not_confused(self):
        """One is the pump, the other its regulator; the names differ by a letter."""
        assert not are_same_gene("Mdr1", "Mrr1", SPECIES)
        assert not are_same_gene("Mdr1", "Mmr1", SPECIES)


class TestPanelOnlyIsCaseInsensitive:
    """Panels and FungAMR disagree on casing, and the difference used to count.

    ``annotate.match`` separates "novel in a gene the database describes" from
    "novel in a gene only the panel knows about", which is the distinction the
    panel exists to draw. It did so with a set difference over raw strings.
    This panel says ``ERG3``; FungAMR says ``Erg3``. Five described genes were
    therefore reported as absent from the database -- not a wrong endpoint,
    but a wrong account of why a variant was reported, which is the thing this
    package sells.
    """

    def test_the_database_genes_are_not_called_panel_only(self):
        from mycoamr.annotate.match import ResistanceIndex
        from mycoamr.databases import fungamr

        records, _ = fungamr.load()
        records = list(records)
        index = ResistanceIndex(records, species=SPECIES)
        panel = get_panel(SPECIES)
        assert panel is not None

        db_upper = {g.upper() for g in index.genes}
        panel_only = {g for g in panel.names() if g.upper() not in db_upper}

        # The six genes FungAMR describes must not appear here, whatever case
        # either side spells them in.
        assert not (panel_only & {"ERG11", "FKS1", "MDR1", "ERG3", "CDR1", "CDR2"})
        # And the genes it really does not describe must.
        assert {"MRR1", "TAC1", "UPC2", "SNQ2", "TPO3"} <= panel_only

    def test_a_naive_difference_would_have_got_it_wrong(self):
        """Pins the bug, so a revert cannot pass silently."""
        from mycoamr.annotate.match import ResistanceIndex
        from mycoamr.databases import fungamr

        records, _ = fungamr.load()
        records = list(records)
        index = ResistanceIndex(records, species=SPECIES)
        panel = get_panel(SPECIES)
        assert panel is not None
        naive = panel.names() - index.genes
        assert naive & {"ERG3", "CDR1", "MDR1"}, (
            "the casing mismatch this test guards against has gone away; "
            "if FungAMR or the panel was renamed, retire this test"
        )


class TestSystematicAliasesMatchTheAssembly:
    """The locus-tag map, checked against the GFF the cohort is called on.

    ``data/reference/ctropicalis_panel_loci.tsv`` is produced by
    ``examples/make_ctropicalis_panel_loci.py`` from the RefSeq GFF for
    ``GCF_000006335.3`` and cross-checked against Keighley et al.'s Table S3.
    A map entry that does not correspond to a gene in that assembly is a
    guess, and these tests are what stops one being added.
    """

    @staticmethod
    def loci() -> list[dict[str, str]]:
        import csv
        from pathlib import Path

        path = Path(__file__).resolve().parents[1] / (
            "data/reference/ctropicalis_panel_loci.tsv"
        )
        with path.open() as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    def test_the_table_covers_the_whole_panel(self):
        rows = self.loci()
        assert {r["gene"] for r in rows} == CANDIDA_TROPICALIS.names()

    def test_every_gene_is_found_once(self):
        rows = self.loci()
        assert len(rows) == len(CANDIDA_TROPICALIS.genes)

    def test_three_genes_reach_the_panel_only_through_a_locus_tag(self):
        """If this ever reads zero, the GFF changed and the map is dead code."""
        unnamed = {r["gene"] for r in self.loci() if r["named_in_gff"] == "no"}
        assert unnamed == {"FKS1", "CDR1", "FLU1"}

    def test_each_mapped_tag_is_that_gene_in_the_assembly(self):
        rows = {r["locus_tag"]: r for r in self.loci()}
        for tag, gene in SYSTEMATIC_ALIASES[SPECIES.lower()].items():
            row = rows.get(tag.upper())
            assert row is not None, f"{tag} is in no panel-gene row"
            assert row["gene"] == gene

    def test_the_map_covers_exactly_the_unnamed_genes(self):
        """No more, no less.

        Fewer and a variant is dropped; more and the map is asserting a
        name the GFF already supplies, which is where a wrong one would
        hide.
        """
        mapped = set(SYSTEMATIC_ALIASES[SPECIES.lower()].values())
        unnamed = {r["gene"] for r in self.loci() if r["named_in_gff"] == "no"}
        assert mapped == unnamed

    def test_the_papers_coordinates_agree_where_it_gives_them(self):
        rows = self.loci()
        checked = [r for r in rows if r["table_s3_gene"]]
        assert len(checked) >= 14
        assert all(r["table_s3_agrees"] == "yes" for r in checked)

    def test_a_locus_tag_is_recognised_as_systematic(self):
        """Otherwise the resolver hook in annotate.match never fires."""
        from mycoamr.panels import looks_like_systematic_id, parse_systematic_name

        assert looks_like_systematic_id("CTRG_04661")
        assert parse_systematic_name("CTRG_04661").scheme == "ctrg"
        assert parse_systematic_name("CTRG_04661").haplotype is None

    def test_an_uncurated_tag_keeps_its_identity(self):
        """The conservative failure: no guessing from the tag's neighbours.

        CTRG_02606 is a real ABC transporter that Table S3 calls CDR1 -- the
        name it also gives CTRG_02526. Both cannot be right, so neither is
        assumed.
        """
        assert canonical_gene("CTRG_02606", SPECIES) == "CTRG_02606"
        assert canonical_gene("CTRG_02576", SPECIES) == "CTRG_02576"

    def test_the_map_does_not_leak_to_other_species(self):
        """C. albicans has its own GSL1/GSL2, and no CTRG tags at all."""
        for species in ("Candida albicans", "Nakaseomyces glabratus"):
            assert canonical_gene("CTRG_04661", species) == "CTRG_04661"

    def test_a_mapped_tag_reaches_its_panel_entry(self):
        for tag in SYSTEMATIC_ALIASES[SPECIES.lower()]:
            resolved = canonical_gene(tag, SPECIES)
            assert CANDIDA_TROPICALIS.get(resolved) is not None
