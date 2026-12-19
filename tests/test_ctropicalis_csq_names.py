"""What ``bcftools csq`` actually emits for this cohort, end to end.

The VCF below is not synthetic in the part that matters. It was produced by
``bcftools csq 1.25`` against the real *C. tropicalis* MYA-3404 reference
(``GCF_000006335.3``, ASM633v3) -- the assembly Keighley et al. 2022 used and
the one `ANALYSIS_PLAN.md` v1.13's cohort is called against -- from one
missense change in each of six panel genes. The gene column is the
annotator's own output, unedited.

Three of the six come back as bare locus tags, because that assembly's GFF
declines to name those genes and repeats the tag in ``Name=``:

====================  ==========  ============================
reported as           really      product in the GFF
====================  ==========  ============================
``CTRG_02526``        *CDR1*      PDR-family ABC transporter
``CTRG_04661``        *FKS1*      1,3-beta-glucan synthase
``CTRG_04985``        *FLU1*      MFS transporter
====================  ==========  ============================

Untranslated, each matches no panel gene and no database row, and
``annotate`` drops it. Not with a warning -- the panel silently shrinks from
fifteen genes to the twelve this GFF happens to name, and the echinocandin
target is one of the three lost. The final test here removes the map and
confirms exactly that, so the consequence of a revert is visible rather than
argued about.

The other three show the second half of the problem: ``MRR1`` is what the
assembly calls the gene the paper calls ``MMR1``.
"""

import gzip
from pathlib import Path

import pytest

from mycoamr.annotate.match import ResistanceIndex, annotate
from mycoamr.databases import fungamr
from mycoamr.panels import SYSTEMATIC_ALIASES
from mycoamr.variants.vcf import read_vcf

SPECIES = "Candida tropicalis"

CSQ_VCF = """\
##fileformat=VCFv4.2
##contig=<ID=NW_003020055.1,length=2216334>
##contig=<ID=NW_003020058.1,length=1255791>
##contig=<ID=NW_003020059.1,length=920995>
##contig=<ID=NW_003020060.1,length=802573>
##INFO=<ID=BCSQ,Number=.,Type=String,Description="Haplotype-aware consequence annotation from BCFtools/csq. Format: Consequence|gene|transcript|biotype|strand|amino_acid_change|dna_change">
##FORMAT=<ID=BCSQ,Number=.,Type=Integer,Description="Bitmask of indexes to INFO/BCSQ">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tprobe
NW_003020055.1\t387565\t.\tT\tC\t100\tPASS\tBCSQ=missense|MRR1|rna-XM_002547926.1|protein_coding|-|1148N>1148S|387565T>C\tGT:BCSQ\t0/1:2
NW_003020055.1\t1045282\t.\tT\tC\t100\tPASS\tBCSQ=missense|CTRG_02526|rna-XM_002548183.1|protein_coding|+|4I>4T|1045282T>C\tGT:BCSQ\t0/1:2
NW_003020058.1\t855898\t.\tA\tG\t100\tPASS\tBCSQ=missense|CTRG_04661|rna-XM_002550317.1|protein_coding|+|4Y>4C|855898A>G\tGT:BCSQ\t0/1:2
NW_003020059.1\t344090\t.\tC\tT\t100\tPASS\tBCSQ=missense|CTRG_04985|rna-XM_002550641.1|protein_coding|+|4T>4I|344090C>T\tGT:BCSQ\t0/1:2
NW_003020060.1\t138051\t.\tC\tT\t100\tPASS\tBCSQ=missense|ERG11|rna-XM_002550939.1|protein_coding|-|526C>526Y|138051C>T\tGT:BCSQ\t0/1:2
NW_003020060.1\t204696\t.\tA\tG\t100\tPASS\tBCSQ=missense|TAC1|rna-XM_002550963.1|protein_coding|-|941L>941P|204696A>G\tGT:BCSQ\t0/1:2
"""

#: What each row should resolve to. The genes the panel must end up with.
EXPECTED = {
    "MRR1": "MRR1",
    "CTRG_02526": "CDR1",
    "CTRG_04661": "FKS1",
    "CTRG_04985": "FLU1",
    "ERG11": "ERG11",
    "TAC1": "TAC1",
}


@pytest.fixture(scope="module")
def vcf_path(tmp_path_factory: pytest.TempPathFactory) -> Path:
    path = tmp_path_factory.mktemp("ctrop") / "probe.csq.vcf.gz"
    with gzip.open(path, "wt") as fh:
        fh.write(CSQ_VCF)
    return path


@pytest.fixture(scope="module")
def index() -> ResistanceIndex:
    records, _ = fungamr.load()
    return ResistanceIndex(list(records), species=SPECIES)


class TestEveryPanelGeneSurvives:
    def test_all_six_variants_are_read(self, vcf_path: Path) -> None:
        variants, report = read_vcf(vcf_path)
        assert len(variants) == 6
        assert report.annotated == 6

    def test_nothing_is_dropped_by_the_gene_filter(
        self, vcf_path: Path, index: ResistanceIndex
    ) -> None:
        """The default restricts to genes of interest, which is where it bit."""
        variants, _ = read_vcf(vcf_path)
        calls, _ = annotate(variants, index)
        assert len(calls) == 6

    def test_every_gene_resolves_to_the_right_panel_entry(
        self, vcf_path: Path, index: ResistanceIndex
    ) -> None:
        variants, _ = read_vcf(vcf_path)
        calls, _ = annotate(variants, index)
        resolved = {c.call.gene: c.canonical_gene for c in calls}
        assert resolved == EXPECTED

    def test_the_locus_tags_are_counted_as_systematic(
        self, vcf_path: Path, index: ResistanceIndex
    ) -> None:
        """Three, not zero: the report should say the translation happened."""
        variants, _ = read_vcf(vcf_path)
        _, report = annotate(variants, index)
        assert report.systematic_ids == 3

    def test_the_panel_only_split_is_not_a_casing_artefact(
        self, vcf_path: Path, index: ResistanceIndex
    ) -> None:
        """FungAMR describes ERG11, CDR1 and FKS1 here; it has no MRR1 row.

        Before the ``panel_only`` casing fix, the database-described genes
        were counted as absent from it, because the panel says ``CDR1`` where
        FungAMR says ``Cdr1``.
        """
        variants, _ = read_vcf(vcf_path)
        _, report = annotate(variants, index)
        assert report.novel_in_known_gene == 3
        assert report.novel_in_panel_gene_absent_from_db == 3


class TestWithoutTheMap:
    """The counterfactual, asserted rather than described."""

    def test_half_the_panel_genes_disappear(
        self, vcf_path: Path, index: ResistanceIndex, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setitem(SYSTEMATIC_ALIASES, SPECIES.lower(), {})
        variants, _ = read_vcf(vcf_path)
        calls, _ = annotate(variants, index)
        assert len(calls) == 3
        assert {c.call.gene for c in calls} == {"MRR1", "ERG11", "TAC1"}

    def test_the_echinocandin_target_is_among_the_losses(
        self, vcf_path: Path, index: ResistanceIndex, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setitem(SYSTEMATIC_ALIASES, SPECIES.lower(), {})
        variants, _ = read_vcf(vcf_path)
        calls, _ = annotate(variants, index)
        assert not any(c.canonical_gene == "FKS1" for c in calls)

    def test_and_it_is_silent(
        self, vcf_path: Path, index: ResistanceIndex, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """No refusal, no caveat: the count simply comes out lower.

        This is the property that made 15b0879 survive review, and it is why
        the map is tested by its effect rather than by its contents alone.
        """
        monkeypatch.setitem(SYSTEMATIC_ALIASES, SPECIES.lower(), {})
        variants, _ = read_vcf(vcf_path)
        _, report = annotate(variants, index)
        assert report.variants_in == 6
        assert report.calls_out == 3
        assert report.gene_not_in_database == 3
