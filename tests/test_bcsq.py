"""Tests for the bcftools csq (BCSQ) consequence format.

Worth supporting for a reason specific to this package: bcftools csq is
haplotype-aware, so in a diploid it reports what the two haplotypes actually
encode rather than treating each variant independently.
"""

import pytest

from mycoamr.model import Substitution
from mycoamr.variants import parse_bcsq, parse_bcsq_amino_acid, read_vcf
from mycoamr.variants.consequence import BCSQ_FIELDS, BCSQ_TO_SO


class TestAminoAcidChange:
    """bcftools writes 132Y>132F, not p.Tyr132Phe."""

    @pytest.mark.parametrize(
        "text,expected",
        [
            ("132Y>132F", Substitution("Y", 132, "F")),
            ("98L>98H", Substitution("L", 98, "H")),
            ("121Y>121F", Substitution("Y", 121, "F")),
            ("45Q>45*", Substitution("Q", 45, "*")),
            ("1M>1T", Substitution("M", 1, "T")),
        ],
    )
    def test_single_residue(self, text, expected):
        assert parse_bcsq_amino_acid(text) == expected

    def test_lowercase_is_normalised(self):
        assert parse_bcsq_amino_acid("132y>132f") == Substitution("Y", 132, "F")

    @pytest.mark.parametrize(
        "text", ["132YF>132Y", "132Y>132YF", "", None, "garbage", "132>133"]
    )
    def test_not_a_single_substitution(self, text):
        """Returns None rather than inventing a substitution."""
        assert parse_bcsq_amino_acid(text) is None

    def test_position_comes_from_the_left_side(self):
        sub = parse_bcsq_amino_acid("132Y>132F")
        assert sub.position == 132


class TestParseBcsq:
    def test_a_missense_record(self):
        (c,) = parse_bcsq(
            "missense|ERG11|CAALFM_C504490CA|protein_coding|+|132Y>132F|714384A>T"
        )
        assert c.gene == "ERG11"
        assert c.annotation == "missense_variant"
        assert c.substitution == Substitution("Y", 132, "F")
        assert c.transcript == "CAALFM_C504490CA"
        assert c.is_protein_altering

    def test_pointer_records_are_skipped(self):
        """An @ record points elsewhere; it carries no annotation."""
        assert parse_bcsq("@714384") == ()

    def test_pointer_mixed_with_real_records(self):
        out = parse_bcsq(
            "@714384,missense|ERG11|t|protein_coding|+|132Y>132F|714384A>T"
        )
        assert len(out) == 1
        assert out[0].gene == "ERG11"

    def test_compound_marker_is_kept_but_stripped_for_matching(self):
        """A leading * means another variant in the same codon matters."""
        (c,) = parse_bcsq(
            "*missense|GSC1|t|protein_coding|+|645F>645S|507901T>C"
        )
        assert c.impact == "COMPOUND"
        assert c.annotation == "missense_variant"
        assert c.is_protein_altering

    def test_non_compound_has_no_impact_marker(self):
        (c,) = parse_bcsq("missense|ERG11|t|protein_coding|+|132Y>132F|x")
        assert c.impact is None

    def test_synonymous_is_kept_but_not_protein_altering(self):
        (c,) = parse_bcsq("synonymous|ERG3|t|protein_coding|-|89G>89G|x")
        assert c.annotation == "synonymous_variant"
        assert not c.is_protein_altering
        assert c.substitution == Substitution("G", 89, "G")

    def test_frameshift_has_no_substitution(self):
        (c,) = parse_bcsq("frameshift|FUR1|t|protein_coding|+||x")
        assert c.annotation == "frameshift_variant"
        assert c.substitution is None

    def test_several_consequences(self):
        out = parse_bcsq(
            "missense|ERG11|t1|protein_coding|+|132Y>132F|x,"
            "synonymous|ERG11|t2|protein_coding|+|132Y>132Y|x"
        )
        assert len(out) == 2

    def test_empty_value(self):
        assert parse_bcsq("") == ()

    def test_short_record_does_not_crash(self):
        out = parse_bcsq("intron|ERG11")
        assert out[0].gene == "ERG11"
        assert out[0].substitution is None


class TestVocabularyNormalisation:
    """One vocabulary downstream, so PROTEIN_ALTERING needs one spelling."""

    @pytest.mark.parametrize(
        "bcftools_term,so_term",
        [
            ("missense", "missense_variant"),
            ("synonymous", "synonymous_variant"),
            ("frameshift", "frameshift_variant"),
            ("stop_gained", "stop_gained"),
            ("inframe_deletion", "inframe_deletion"),
        ],
    )
    def test_mapped_to_sequence_ontology(self, bcftools_term, so_term):
        (c,) = parse_bcsq(f"{bcftools_term}|G|t|protein_coding|+||x")
        assert c.annotation == so_term

    def test_unknown_term_passes_through(self):
        """Better an unmapped term than a dropped annotation."""
        (c,) = parse_bcsq("some_new_term|G|t|protein_coding|+||x")
        assert c.annotation == "some_new_term"

    def test_field_order_is_fixed(self):
        """Unlike VEP's, which must be read from the header."""
        assert BCSQ_FIELDS[0] == "consequence"
        assert BCSQ_FIELDS[1] == "gene"
        assert BCSQ_FIELDS[5] == "amino_acid_change"

    def test_every_mapped_term_is_lowercase_bcftools_style(self):
        for term in BCSQ_TO_SO:
            assert term == term.lower()


class TestReaderIntegration:
    def _vcf(self, tmp_path, info):
        p = tmp_path / "t.vcf"
        p.write_text(
            "##fileformat=VCFv4.2\n"
            '##INFO=<ID=BCSQ,Number=.,Type=String,Description="csq">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            f"chr1\t100\t.\tA\tT\t900\tPASS\t{info}\tGT:AD\t0/1:50,50\n"
        )
        return p

    def test_bcsq_is_read_from_a_vcf(self, tmp_path):
        p = self._vcf(
            tmp_path,
            "BCSQ=missense|ERG11|t|protein_coding|+|132Y>132F|100A>T",
        )
        variants, report = read_vcf(str(p))
        assert len(variants) == 1
        assert variants[0].consequences[0].gene == "ERG11"
        assert variants[0].consequences[0].substitution == Substitution(
            "Y", 132, "F"
        )

    def test_ann_still_wins_when_both_present(self, tmp_path):
        """ANN is checked first; adding BCSQ must not change existing files."""
        p = self._vcf(
            tmp_path,
            "ANN=T|missense_variant|MODERATE|ERG11|g|transcript|t|"
            "protein_coding|1/1|c.395A>T|p.Tyr132Phe|395|395|132||;"
            "BCSQ=missense|WRONG|t|protein_coding|+|999A>999C|x",
        )
        variants, _ = read_vcf(str(p))
        assert variants[0].consequences[0].gene == "ERG11"
