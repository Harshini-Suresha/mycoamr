"""Tests for VCF reading and consequence parsing."""

from pathlib import Path

import pytest

from mycoamr.model import Substitution, Zygosity
from mycoamr.variants import (
    AFSource,
    extract_allele_fraction,
    parse_ann,
    parse_hgvs_protein,
    read_vcf,
    zygosity_from_genotype,
)

ANN_HEADER = (
    '##INFO=<ID=ANN,Number=.,Type=String,Description="Functional annotations: '
    "'Allele|Annotation|Annotation_Impact|Gene_Name|Gene_ID|Feature_Type|"
    "Feature_ID|Transcript_BioType|Rank|HGVS.c|HGVS.p|cDNA.pos|CDS.pos|"
    "AA.pos|Distance|ERRORS'\">"
)


def write_vcf(tmp_path: Path, body: str, name: str = "t.vcf") -> Path:
    header = (
        "##fileformat=VCFv4.2\n"
        + ANN_HEADER
        + "\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    )
    path = tmp_path / name
    path.write_text(header + body, encoding="utf-8")
    return path


class TestHgvsProtein:
    @pytest.mark.parametrize(
        "hgvs,expected",
        [
            ("p.Tyr132Phe", Substitution("Y", 132, "F")),
            ("p.Trp145Ter", Substitution("W", 145, "*")),
            ("p.Y132F", Substitution("Y", 132, "F")),
            ("p.(Tyr132Phe)", Substitution("Y", 132, "F")),
            ("p.Gly89=", Substitution("G", 89, "G")),
        ],
    )
    def test_converts_notations(self, hgvs, expected):
        assert parse_hgvs_protein(hgvs) == expected

    def test_three_letter_stop_becomes_fungamr_notation(self):
        """SnpEff writes p.Trp145Ter; FungAMR writes W145*."""
        assert str(parse_hgvs_protein("p.Trp145Ter")) == "W145*"

    @pytest.mark.parametrize(
        "hgvs", ["p.Glu86fs", "p.Met1_Lys33del", None, "", "garbage"]
    )
    def test_refuses_to_invent_a_substitution(self, hgvs):
        """A frameshift is not a substitution; returning one would be a lie."""
        assert parse_hgvs_protein(hgvs) is None


class TestAnnParsing:
    def test_parses_snpeff_ann(self):
        value = (
            "T|missense_variant|MODERATE|ERG11|g1|transcript|t1|protein_coding"
            "|1/1|c.395A>T|p.Tyr132Phe|395|395|132||"
        )
        (cons,) = parse_ann(value)
        assert cons.gene == "ERG11"
        assert cons.annotation == "missense_variant"
        assert cons.substitution == Substitution("Y", 132, "F")
        assert cons.is_protein_altering

    def test_keeps_every_transcript(self):
        """Choosing a canonical transcript is the caller's decision."""
        one = (
            "T|missense_variant|MODERATE|ERG11|g1|transcript|t1|protein_coding"
            "|1/1|c.395A>T|p.Tyr132Phe|395|395|132||"
        )
        two = one.replace("t1", "t2")
        assert len(parse_ann(f"{one},{two}")) == 2


class TestGenotypeZygosity:
    @pytest.mark.parametrize("gt", ["0/1", "1/0", "0|1", "1/2"])
    def test_heterozygous(self, gt):
        assert zygosity_from_genotype(gt) is Zygosity.HETEROZYGOUS

    @pytest.mark.parametrize("gt", ["1/1", "1|1"])
    def test_homozygous_alt(self, gt):
        assert zygosity_from_genotype(gt) is Zygosity.HOMOZYGOUS_ALT

    def test_homozygous_ref(self):
        assert zygosity_from_genotype("0/0") is Zygosity.HOMOZYGOUS_REF

    @pytest.mark.parametrize("gt", ["1", "0", None, ".", "./.", "./1"])
    def test_haploid_and_missing_are_unknown(self, gt):
        """A single allele for a diploid means the caller collapsed it.

        Calling that HOMOZYGOUS_ALT would manufacture certainty the data does
        not contain — the failure this package exists to prevent.
        """
        assert zygosity_from_genotype(gt) is Zygosity.UNKNOWN


class TestAlleleFractionExtraction:
    def test_from_gatk_allelic_depths(self):
        af, src = extract_allele_fraction({"AD": "95,105"}, {}, 0)
        assert af == pytest.approx(0.525)
        assert src is AFSource.FORMAT_AD

    def test_from_freebayes_observation_counts(self):
        af, src = extract_allele_fraction({"AO": "30", "RO": "70"}, {}, 0)
        assert af == pytest.approx(0.30)
        assert src is AFSource.FORMAT_AO_RO

    def test_from_explicit_format_af(self):
        af, src = extract_allele_fraction({"AF": "0.42"}, {}, 0)
        assert af == pytest.approx(0.42)
        assert src is AFSource.FORMAT_AF

    def test_from_dp4(self):
        af, src = extract_allele_fraction({}, {"DP4": "10,10,30,30"}, 0)
        assert af == pytest.approx(0.75)
        assert src is AFSource.INFO_DP4

    def test_multiallelic_picks_the_right_alt(self):
        af, _ = extract_allele_fraction({"AD": "50,30,20"}, {}, 1)
        assert af == pytest.approx(0.20)

    def test_info_af_is_refused_by_default(self):
        """INFO/AF is usually a population frequency, not a sample fraction."""
        af, src = extract_allele_fraction({}, {"AF": "0.03"}, 0)
        assert af is None
        assert src is AFSource.UNAVAILABLE

    def test_info_af_only_when_explicitly_allowed(self):
        af, src = extract_allele_fraction({}, {"AF": "0.03"}, 0, allow_info_af=True)
        assert af == pytest.approx(0.03)
        assert src is AFSource.INFO_AF
        assert not src.is_measured, "INFO/AF must not count as a measurement"

    def test_nothing_usable_returns_none_not_a_guess(self):
        af, src = extract_allele_fraction({"GT": "0/1"}, {}, 0)
        assert af is None
        assert src is AFSource.UNAVAILABLE

    def test_zero_depth_does_not_divide_by_zero(self):
        af, src = extract_allele_fraction({"AD": "0,0"}, {}, 0)
        assert af is None


class TestReadVcf:
    def test_reads_and_classifies(self, tmp_path):
        body = (
            "chr1\t100\t.\tA\tT\t900\tPASS\t"
            "ANN=T|missense_variant|MODERATE|ERG11|g|transcript|t|protein_coding"
            "|1/1|c.395A>T|p.Tyr132Phe|395|395|132||\tGT:AD\t0/1:95,105\n"
        )
        variants, report = read_vcf(write_vcf(tmp_path, body))
        assert report.variants == 1
        assert report.sample == "S1"
        (v,) = variants
        assert v.zygosity is Zygosity.HETEROZYGOUS
        assert v.af_source is AFSource.FORMAT_AD
        assert v.substitutions()[0].substitution == Substitution("Y", 132, "F")

    def test_allele_fraction_overrides_a_haploid_genotype(self, tmp_path):
        """Depths are a measurement; GT is the caller's conclusion."""
        body = "chr1\t100\t.\tA\tT\t900\tPASS\t.\tGT:AD\t1:0,200\n"
        (v,), _ = read_vcf(write_vcf(tmp_path, body))
        assert v.genotype == "1"
        assert zygosity_from_genotype("1") is Zygosity.UNKNOWN
        assert v.allele_fraction == pytest.approx(1.0)
        assert v.zygosity is Zygosity.HOMOZYGOUS_ALT

    def test_no_depths_falls_back_to_genotype(self, tmp_path):
        body = "chr1\t100\t.\tA\tT\t900\tPASS\t.\tGT\t0/1\n"
        (v,), report = read_vcf(write_vcf(tmp_path, body))
        assert v.af_source is AFSource.GENOTYPE_ONLY
        assert v.zygosity is Zygosity.HETEROZYGOUS
        assert report.no_af == 1
        assert report.af_coverage == 0.0

    def test_minor_population_is_flagged(self, tmp_path):
        """8% alt reads: too low for a het call, too high to dismiss."""
        body = "chr1\t100\t.\tA\tT\t900\tPASS\t.\tGT:AD\t0/1:184,16\n"
        (v,), _ = read_vcf(write_vcf(tmp_path, body))
        assert v.allele_fraction == pytest.approx(0.08)
        assert v.zygosity is Zygosity.UNKNOWN
        assert v.is_possible_minor_population

    def test_multiallelic_site_yields_one_variant_per_alt(self, tmp_path):
        body = "chr1\t100\t.\tA\tT,C\t900\tPASS\t.\tGT:AD\t1/2:10,60,30\n"
        variants, report = read_vcf(write_vcf(tmp_path, body))
        assert len(variants) == 2
        assert report.multiallelic_sites == 1
        assert variants[0].allele_fraction == pytest.approx(0.60)
        assert variants[1].allele_fraction == pytest.approx(0.30)

    def test_pass_only_counts_what_it_drops(self, tmp_path):
        body = (
            "chr1\t100\t.\tA\tT\t900\tPASS\t.\tGT:AD\t0/1:50,50\n"
            "chr1\t200\t.\tG\tC\t20\tLowQual\t.\tGT:AD\t0/1:50,50\n"
        )
        variants, report = read_vcf(write_vcf(tmp_path, body), pass_only=True)
        assert len(variants) == 1
        assert report.filtered_out == 1

    def test_unknown_sample_name_raises(self, tmp_path):
        body = "chr1\t100\t.\tA\tT\t900\tPASS\t.\tGT\t0/1\n"
        with pytest.raises(KeyError, match="not in"):
            read_vcf(write_vcf(tmp_path, body), sample="NOPE")

    def test_gzipped_input(self, tmp_path):
        import gzip

        plain = write_vcf(tmp_path, "chr1\t100\t.\tA\tT\t900\tPASS\t.\tGT\t0/1\n")
        gz = tmp_path / "t.vcf.gz"
        gz.write_bytes(gzip.compress(plain.read_bytes()))
        variants, _ = read_vcf(gz)
        assert len(variants) == 1
