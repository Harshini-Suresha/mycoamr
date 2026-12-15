"""Core integration of the Bayesian zygosity/LOH posteriors.

``examples/bayes_zyg_loh.py`` computes ``ZYG_PROB``/``LOH_PROB`` INFO
fields with a standalone VCF rewriter. These tests pin the same
quantities living in the core library instead: ``Variant`` retains
the AD counts, ``annotate`` attaches ``zygosity_posterior`` /
``loh_posterior`` to ``Call``, the report JSON/TSV/text carry them
with their parameters in provenance, and the CLI exposes flags.
"""

import json
from pathlib import Path

import pytest

from mycoamr.annotate import ResistanceIndex, annotate
from mycoamr.cli import main
from mycoamr.model import (
    Confidence,
    MutationType,
    ResistanceRecord,
    Substitution,
)
from mycoamr.report import ReportContext, to_dict, to_text, to_tsv
from mycoamr.variants import AFSource, Variant
from mycoamr.variants.consequence import Consequence
from mycoamr.zygosity import posterior_from_counts, scan_hmm

SPECIES = "Candida albicans"
PARITY = (
    Path(__file__).resolve().parent.parent
    / "r" / "mycoamr" / "inst" / "extdata" / "parity"
)


def record():
    return ResistanceRecord(
        species=SPECIES,
        gene="Erg11",
        drug="Fluconazole",
        mutation=Substitution("Y", 132, "F"),
        mutation_type=MutationType.SNP,
        confidence=Confidence(1),
        source_db="test",
    )


def erg_variant(pos=100, sub=None, ref_depth=95, alt_depth=105, gt="0/1"):
    sub = sub or Substitution("Y", 132, "F")
    total = ref_depth + alt_depth
    return Variant(
        chrom="chr1",
        pos=pos,
        ref="A",
        alt="T",
        genotype=gt,
        allele_fraction=(alt_depth / total if total else None),
        af_source=AFSource.FORMAT_AD,
        depth=total,
        filter_="PASS",
        ref_depth=ref_depth,
        alt_depth=alt_depth,
        counts_source=AFSource.FORMAT_AD,
        consequences=(
            Consequence(
                gene="ERG11",
                annotation="missense_variant",
                hgvs_p=f"p.{sub}",
                substitution=sub,
            ),
        ),
    )


def background_variant(chrom, pos, af):
    return Variant(
        chrom=chrom,
        pos=pos,
        ref="A",
        alt="T",
        genotype="0/1" if af == 0.5 else "1/1",
        allele_fraction=af,
        af_source=AFSource.FORMAT_AD,
        filter_="PASS",
    )


class TestAnnotatePosteriors:
    def test_zygosity_posterior_attached_from_counts(self):
        index = ResistanceIndex([record()], SPECIES)
        (call,), report = annotate(
            [erg_variant()], index, zygosity_posterior=True
        )
        expected = posterior_from_counts(95, 105).as_tuple()
        assert call.call.zygosity_posterior == pytest.approx(expected)
        assert call.zygosity_posterior == pytest.approx(expected)
        assert call.call.loh_posterior is None
        assert report.zygosity_posterior_assessed == 1
        assert "zygosity posterior" in call.explain()

    def test_posterior_not_computed_by_default(self):
        index = ResistanceIndex([record()], SPECIES)
        (call,), report = annotate([erg_variant()], index)
        assert call.call.zygosity_posterior is None
        assert call.call.loh_posterior is None
        assert report.zygosity_posterior_assessed == 0
        assert report.loh_posterior_assessed == 0

    def test_no_counts_means_no_posterior_not_a_prior(self):
        variant = erg_variant(ref_depth=0, alt_depth=0)
        # allele_fraction is None at zero depth; counts are (0, 0).
        index = ResistanceIndex([record()], SPECIES)
        (call,), report = annotate([variant], index, zygosity_posterior=True)
        assert call.call.zygosity_posterior is None
        assert report.zygosity_posterior_assessed == 0

    def test_invalid_posterior_parameters_refused_up_front(self):
        index = ResistanceIndex([record()], SPECIES)
        with pytest.raises(ValueError, match="error_rate"):
            annotate(
                [erg_variant()], index,
                zygosity_posterior=True, posterior_error_rate=0.0,
            )

    def test_loh_posterior_from_hmm_report(self):
        # 200 kb contig in 1 kb windows; 50-80 kb holds no hets.
        variants = []
        for start in range(0, 200_000, 1000):
            if 50_000 <= start < 80_000:
                variants.append(background_variant("chr1", start + 100, 1.0))
            else:
                for i in range(6):
                    variants.append(
                        background_variant("chr1", start + i * 150 + 1, 0.5)
                    )
        inside = erg_variant(
            pos=60_100, ref_depth=0, alt_depth=50, gt="1/1"
        )
        outside = erg_variant(
            pos=199_001,
            sub=Substitution("K", 142, "R"),
            ref_depth=25,
            alt_depth=25,
        )
        variants += [inside, outside]
        hmm = scan_hmm(
            variants,
            SPECIES,
            {"chr1": 200_000},
            window_size=1000,
            covered_regions={"chr1": [(0, 200_000)]},
        )
        assert hmm.usable

        index = ResistanceIndex([record()], SPECIES)
        calls, report = annotate(
            variants,
            index,
            zygosity_posterior=True,
            loh_posterior=True,
            loh_hmm_report=hmm,
        )
        by_pos = {c.variant.pos: c for c in calls}
        assert by_pos[60_100].call.loh_posterior > 0.8
        assert by_pos[60_100].call.zygosity_posterior[2] > 0.99
        assert by_pos[199_001].call.loh_posterior < 0.2
        assert by_pos[199_001].call.zygosity_posterior[1] > 0.9
        assert report.loh_posterior_assessed == 2
        assert report.zygosity_posterior_assessed == 2

    def test_loh_posterior_unassessed_without_report(self):
        index = ResistanceIndex([record()], SPECIES)
        (call,), _ = annotate(
            [erg_variant()], index, loh_posterior=True, loh_hmm_report=None
        )
        assert call.call.loh_posterior is None


class TestReportPosteriors:
    def _calls(self):
        index = ResistanceIndex([record()], SPECIES)
        calls, annotation_report = annotate(
            [erg_variant()],
            index,
            zygosity_posterior=True,
            posterior_priors=(0.5, 0.4, 0.1),
        )
        return calls, annotation_report

    def test_json_carries_structured_posterior_and_provenance(self):
        calls, annotation_report = self._calls()
        context = ReportContext(
            isolate_id="ISO",
            species=SPECIES,
            vcf_path="iso.vcf",
            zygosity_posterior=True,
            posterior_priors=(0.5, 0.4, 0.1),
        )
        data = to_dict(calls, context, annotation_report=annotation_report)
        (row,) = data["calls"]
        assert row["ref_depth"] == 95
        assert row["alt_depth"] == 105
        assert row["counts_source"] == "FORMAT/AD"
        posterior = row["zygosity_posterior"]
        assert posterior["Aa"] > 0.9
        assert sum(posterior.values()) == pytest.approx(1.0, abs=1e-5)
        assert row["loh_posterior"] is None

        block = data["provenance"]["zygosity_posterior"]
        assert block["priors"] == {"AA": 0.5, "Aa": 0.4, "aa": 0.1}
        assert block["error_rate"] == pytest.approx(0.01)
        assert block["concentration"] == pytest.approx(20.0)
        assert "FORMAT/AD" in block["counts_preference"]
        assert data["annotation_summary"]["zygosity_posterior_assessed"] == 1

    def test_json_posterior_keys_present_but_null_when_not_requested(self):
        index = ResistanceIndex([record()], SPECIES)
        calls, _ = annotate([erg_variant()], index)
        context = ReportContext(
            isolate_id="ISO", species=SPECIES, vcf_path="iso.vcf"
        )
        (row,) = to_dict(calls, context)["calls"]
        assert row["zygosity_posterior"] is None
        assert row["loh_posterior"] is None
        assert row["ref_depth"] == 95  # counts retained regardless

    def test_tsv_columns_carry_posterior(self):
        calls, _ = self._calls()
        lines = to_tsv(calls).strip().split("\n")
        header = lines[0].split("\t")
        values = dict(zip(header, lines[1].split("\t"), strict=True))
        for column in (
            "ref_depth", "alt_depth", "counts_source",
            "zygosity_posterior", "loh_posterior",
        ):
            assert column in header
        assert values["ref_depth"] == "95"
        assert values["alt_depth"] == "105"
        triple = [float(v) for v in values["zygosity_posterior"].split(",")]
        assert triple[1] > 0.9
        assert sum(triple) == pytest.approx(1.0, abs=1e-5)

    def test_text_shows_posterior_and_parameters(self):
        calls, annotation_report = self._calls()
        context = ReportContext(
            isolate_id="ISO",
            species=SPECIES,
            vcf_path="iso.vcf",
            zygosity_posterior=True,
            posterior_priors=(0.5, 0.4, 0.1),
        )
        text = to_text(calls, context, annotation_report=annotation_report)
        assert "zygosity posterior" in text
        assert "priors AA/Aa/aa 0.5/0.4/0.1" in text
        assert "counts 95 ref + 105 alt (FORMAT/AD)" in text


class TestCliPosteriors:
    def test_bayes_flag_json(self, capsys):
        code = main(
            [
                "annotate", str(PARITY / "parity.vcf"),
                "--species", SPECIES,
                "--database", str(PARITY / "parity.tsv"),
                "--format", "json", "--quiet", "--bayes-zyg-loh",
            ]
        )
        assert code == 0
        data = json.loads(capsys.readouterr().out)
        (row,) = data["calls"]
        assert row["zygosity_posterior"]["Aa"] > 0.99
        assert row["ref_depth"] == 10
        assert row["alt_depth"] == 10
        assert data["provenance"]["zygosity_posterior"]["enabled"] is True
        assert data["provenance"]["loh_posterior"]["enabled"] is True
        # No contig lengths in this VCF: HMM refuses, posterior missing.
        assert data["provenance"]["loh_posterior"]["usable"] is False
        assert row["loh_posterior"] is None

    def test_zygosity_posterior_flag_alone_does_not_run_hmm(self, capsys):
        code = main(
            [
                "annotate", str(PARITY / "parity.vcf"),
                "--species", SPECIES,
                "--database", str(PARITY / "parity.tsv"),
                "--format", "json", "--quiet", "--zygosity-posterior",
                "--posterior-priors", "0.5", "0.4", "0.1",
            ]
        )
        assert code == 0
        data = json.loads(capsys.readouterr().out)
        assert data["provenance"]["zygosity_posterior"]["priors"] == {
            "AA": 0.5, "Aa": 0.4, "aa": 0.1,
        }
        assert "loh_posterior" not in data["provenance"]
