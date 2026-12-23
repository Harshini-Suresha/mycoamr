"""Tests for the joint P(no wild-type copy) — ``mycoamr.zygosity.buffering``.

The canonical cases are each ingredient at its extreme. The load-bearing
tests are the anti-product ones: a confident hom-alt call is unbuffered at
``P(LOH) = 0`` (LOH is a mechanism, not a requirement), and a confident
heterozygous call inside a certain tract stays buffered (counts are
evidence, a tract prior is a prior). A naive
``P(aa) * P(LOH) * P(trans)`` fails both.
"""

import json
import random
from dataclasses import dataclass
from pathlib import Path

import pytest

from mycoamr.annotate import ResistanceIndex, annotate
from mycoamr.cli import main as cli_main
from mycoamr.model import (
    Call,
    Confidence,
    MutationType,
    ResistanceRecord,
    Substitution,
    Zygosity,
)
from mycoamr.report.render import ReportContext, to_dict, to_text, to_tsv
from mycoamr.variants import AFSource, Variant
from mycoamr.variants.consequence import Consequence
from mycoamr.zygosity import (
    BufferingPartner,
    buffering_estimates,
    estimate_for_variant,
    joint_genotype_posterior,
    p_no_wild_type_copy,
    partner_from_phase,
    posterior_from_counts,
    summarise_buffering,
)
from mycoamr.zygosity.phase import Phase

SPECIES = "Candida albicans"


def post(ref, alt):
    return posterior_from_counts(ref, alt)


class TestCanonicalSingleVariant:
    def test_deep_hom_alt_is_unbuffered(self):
        e = p_no_wild_type_copy(post(0, 100))
        assert e.probability == pytest.approx(1.0, abs=1e-3)

    def test_deep_het_is_buffered(self):
        e = p_no_wild_type_copy(post(50, 50))
        assert e.probability == pytest.approx(0.0, abs=1e-3)
        assert e.buffered_probability == pytest.approx(1.0, abs=1e-3)

    def test_deep_hom_ref_is_not_unbuffered(self):
        e = p_no_wild_type_copy(post(100, 0), p_loh=1.0)
        assert e.probability == pytest.approx(0.0, abs=1e-3)


class TestNotAProduct:
    def test_hom_alt_needs_no_loh(self):
        """P(LOH)=0 must not zero a homozygous call: mechanism != requirement."""
        e = p_no_wild_type_copy(post(0, 100), p_loh=0.0)
        assert e.probability == pytest.approx(1.0, abs=1e-3)

    def test_confident_het_survives_a_certain_tract(self):
        """Deep balanced counts are evidence; the tract is only a prior."""
        e = p_no_wild_type_copy(post(50, 50), p_loh=1.0)
        assert e.probability < 0.01
        assert e.genotype.het > 0.99

    def test_hom_ref_inside_certain_loh_is_still_absent_not_unbuffered(self):
        e = p_no_wild_type_copy(post(100, 0), p_loh=1.0)
        assert e.probability < 0.01
        assert e.genotype.hom_ref > 0.99


class TestLOHSharpensAmbiguousCounts:
    def test_monotone_in_p_loh(self):
        base = post(3, 7)  # het-leaning but nowhere near conclusive
        probs = [
            p_no_wild_type_copy(base, p).probability
            for p in (0.0, 0.1, 0.5, 0.9, 1.0)
        ]
        assert probs == sorted(probs)
        assert probs[-1] > 2 * probs[0]

    def test_no_loh_returns_posterior_unchanged(self):
        base = post(30, 70)
        assert joint_genotype_posterior(base, 0.0).as_tuple() == pytest.approx(
            base.as_tuple()
        )
        assert joint_genotype_posterior(base, None) is base

    def test_joint_still_sums_to_one(self):
        joint = joint_genotype_posterior(post(8, 2), 0.7)
        assert sum(joint.as_tuple()) == pytest.approx(1.0)

    def test_residual_het_bounds_the_update(self):
        # With residual het 1.0 the LOH prior is itself flat-het and the
        # posterior barely moves; with 0.0 it moves most. Both are stated
        # assumptions, so the lever must exist and work in that direction.
        base = post(3, 7)
        flat = joint_genotype_posterior(base, 1.0, loh_residual_het=1.0 - 1e-9)
        sharp = joint_genotype_posterior(base, 1.0, loh_residual_het=0.0)
        assert sharp.hom_alt > flat.hom_alt

    def test_bad_inputs_refused(self):
        with pytest.raises(ValueError, match="p_loh"):
            joint_genotype_posterior(post(1, 1), 1.5)
        with pytest.raises(ValueError, match="loh_residual_het"):
            joint_genotype_posterior(post(1, 1), 0.5, loh_residual_het=1.0)
        with pytest.raises(ValueError, match="priors"):
            joint_genotype_posterior(
                post(1, 1), 0.5, priors=(0.0, 1.0, 0.0)
            )


class TestPhaseComponent:
    def focal(self, partners):
        return p_no_wild_type_copy(post(50, 50), 0.0, partners=partners)

    def test_cis_partner_leaves_the_copy(self):
        e = self.focal((partner_from_phase(1.0, Phase.CIS),))
        assert e.probability == pytest.approx(0.0, abs=1e-3)

    def test_trans_partner_removes_it(self):
        e = self.focal((partner_from_phase(1.0, Phase.TRANS),))
        assert e.probability == pytest.approx(1.0, abs=1e-3)
        assert e.trans_component == pytest.approx(1.0, abs=1e-3)
        assert e.hom_alt_component == pytest.approx(0.0, abs=1e-3)

    def test_unresolved_partner_is_half(self):
        e = self.focal((partner_from_phase(1.0, Phase.UNRESOLVED),))
        assert e.probability == pytest.approx(0.5, abs=1e-3)
        assert any("unresolved" in c for c in e.caveats)

    def test_unresolved_prior_is_a_parameter(self):
        partner = partner_from_phase(1.0, Phase.UNRESOLVED)
        assert partner.p_trans_given_het == pytest.approx(0.5)
        assert self.focal((partner,)).probability == pytest.approx(0.5, abs=1e-3)

    def test_partner_het_probability_scales_the_term(self):
        # A partner that is probably homozygous-alt is probably not
        # heterozygous, so it cannot unbuffer this variant through phase.
        e = self.focal((partner_from_phase(0.02, Phase.TRANS),))
        assert e.probability == pytest.approx(0.02, abs=1e-3)

    def test_two_unresolved_partners_compound(self):
        partners = tuple(
            partner_from_phase(1.0, Phase.UNRESOLVED) for _ in range(2)
        )
        # 1 - (1 - 0.5)^2 = 0.75: either partner in trans removes the copy.
        assert self.focal(partners).probability == pytest.approx(0.75, abs=1e-3)

    def test_components_sum_to_the_probability(self):
        partners = (partner_from_phase(0.8, Phase.UNRESOLVED),)
        e = p_no_wild_type_copy(post(20, 30), 0.4, partners=partners)
        assert e.probability == pytest.approx(
            e.hom_alt_component + e.trans_component
        )
        assert 0.0 <= e.probability <= 1.0

    def test_partner_validation(self):
        with pytest.raises(ValueError, match="het_probability"):
            BufferingPartner(het_probability=1.5, p_trans_given_het=0.5)


class TestMissingIngredients:
    def test_no_posterior_is_missing_not_a_prior(self):
        e = p_no_wild_type_copy(None)
        assert e.probability is None
        assert any("no measured" in c for c in e.caveats)

    def test_no_loh_is_flagged_genotype_only(self):
        e = p_no_wild_type_copy(post(0, 100), None)
        assert not e.loh_assessed
        assert e.probability == pytest.approx(1.0, abs=1e-3)
        assert any("LOH not assessed" in c for c in e.caveats)

    def test_haploid_is_undefined(self):
        e = p_no_wild_type_copy(post(0, 100), ploidy=1)
        assert e.probability is None
        assert any("haploid" in c for c in e.caveats)
        assert joint_genotype_posterior(post(0, 100), 0.5, ploidy=1) is None


def measured_variant(gt="0/1", ref_depth=50, alt_depth=50, gene="ERG11", pos=100):
    total = ref_depth + alt_depth
    return Variant(
        chrom="chr1",
        pos=pos,
        ref="A",
        alt="T",
        genotype=gt,
        allele_fraction=alt_depth / total if total else None,
        af_source=AFSource.FORMAT_AD,
        depth=total,
        filter_="PASS",
        ref_depth=ref_depth,
        alt_depth=alt_depth,
        counts_source=AFSource.FORMAT_AD,
        consequences=(
            Consequence(
                gene=gene,
                annotation="missense_variant",
                substitution=Substitution("Y", 132, "F"),
            ),
        ),
    )


class TestEstimateForVariant:
    def test_constant_loh_probability(self):
        e = estimate_for_variant(measured_variant(), loh=1.0)
        assert e.loh_assessed
        assert e.probability < 0.01  # deep het counts still win

    def test_callable_and_report_like_loh(self):
        class FakeHMM:
            def loh_probability(self, chrom, pos):
                return 0.9

        by_callable = estimate_for_variant(
            measured_variant(ref_depth=3, alt_depth=7), loh=lambda c, p: 0.9
        )
        by_report = estimate_for_variant(
            measured_variant(ref_depth=3, alt_depth=7), loh=FakeHMM()
        )
        assert by_callable.probability == pytest.approx(
            by_report.probability
        )
        unassessed = estimate_for_variant(
            measured_variant(), loh=lambda c, p: None
        )
        assert not unassessed.loh_assessed

    def test_genotype_only_variant_gets_no_estimate(self):
        variant = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=None, af_source=AFSource.GENOTYPE_ONLY, depth=100,
        )
        assert estimate_for_variant(variant, loh=0.9).probability is None


@dataclass
class FakeInner:
    gene: str
    mutation: str


@dataclass
class FakeAnnotated:
    variant: object
    gene: str
    mutation: str
    canonical_gene: str = ""

    @property
    def call(self):
        return FakeInner(self.gene, self.mutation)


def fake_call(pos, gt, gene="ERG11", mutation="Y132F"):
    return FakeAnnotated(
        variant=measured_variant(gt=gt, pos=pos, gene=gene),
        gene=gene,
        mutation=mutation,
        canonical_gene=gene,
    )


class TestBufferingEstimatesForCalls:
    def test_trans_pair_both_unbuffered(self):
        calls = [
            fake_call(100, "1|0"),
            fake_call(200, "0|1", mutation="K143R"),
        ]
        estimates = buffering_estimates(calls, loh=0.0)
        assert all(e.probability > 0.99 for e in estimates)

    def test_cis_pair_both_buffered(self):
        calls = [
            fake_call(100, "0|1"),
            fake_call(200, "0|1", mutation="K143R"),
        ]
        estimates = buffering_estimates(calls, loh=0.0)
        assert all(e.probability < 0.01 for e in estimates)

    def test_unphased_pair_is_half(self):
        calls = [
            fake_call(100, "0/1"),
            fake_call(200, "0/1", mutation="K143R"),
        ]
        estimates = buffering_estimates(calls, loh=0.0)
        assert all(e.probability == pytest.approx(0.5, abs=1e-2) for e in estimates)

    def test_different_genes_do_not_interact(self):
        calls = [
            fake_call(100, "1|0"),
            fake_call(200, "0|1", gene="TAC1", mutation="A736V"),
        ]
        estimates = buffering_estimates(calls, loh=0.0)
        assert all(e.probability < 0.01 for e in estimates)

    def test_partner_without_posterior_is_named(self):
        missing = FakeAnnotated(
            variant=Variant(
                chrom="chr1", pos=200, ref="A", alt="T", genotype="0/1",
                allele_fraction=None, af_source=AFSource.GENOTYPE_ONLY,
                depth=100,
            ),
            gene="ERG11", mutation="K143R", canonical_gene="ERG11",
        )
        estimates = buffering_estimates(
            [fake_call(100, "0/1"), missing], loh=0.0
        )
        assert any("partner variant(s) had no" in c for c in estimates[0].caveats)
        assert estimates[1].probability is None


class TestMeasuredTransModel:
    """Distance/step-aware unresolved-trans prior (v1.3 measured model)."""

    def test_p_trans_unresolved_at_limits(self):
        from mycoamr.zygosity.buffering import (
            DEFAULT_TRANS_SWITCH_Q,
            p_trans_unresolved_at,
        )

        # No separation information: the flat asymptote, as before.
        assert p_trans_unresolved_at() == pytest.approx(0.5)
        assert p_trans_unresolved_at(35) == pytest.approx(0.5)
        # Adjacent het sites (one step): q, not 0.5.
        assert p_trans_unresolved_at(35, 1) == pytest.approx(
            DEFAULT_TRANS_SWITCH_Q, abs=1e-12
        )
        # Monotone in steps, approaching the asymptote from below.
        probs = [p_trans_unresolved_at(500, k) for k in (1, 2, 4, 8, 16, 64)]
        assert probs == sorted(probs)
        assert probs[-1] < 0.5
        assert probs[-1] > 0.45

    def test_p_trans_unresolved_at_rejects_bad_parameters(self):
        from mycoamr.zygosity.buffering import p_trans_unresolved_at

        with pytest.raises(ValueError, match="trans_q"):
            p_trans_unresolved_at(35, 1, q=0.9)
        with pytest.raises(ValueError, match="trans_block_bp"):
            p_trans_unresolved_at(35, 1, block_bp=0)
        with pytest.raises(ValueError, match="steps"):
            p_trans_unresolved_at(35, -1)
        with pytest.raises(ValueError, match="het_steps"):
            BufferingPartner(
                het_probability=1.0, p_trans_given_het=0.5, het_steps=-1
            )

    def test_adjacent_unphased_partner_is_measured_not_half(self):
        from mycoamr.zygosity.buffering import DEFAULT_TRANS_SWITCH_Q

        calls = [
            fake_call(100, "0/1"),
            fake_call(200, "0/1", mutation="K143R"),
        ]
        estimates = buffering_estimates(
            calls, loh=0.0, het_positions={"chr1": [100, 200]}
        )
        for e in estimates:
            assert e.probability == pytest.approx(
                DEFAULT_TRANS_SWITCH_Q, abs=0.01
            )
            (partner,) = e.partners
            assert partner.het_steps == 1
            assert partner.distance_bp == 100

    def test_intervening_het_sites_raise_the_trans_probability(self):
        calls = [
            fake_call(100, "0/1"),
            fake_call(200, "0/1", mutation="K143R"),
        ]
        many_between = {"chr1": list(range(100, 201, 10))}
        estimates = buffering_estimates(
            calls, loh=0.0, het_positions=many_between
        )
        assert estimates[0].partners[0].het_steps == 10
        assert 0.15 < estimates[0].probability < 0.35

    def test_flat_prior_restored_by_trans_q_none(self):
        calls = [
            fake_call(100, "0/1"),
            fake_call(200, "0/1", mutation="K143R"),
        ]
        estimates = buffering_estimates(
            calls,
            loh=0.0,
            het_positions={"chr1": [100, 200]},
            trans_q=None,
        )
        assert all(
            e.probability == pytest.approx(0.5, abs=1e-2) for e in estimates
        )

    def test_bad_model_parameters_refused_even_without_partners(self):
        with pytest.raises(ValueError, match="trans_q"):
            buffering_estimates([], trans_q=0.9)

    def test_beyond_measured_range_is_flagged_as_extrapolation(self):
        from mycoamr.zygosity.buffering import (
            DEFAULT_TRANS_MEASURED_MAX_DISTANCE_BP,
            DEFAULT_TRANS_MEASURED_MAX_STEPS,
        )

        far_pos = 100 + DEFAULT_TRANS_MEASURED_MAX_DISTANCE_BP + 5000
        calls = [
            fake_call(100, "0/1"),
            fake_call(far_pos, "0/1", mutation="K143R"),
        ]
        estimates = buffering_estimates(
            calls, loh=0.0, het_positions={"chr1": [100, far_pos]}
        )
        # The model still applies (adjacent het sites, steps=1) ...
        assert estimates[0].partners[0].het_steps == 1
        assert estimates[0].probability is not None
        # ... but the estimate says the probability extrapolates.
        assert any("extrapolat" in c for c in estimates[0].caveats)

        # Inside the measured range there is no such caveat.
        near = buffering_estimates(
            [fake_call(100, "0/1"), fake_call(200, "0/1", mutation="K143R")],
            loh=0.0,
            het_positions={"chr1": [100, 200]},
        )
        assert not any("extrapolat" in c for c in near[0].caveats)

        # Steps beyond the measured range flag the same way.
        many = {"chr1": list(range(100, 100 + 10 * (DEFAULT_TRANS_MEASURED_MAX_STEPS + 2), 10))}
        stepped = buffering_estimates(
            [fake_call(100, "0/1"), fake_call(many["chr1"][-1], "0/1", mutation="K143R")],
            loh=0.0,
            het_positions=many,
        )
        assert stepped[0].partners[0].het_steps > DEFAULT_TRANS_MEASURED_MAX_STEPS
        assert any("extrapolat" in c for c in stepped[0].caveats)

    def test_annotate_unphased_pair_uses_measured_model(self):
        index = ResistanceIndex([record()], SPECIES)
        variants = [
            measured_variant(gt="0/1", pos=100),
            measured_variant(gt="0/1", pos=200),
        ]
        variants[1] = Variant(
            chrom="chr1", pos=200, ref="A", alt="T", genotype="0/1",
            allele_fraction=0.5, af_source=AFSource.FORMAT_AD, depth=100,
            filter_="PASS", ref_depth=50, alt_depth=50,
            counts_source=AFSource.FORMAT_AD,
            consequences=(Consequence(
                gene="ERG11", annotation="missense_variant",
                substitution=Substitution("K", 143, "R")),),
        )
        calls, _ = annotate(variants, index, buffering=True)
        assert len(calls) == 2
        assert all(0.0 < c.p_no_wild_type_copy < 0.1 for c in calls)


class TestSummarise:
    def test_expected_count_is_the_sum(self):
        estimates = [p_no_wild_type_copy(post(0, 100)),
                     p_no_wild_type_copy(post(50, 50))]
        summary = summarise_buffering(estimates)
        assert summary.expected_unbuffered == pytest.approx(1.0)
        assert summary.complete

    def test_partial_sum_is_not_reported_as_a_total(self):
        estimates = [p_no_wild_type_copy(post(0, 100)), p_no_wild_type_copy(None)]
        summary = summarise_buffering(estimates)
        assert summary.expected_unbuffered is None
        assert summary.assessed_expected == pytest.approx(1.0)
        assert summary.n_assessed == 1


class TestCallModel:
    def test_probability_validated(self):
        kwargs = dict(
            gene="ERG11", mutation="Y132F", zygosity=Zygosity.HETEROZYGOUS,
            allele_fraction=0.5,
        )
        assert Call(p_no_wild_type_copy=0.25, **kwargs).p_no_wild_type_copy == 0.25
        with pytest.raises(ValueError, match="p_no_wild_type_copy"):
            Call(p_no_wild_type_copy=1.5, **kwargs)


def record():
    return ResistanceRecord(
        species=SPECIES, gene="Erg11", drug="Fluconazole",
        mutation=Substitution("Y", 132, "F"), mutation_type=MutationType.SNP,
        confidence=Confidence(1), source_db="test",
    )


class TestAnnotateIntegration:
    def test_buffering_attached_and_counted(self):
        index = ResistanceIndex([record()], SPECIES)
        (call,), report = annotate(
            [measured_variant(ref_depth=0, alt_depth=100, gt="1/1")],
            index,
            buffering=True,
        )
        assert call.p_no_wild_type_copy > 0.99
        assert call.call.zygosity_posterior is not None  # implied switch
        assert report.buffering_assessed == 1

    def test_buffering_off_by_default(self):
        index = ResistanceIndex([record()], SPECIES)
        (call,), report = annotate([measured_variant()], index)
        assert call.p_no_wild_type_copy is None
        assert report.buffering_assessed == 0

    def test_invalid_buffering_assumptions_refused(self):
        index = ResistanceIndex([record()], SPECIES)
        with pytest.raises(ValueError, match="buffering_p_trans_unresolved"):
            annotate([measured_variant()], index, buffering=True,
                     buffering_p_trans_unresolved=2.0)

    def test_trans_pair_through_annotate(self):
        index = ResistanceIndex([record()], SPECIES)
        variants = [
            measured_variant(gt="1|0", pos=100),
            measured_variant(gt="0|1", pos=200),
        ]
        variants[1] = Variant(
            chrom="chr1", pos=200, ref="A", alt="T", genotype="0|1",
            allele_fraction=0.5, af_source=AFSource.FORMAT_AD, depth=100,
            filter_="PASS", ref_depth=50, alt_depth=50,
            counts_source=AFSource.FORMAT_AD,
            consequences=(Consequence(
                gene="ERG11", annotation="missense_variant",
                substitution=Substitution("K", 143, "R")),),
        )
        calls, _ = annotate(variants, index, buffering=True)
        assert len(calls) == 2
        assert all(c.p_no_wild_type_copy > 0.99 for c in calls)


class TestReportIntegration:
    def _calls(self):
        index = ResistanceIndex([record()], SPECIES)
        calls, report = annotate(
            [measured_variant(ref_depth=0, alt_depth=100, gt="1/1")],
            index, buffering=True,
        )
        return calls, report

    def test_json_tsv_text_carry_it(self):
        calls, report = self._calls()
        context = ReportContext(
            isolate_id="x", species=SPECIES, vcf_path="x.vcf", buffering=True,
        )
        as_dict = to_dict(calls, context, annotation_report=report)
        assert as_dict["calls"][0]["p_no_wild_type_copy"] == pytest.approx(1.0, abs=1e-3)
        assert as_dict["provenance"]["buffering"]["enabled"] is True
        assert as_dict["annotation_summary"]["buffering_assessed"] == 1
        tsv = to_tsv(calls)
        assert "p_no_wild_type_copy" in tsv.splitlines()[0]
        text = to_text(calls, context, annotation_report=report)
        assert "P(no wild-type copy) 1.000" in text


class TestCalibrationSanity:
    def test_simulated_sites_are_mean_calibrated(self):
        """Generative check: mean predicted P(aa) tracks the true frequency.

        Sites are drawn from the stated model (genotype priors, LOH
        duplicating a haplotype, binomial counts at depth 30) and scored
        with the matching ``p_loh``. Loose tolerance: this pins the
        direction and rough magnitude, not exact calibration of a model
        whose priors are assumptions.
        """
        rng = random.Random(20261214)
        n, depth, p_loh = 3000, 30, 0.4
        predicted = 0.0
        actual = 0
        for _ in range(n):
            u = rng.random()
            if rng.random() < p_loh:
                genotype = 0 if u < 0.75 else 2
            else:
                genotype = 0 if u < 0.6 else (1 if u < 0.9 else 2)
            theta = (0.01, 0.5, 0.99)[genotype]
            alt = sum(1 for _ in range(depth) if rng.random() < theta)
            estimate = p_no_wild_type_copy(post(depth - alt, alt), p_loh)
            predicted += estimate.probability
            actual += genotype == 2
        assert predicted / n == pytest.approx(actual / n, abs=0.04)


PARITY = (
    Path(__file__).resolve().parent.parent
    / "r" / "mycoamr" / "inst" / "extdata" / "parity"
)


class TestCliBuffering:
    def test_buffering_flag_json(self, capsys):
        code = cli_main([
            "annotate", str(PARITY / "parity.vcf"),
            "--species", SPECIES,
            "--database", str(PARITY / "parity.tsv"),
            "--format", "json", "--quiet", "--buffering",
        ])
        assert code == 0
        data = json.loads(capsys.readouterr().out)
        (row,) = data["calls"]
        # The parity call is a balanced heterozygote: buffered.
        assert row["p_no_wild_type_copy"] < 0.01
        assert data["provenance"]["buffering"]["enabled"] is True
        assert data["annotation_summary"]["buffering_assessed"] == 1


class TestCohortSeriesRow:
    def test_expected_delta_carried_and_null_when_incomplete(self, tmp_path):
        from mycoamr.cohort.manifest import load_manifest, series
        from mycoamr.cohort.metrics import IsolateMetrics, SampleAnalysis
        from mycoamr.cohort.report import _series_row
        from mycoamr.zygosity import LOHMap, PhaseReport

        manifest = tmp_path / "cohort.tsv"
        manifest.write_text(
            "run_accession\tisolate\tpatient\tfluconazole_mic_ug_ml\tmic_source\n"
            "SRR1\t1\tp\t0.25\tx\nSRR2\t2\tp\t4\tx\n"
        )
        member = series(load_manifest(manifest))[0]

        def analysis(run, expected):
            metrics = IsolateMetrics(
                run=run, variants=10, heterozygous=5, resistance_matches=1,
                unbuffered=0, expected_unbuffered=expected,
                buffering_n_assessed=1 if expected is not None else 0,
            )
            return SampleAnalysis(
                metrics=metrics, calls=[], loh_map=LOHMap([]),
                phase=PhaseReport(),
            )

        row = _series_row(member, {
            "SRR1": analysis("SRR1", 0.25),
            "SRR2": analysis("SRR2", 1.75),
        })
        assert row["expected_unbuffered_delta"] == pytest.approx(1.5)

        row = _series_row(member, {
            "SRR1": analysis("SRR1", None),
            "SRR2": analysis("SRR2", 1.75),
        })
        assert row["expected_unbuffered_delta"] is None


class TestPartnerEligibilityIsNotDatabaseDependent:
    """``partner_calls`` deliberately admits variants FungAMR has never seen.

    The docstring of :func:`buffering_estimates` states the reason: "Pass the
    full annotation here so a novel (unmatched) partner variant still counts:
    whether a wild-type copy remains is a property of the gene, not of the
    database." Nothing enforced that, so filtering partners down to
    database-matched calls -- which looks like a tightening, and which a
    reader of ``BufferingPartner``'s own docstring might think is intended --
    would silently reverse the decision without failing a test.

    It matters because P(no wild-type copy) would otherwise rise and fall
    with FungAMR's coverage of a gene: an isolate whose partner substitution
    happens to be uncurated would be reported as buffered, and the same
    isolate would become unbuffered on the next release, with no change in
    its genome.
    """

    def test_a_partner_with_no_mutation_label_still_removes_the_buffer(self) -> None:
        focal = fake_call(1000, "0/1", gene="ERG11", mutation="Y132F")
        # A novel partner: same gene, heterozygous, no curated substitution.
        novel = fake_call(1120, "0/1", gene="ERG11", mutation="")

        alone = buffering_estimates([focal], None, partner_calls=[focal])
        with_novel = buffering_estimates(
            [focal], None, partner_calls=[focal, novel]
        )

        assert alone[0].probability is not None
        assert with_novel[0].probability is not None
        # The novel partner is counted, so the focal call is less buffered.
        assert with_novel[0].probability > alone[0].probability
        assert len(with_novel[0].partners) == 1

    def test_partner_in_another_gene_is_never_counted(self) -> None:
        focal = fake_call(1000, "0/1", gene="ERG11", mutation="Y132F")
        elsewhere = fake_call(1120, "0/1", gene="TAC1", mutation="")

        alone = buffering_estimates([focal], None, partner_calls=[focal])
        with_other = buffering_estimates(
            [focal], None, partner_calls=[focal, elsewhere]
        )

        assert with_other[0].probability == pytest.approx(alone[0].probability)
        assert with_other[0].partners == ()
