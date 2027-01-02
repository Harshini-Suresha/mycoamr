"""Paper-level multiplicity account, derived from ANALYSIS_PLAN.md.

The plan corrects within families (BH, Holm) section by section, but no
single document stated how many hypotheses the paper tests in total or
how the families sit together. This script enumerates every test-bearing
section heading of the plan, assigns each to its family with the
correction that section registers, and writes the supplement table
(``data/validation/multiplicity_table.tsv``). The family assignment is
curated (it takes judgement); the enumeration is computed, and
``tests/test_multiplicity_table.py`` pins the count so a new plan section
without a table row fails CI.

Usage:
    python examples/multiplicity_table.py
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PLAN = REPO / "ANALYSIS_PLAN.md"

#: Headings that register no hypothesis test.
NON_TEST_HEADINGS = {
    "Question",
    "Data and inclusion",
    "Before registering any further endpoint — checklist",
    "Deviations",
}

#: (keyword, family, correction) -- first match wins, ordered most specific first.
_VERSION_KEY = re.compile(r"v\d+\.\d+")

FAMILY_RULES: tuple[tuple[str, str, str], ...] = (
    # v1.58 supersedes v1.57's primary. One estimand, A - C, with A - B as a
    # required fourth condition rather than a second test: it can only veto
    # support, never create it. Its own family; correction internal.
    ("v1.58", "LOH at ERG11 by carriage class",
     "own family; one contrast, four conditions all required"),
    # v1.57 tests one thing: whether resistance loci are homozygous in excess
    # of each isolate's own matched-locus background. Its own family. One
    # estimand, one permutation test, three conditions all required, so the
    # correction is internal to the section. The same-chromosome and
    # genome-wide control universes are not two tests: the first is the
    # registered primary and the second a sensitivity reported beside it.
    ("v1.57", "Excess homozygosity at resistance loci",
     "own family; one permutation test, three conditions all required"),
    # v1.56 is a gating rule for whether the phase measurement may extend to
    # the ONT-only isolates, written post hoc and labelled so in the plan. It
    # registers one comparison that can yield a reported verdict: ONT F1
    # within the short-read-unresolved stratum against ONT F1 overall, on the
    # same sample, refused if the drop exceeds 0.05 in more than one admitted
    # isolate. Its own family: a single stratified contrast whose only
    # function is to veto an extension, never to create a positive finding,
    # so it adds no multiplicity to any reported endpoint.
    ("v1.56", "ONT het calling transfer to short-read-unresolved pairs",
     "own family; one stratified contrast, veto-only"),
    # v1.38 scales v1.24's dosage question to the Fan 2023 global cohort. Its
    # own family: one pre-specified nested model comparison requiring all three
    # of Freedman-Lane p, bootstrap CI and delta-AIC, so the correction is
    # internal to the section. No secondary endpoint is registered, and the
    # censored-MIC sensitivity is a robustness check on the same single test
    # rather than a second test, so it adds no multiplicity.
    ("v1.38", "ERG11 allele dosage in the Fan 2023 cohort",
     "own family; one nested comparison, three conditions all required"),
    # v1.37 tests one permutation difference in P(no wild-type copy) between
    # fluconazole-evolved lineages and their untreated parents. Its own family:
    # a single pre-specified two-group contrast. The non-azole locus set is a
    # falsification check that can only veto a positive, never create one, so
    # it is not a second test of the hypothesis and adds no multiplicity. The
    # per-gene and hsp104 breakdowns carry no thresholds and no verdicts.
    ("v1.37", "P(no wild-type copy) under fluconazole selection",
     "own family; one pre-specified permutation test, veto-only control set"),
    # v1.41, v1.42, v1.43, v1.44 and v1.46 are ONE family, deliberately. All three ask
    # whether Section 3.3's measured trans asymptote generalises beyond the
    # six isolates it was measured on -- v1.41 across species in
    # C. tropicalis, v1.42 across studies within C. albicans, v1.43 across
    # four further studies within C. tropicalis. They are three chances for
    # the same claim to succeed, and treating them as separate families would
    # be the error this table exists to prevent: any statement that the
    # asymptote "replicates" rests on all the primaries, so they are
    # Holm-corrected together for that claim.
    # v1.43 joined this family when it was registered rather than being given
    # one of its own, even though it tests a claim v1.41 made rather than the
    # original measurement. Its primary asks the same question of the same
    # quantity, and a third bite at "the asymptote replicates" is exactly what
    # a family is for.
    # Each cohort may still be reported on its own, uncorrected, as a
    # measurement of that cohort -- what needs the correction is the
    # generality claim, not the per-cohort number.
    # Within each section, the primary (a 95% CI upper bound below 0.25) is
    # the single confirmatory test. The window criterion is descriptive and
    # carries no test statistic, and v1.42's held-out log-loss was demoted to
    # descriptive at registration because three isolates cannot support the
    # leave-one-out comparison v1.34 registered at six.
    ("v1.41", "Generality of the measured trans asymptote (C. tropicalis arm)",
     ("Holm across the replication primaries (v1.41, v1.42, v1.43, v1.44, v1.46) for any "
      "generality claim; per-cohort primary uncorrected; window descriptive")),
    ("v1.42", "Generality of the measured trans asymptote (C. albicans arm)",
     ("Holm across the replication primaries (v1.41, v1.42, v1.43, v1.44, v1.46) for any "
      "generality claim; per-cohort primary uncorrected; log-loss "
      "descriptive by registration")),
    ("v1.43", ("Generality of the measured trans asymptote "
               "(C. tropicalis, four further studies)"),
     ("Holm across the replication primaries (v1.41, v1.42, v1.43, v1.44) "
      "for any generality claim; per-study primary uncorrected; window and "
      "per-study consistency descriptive")),
    # v1.44 is a third species, and it joins the same family for the same
    # reason. Its own registration carries no secondary window, because
    # there is no prior measurement in P. kudriavzevii to anchor one and an
    # invented window would be unfalsifiable; the classification it does
    # register is descriptive and carries no test statistic.
    # v1.45 is a simulation. Its three criteria ask different things about one
    # set of runs -- was the tract detected, were its edges placed, were there
    # spurious calls -- rather than offering three chances at one claim, so
    # they are reported jointly and uncorrected. It is also not a hypothesis
    # test about nature: the tracts come from the model's own generative
    # process, so there is no population parameter to be wrong about.
    # v1.50's three criteria are hierarchical by registration: the secondary
    # is only interpreted if read-backed phase agrees with the assembly, and
    # the tertiary only if the regime holds. A fixed testing sequence spends
    # no extra alpha, so no adjustment is applied; the ordering is the
    # correction and it was fixed before the assemblies were aligned.
    ("v1.50", "Phase against a long-read phased diploid assembly",
     ("No correction: three hierarchically ordered criteria, the sequence "
      "fixed in advance; a gatekeeping order spends no extra alpha")),
    # v1.51's two confirmatory criteria test different hypotheses on
    # different data: the primary asks whether the resolved and unresolved
    # pair populations differ in genomes v1.50 did not use, the secondary
    # whether switching the prior moves mycoamr's output on an annotation
    # cohort. Neither substitutes for the other and passing one licenses no
    # claim about the other, so Holm across them would correct for tests that
    # cannot inflate each other's error rate -- the same reason v1.48 takes no
    # correction. They are not hierarchical either, so v1.50's gatekeeping
    # rationale does not carry: output impact is measurable whether or not the
    # population difference replicates.
    #
    # Two further features make this conservative rather than permissive. The
    # primary is conjunctive -- the criterion must hold in EVERY qualifying
    # genome, each against its own resolved-pair fraction -- which lowers the
    # false-positive rate rather than raising it. And the secondary is
    # registered to be reported in both directions: failure means the
    # parameter is inert, which is stated in advance as a result and not a
    # null to be buried, so there is no single claim being given two chances.
    # The tertiary carries no bar by registration and spends no alpha.
    #
    # It is not in the replication family (v1.41-v1.44, v1.46), which tests
    # whether the asymptote generalises across cohorts. v1.51 tests whether
    # two populations differ and whether the parameter is live.
    # v1.52 re-attempts v1.44 on different isolates. This IS a multiplicity
    # concern on its face -- two goes at "0.5 is wrong in a third species" --
    # and it is handled by what v1.44 returned, not by a correction. v1.44 was
    # NOT EVALUABLE: it produced no test of the hypothesis, because its floors
    # were never cleared, so there is no first p-value for a second to be
    # compared against. v1.52 is the first actual test, at bars identical to
    # v1.44's and lowered nowhere. The registration also forbids a third
    # attempt, which caps the family at one evaluable test by construction
    # rather than by our restraint after seeing the answer.
    # v1.53 tests the published C. albicans value out of sample. It belongs to
    # the replication family in spirit, but it is not a second chance at any
    # hypothesis: v1.42 asked whether the value survives one change of study
    # and reported that it did; v1.53 asks the same of a different study and
    # reports that it did not. Both are reported, neither replaces the other,
    # and the corpus holds no further C. albicans study to try, so the family
    # is closed by exhaustion of the data rather than by a stopping rule.
    ("v1.53", "Out-of-sample test of the published C. albicans value",
     ("No correction: the window was fixed before download, the result is "
      "reported in the direction it fell, and both this and v1.42's opposite "
      "outcome stand together rather than one superseding the other")),
    ("v1.52", "The third species, attempted on different isolates",
     ("No correction: v1.44 was NOT EVALUABLE and so supplies no test to "
      "correct against; identical floors and primary bar, no pooling, and a "
      "pre-registered refusal to attempt a third set of isolates")),
    ("v1.51", ("Replication of the prior's population difference, and whether "
               "the prior changes the library's output"),
     ("No correction: two confirmatory criteria on different hypotheses and "
      "different data, neither substituting for the other; the primary is "
      "conjunctive across genomes and the secondary is pre-committed to be "
      "reported in both directions, so no claim is given two chances")),
    # v1.48 asks a different question from the asymptote family entirely --
    # whether the genotype posterior beats the caller's own likelihoods -- and
    # is a single registered primary with one pre-committed criterion. It
    # shares no hypothesis with the replications, so Holm across them would
    # correct for tests that cannot inflate its error rate.
    ("v1.48", "Posterior versus the caller's own genotype likelihoods",
     ("No correction: a single registered primary on a hypothesis the "
      "replication family does not share")),
    # v1.49 is v1.47's own fit on a wider base, not a new sample testing
    # whether the parameter generalises. It re-asks one question with more of
    # the same evidence, and its criteria were set knowing the narrow answer,
    # which is recorded with the result rather than corrected for.
    ("v1.49", "The C. albicans asymptote on seven isolates rather than three",
     ("No correction: re-fit of v1.47 on a wider base, registered "
      "non-blind and reported as such; not in the replication family")),
    # v1.47 re-estimates the same quantity the replication family tests, but
    # it asks a prior question -- whether that quantity is identified at all
    # -- on data already analysed, and its primary is a model comparison
    # rather than another sample. It takes no correction and is not in the
    # family: Holm across the replications governs claims that the asymptote
    # generalises, not whether the parameter exists.
    ("v1.47", "Is the trans asymptote identified (free-asymptote fit)",
     ("No correction: re-analysis of data already measured, asking whether "
      "the parameter is identified rather than sampling again; not in the "
      "replication family")),
    ("v1.46", ("Independent-tool check of the trans asymptote "
               "(WhatsHap, C. albicans)"),
     ("Holm across the replication primaries (v1.41, v1.42, v1.43, v1.44, "
      "v1.46) for any generality claim; secondary window and the "
      "direct-evidence restriction descriptive")),
    ("v1.45", "Recovery of simulated LOH tracts by the HMM",
     ("No correction: three distinct properties of one simulated cohort "
      "(detection, localisation, false discovery), reported jointly; not a "
      "test about nature, so no family")),
    ("v1.44", "Generality of the measured trans asymptote (third species)",
     ("Holm across the replication primaries (v1.41, v1.42, v1.43, v1.44) "
      "for any generality claim; per-cohort primary uncorrected; "
      "classification descriptive, no window registered")),
    # v1.40 is v1.39's confirmatory form against a harder comparator, on a
    # cohort whose posteriors have not been scored. Its own family: one
    # pre-specified paired difference with a bootstrap CI. Conjunctive
    # criteria, and the 28 isolates are the resampling unit of that single
    # test, so no correction is owed. It does not join v1.39's family: the
    # cohort, species and comparator all differ, and v1.39 is not restated.
    ("v1.40", "Posterior versus an allele-fraction rule, C. tropicalis",
     ("own family; one pre-specified paired Brier difference, 95% bootstrap "
      "CI, criteria conjunctive so no correction owed")),
    # v1.39 asks whether the posterior carries information, which v1.36 could
    # not test. Its own family: one pre-specified Brier skill score against
    # climatology, with a bootstrap CI. The two criteria are a conjunction,
    # which is conservative rather than inflationary -- both must hold, so no
    # correction is owed for the pair. The 28 isolates are the resampling unit
    # of that single test, not 28 separate tests.
    ("v1.39", "Posterior information content against climatology",
     ("own family; one pre-specified Brier skill score, 95% bootstrap CI, "
      "criteria conjunctive so no correction owed")),
    # v1.36 scales the orthogonal-caller comparison to 28 isolates and tests
    # one regression slope against a null of 1. Its own family: a single
    # pre-specified slope with a bootstrap CI, so the correction is internal to
    # the section and it joins no cross-section set.
    ("v1.36", "Orthogonal-caller agreement slope at 28 isolates",
     "own family; one pre-specified slope, 95% bootstrap CI against a null of 1"),
    # v1.35 scores the HMM's mean tract length against the assumed 1 Mb on
    # held-out studies. Registered as an effect-size measurement, as v1.34 was:
    # windows within a tract are not independent, so no p-value is computed
    # from the window counts and none joins any correction family.
    ("v1.35", "Held-out predictive value of the fitted LOH mean tract length",
     "effect size only; no p-value computed, so no correction applies"),
    # v1.34 scores the measured trans asymptote against two alternatives on
    # held-out isolates. Registered as an effect-size measurement and not as a
    # hypothesis test: one het site joins many pairs, so no p-value is computed
    # from the pair counts and none joins any correction family.
    ("v1.34", "Held-out predictive value of the trans asymptote",
     "effect size only; no p-value computed, so no correction applies"),
    # v1.33 registers the C. dubliniensis MIC prediction before its data exist
    # (PRJNA1347061, embargoed). One primary and two secondaries that the
    # section itself orders and keeps unpooled, so the correction is internal:
    # the primary carries its own threshold and the secondaries are reported
    # separately by registration. It does not join the cross-cohort BH set
    # because it is a single cohort's primary, as for v1.23 below.
    ("v1.33", "C. dubliniensis MIC prediction (registered, data embargoed)",
     "single cohort primary; secondaries reported separately, not pooled"),
    # v1.22 registers one directional hypothesis about gene mechanism class,
    # tested on isolates that do not yet exist. Its own family: the test is a
    # Kruskal-Wallis followed by one pre-specified one-sided contrast, so the
    # correction is internal to the section and does not join the BH set.
    ("v1.22", "Dominance class and zygosity",
     "own family; Kruskal-Wallis then one pre-specified contrast"),
    # v1.21 registers one directional prediction tested across feature
    # classes; Holm within that family, as the script applies it.
    ("v1.21", "C. tropicalis telomere-proximal LOH",
     "single registered prediction; Holm across its classes"),
    # v1.20 registers a design sensitivity, not a hypothesis: it adds no
    # test to any family and so takes no correction. It is listed because
    # this table is an inventory of every plan section, and a section
    # missing from it would look like an unaccounted test.
    ("v1.20", "C. tropicalis atlas / architecture test",
     "no hypothesis; design sensitivity reported with the primary"),
    # v1.23 is the third test of the same endpoint as v1.18 and v1.19 and
    # belongs in their family. It is listed explicitly and ahead of the
    # single-digit keys because matching is by substring: "v1.2" matches
    # "v1.23", which silently filed this section under the v1.2
    # sensitivity family until the count guard caught the row.
    ("v1.23", "Bridge B (P(no WT) vs binary/AF)",
     "single cohort primary; no correction"),
    # v1.24 registers one directional hypothesis about ERG11 allele dosage in
    # the CHIF-NET cohort, with a three-part decision rule -- permutation
    # p < 0.05 AND a bootstrap CI excluding zero AND dAIC < -2 -- that must be
    # met in full. It is NOT a sensitivity analysis: the substring matcher
    # filed it as one, under v1.2, which would have exempted a primary test
    # from correction by accident.
    # v1.31 tests six drugs at once, which is a real multiplicity question and
    # is answered by the registration's own structure rather than by BH: signal
    # required the margin in at least four of six, so no single drug can carry
    # the claim, and the six are near-duplicates anyway -- the same 3,819
    # substitutions in one protein against one drug class, so the effective
    # number of independent tests is far below six. Correcting six correlated
    # tests as though independent would be the wrong correction, not a stricter
    # one. Like v1.28, it makes no claim about any isolate in this project.
    ("v1.31", "ESM-2 against the continuous DMS selection coefficient",
     ("outside BH; external-database methods test, 4-of-6 consistency rule in "
      "place of correction across correlated drugs")),
    ("v1.30", "Within-position discrimination at mixed ERG11 positions",
     "outside BH; POST HOC stratum of v1.28, cannot establish what v1.28 did not"),
    # v1.29 is another session's registration, committed here in 83f89b8 as a
    # side effect of staging the plan file. Its entry is derived from that
    # section's own text, not invented, so the guard stops failing for both.
    ("v1.29", "Amortized neural posterior over copy number (synthetic)",
     "outside BH; synthetic methods comparison, no biological claim"),
    ("v1.28", "ESM-2 zero-shot scoring of ERG11 substitutions",
     "outside BH; external-database methods test, no claim about any isolate"),
    ("v1.27", "Caller sensitivity of the posterior (control strain)",
     "outside BH; methods comparison on a control strain, no biological claim"),
    ("v1.26", "Learned baseline vs analytic posterior (synthetic)",
     "outside BH; synthetic methods comparison, no biological claim"),
    ("v1.25", "ERG11 allele dosage (Indian C. tropicalis)",
     "not runnable; no test run"),
    # v1.24 and v1.32 are two primary tests on the SAME 48 isolates against the
    # SAME endpoint, log2 fluconazole MIC. That is multiplicity by any reading,
    # and registering v1.32 is what created it -- v1.24's own comment used to say
    # no other section tested this cohort, which stopped being true the moment
    # v1.32 was written. Two primaries at alpha 0.05 each inflate the family-wise
    # rate to about 0.0975, so they take Holm together, exactly as v1.18's two
    # cohort primaries did. Leaving each at 0.05 and calling them separate
    # families would be the convenient answer rather than the correct one: the
    # tested terms differ, but the cohort, the outcome and the covariates do not.
    ("v1.24", "ERG11 allele dosage (CHIF-NET)",
     "Holm across 2 cohort primaries (v1.24, v1.32); three-part conjunctive rule"),
    ("v1.32", "ERG11 allele dosage (CHIF-NET)",
     "Holm across 2 cohort primaries (v1.24, v1.32); three-part conjunctive rule"),
    ("v1.19", "Bridge B (P(no WT) vs binary/AF)", "single cohort primary; no correction"),
    ("v1.18", "Bridge B (P(no WT) vs binary/AF)", "Holm across 2 cohort primaries"),
    ("v1.16", "C. tropicalis atlas / architecture test", "own family; three-way decision rule"),
    ("v1.17", "C. tropicalis atlas / architecture test", "own family; three-way decision rule"),
    ("v1.15", "LOH concentration (partition B)", "single test, unadjusted"),
    ("v1.12", "LOH concentration (repeat-aware null)", "outside BH; permutation floor"),
    ("v1.11", "LOH concentration (partition A)", "outside BH; post hoc promotion"),
    ("v1.14", "Cross-sectional replication (C. tropicalis)", "BH within cross-sectional family"),
    ("v1.13", "Cross-sectional replication (C. tropicalis)", "BH within cross-sectional family"),
    ("v1.10", "Cross-sectional replication ceiling", "not available; no test run"),
    ("v1.9", "Serial-cohort ceiling / prospective primary", "no test run"),
    ("v1.8", "Coste matched-substitution replication", "not runnable; no test run"),
    ("v1.7", "Fluconazole tolerance (Scott)", "BH within tolerance family"),
    ("v1.6", "McTaggart series (combined cohort)", "combined primary; see serial family"),
    ("v1.5", "Matched-substitution endpoint", "own family"),
    ("v1.3", "Probabilistic buffering sensitivity", "outside BH (sensitivity)"),
    ("v1.2", "Probabilistic buffering sensitivity", "outside BH (sensitivity)"),
    ("v1.1", "Prediction 3 (enrichment)", "own permutation test"),
    ("All-timepoints", "Serial-cohort sensitivity", "outside BH (post hoc)"),
    ("Mixed-effects", "Serial-cohort model", "secondary; patient-cluster bootstrap"),
    ("Orthogonal", "Orthogonal validation", "pre-specified subset; descriptive"),
    ("Synthetic calibration", "Calibration", "pre-specified grid; descriptive"),
    ("Truth set", "Labelled truth set", "error rates; descriptive"),
    ("Secondary endpoints", "Serial cohort (Ford)", "BH across 4 secondaries"),
    ("Primary endpoint", "Serial cohort (Ford)", "single primary; unadjusted"),
)


def plan_sections(plan: Path = PLAN) -> list[dict[str, str]]:
    """Every test-bearing ``##`` section of the plan, with family assignment."""
    headings = [
        line[3:].strip()
        for line in plan.read_text(encoding="utf-8").splitlines()
        if line.startswith("## ")
    ]
    rows = []
    for heading in headings:
        if heading in NON_TEST_HEADINGS:
            continue
        match = re.search(r"v(\d+\.\d+)", heading)
        version = f"v{match.group(1)}" if match else "v1.0"
        family, correction = "Registered analysis", "see plan section"
        for keyword, fam, corr in FAMILY_RULES:
            # A version key matches the version this heading actually declares,
            # never a substring of it. Plain "keyword in heading" filed v1.23
            # under the v1.2 family, because "v1.2" is a substring of "v1.23";
            # that was patched by listing v1.23 ahead of v1.2, and the same bug
            # then filed v1.24 under v1.2 as soon as v1.24 was registered. The
            # count guard caught it both times, but ordering is not a fix --
            # it has to be redone for every future version. Comparing the
            # extracted version exactly ends the class. Prose keys such as
            # "Primary endpoint" still match as substrings.
            if _VERSION_KEY.fullmatch(keyword):
                if keyword == version:
                    family, correction = fam, corr
                    break
            elif keyword in heading:
                family, correction = fam, corr
                break
        rows.append(
            {
                "plan_section": heading,
                "plan_version": version,
                "family": family,
                "correction": correction,
            }
        )
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        default=REPO / "data/validation/multiplicity_table.tsv",
    )
    args = parser.parse_args()
    rows = plan_sections()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["plan_section", "plan_version", "family", "correction"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    families = sorted({r["family"] for r in rows})
    print(f"{len(rows)} test-bearing plan sections in {len(families)} families")
    for family in families:
        n = sum(r["family"] == family for r in rows)
        print(f"  {family}: {n}")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
