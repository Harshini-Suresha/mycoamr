# Does the evidence meet the Bioinformatics bar?

Asked before drafting, which is the right order. Assessed against the two
Genome Analysis papers read from the current issue (ABAQS btag832, REMAG
btag901) rather than against an impression of the journal, and against its own
stated category requirements.

## What we actually have

80 validation documents, 77 machine-readable artifacts, 1,309 passing tests, and
six CI jobs including a reproduce-from-clean-clone gate. 62 dated entries in a
pre-registration log. That volume is not itself an argument, and is not offered
as one; what follows is about what the evidence shows.

## The decisive comparison

Both published papers rest on one thing: **a measurable "we beat X on Y" claim
against named competitors.** ABAQS is more comprehensive than BUSCO and PSAURON.
REMAG recovers more near-complete eukaryotic genomes than state-of-the-art
binners. Neither paper discovers new biology; both are methods papers, and both
were accepted in the category we are targeting.

**We have a claim of exactly that kind, and it is the strongest part of the
case:**

| claim | measured |
|---|---|
| presence-only representations cannot express the quantity | ~0.50, chance, on derived state at carried sites |
| hard thresholds lose true homozygous-alternate sites | 9–17% missed at depth >= 30 |
| the posterior recovers it | 0.98–1.00 well-specified, 0.96–0.98 overdispersed |
| the posterior is calibrated | ECE 0.006 |
| the information is discarded, not absent | snippy 0 of 27,355 reported, 135,987 of 169,048 raw |

The last row is stronger than the equivalent in either published paper, because
it measures the competitor's loss rather than asserting a limitation. And unlike
ABAQS, our comparative benchmark has synthetic ground truth, so the derived-state
scoring is unambiguous rather than consensual.

**On the methodological axis the journal actually judges, this clears the bar.**

## Correction, same day: two of the three gaps below were wrong

Written before checking the artifacts, and checking them refuted two of the
three. Left in place below with this correction above them, because an
assessment that quietly edits out its own errors is not an assessment.

**Gap 1, application scale, was wrong.** I wrote "four isolates", having
conflated the comparative benchmark (four isolates, which is correct for that
analysis) with the application, which runs across **191 called VCFs, 157
isolates and 285 FungAMR-matched resistance-variant observations**. That is a
corpus, not a demonstration, and the comparison with ABAQS's 1700 genomes is far
less unfavourable than I made it.

The application is also already handled more carefully than I credited. The
pooled figure is 121/285 (42.5%) retaining a wild-type copy, and the manuscript
**refuses to quote it**, in those words, because the spectrum is dominated by
common polymorphisms -- *ERG11* D116E (70), V437I (56), E266D (40), K128T (37)
-- that FungAMR grades in the weak tail. It reports instead the restricted
canonical set at 12/82 (14.6%). Leading with the conservative number over the
flattering one, and saying why, is the right call and was already made.

**Gap 2, no positive registered biological result, was wrong.** v1.31 was
registered before any correlation was computed and its recorded verdict is
POSITIVE: ESM-2 masked-marginal scores track continuous DMS selection
coefficients for *ERG11* at within-position Spearman +0.356 to +0.397, clearing
a leave-one-out baseline in six of six azoles where four were required in
advance. It is a registered, pre-specified, positive result. What is true, and
all I should have said, is that it is on an external database rather than on
isolates, and that the *cohort phenotype* endpoints are the ones that returned
nulls.

There is also a second result I passed over: across the 285 observations, a
remaining wild-type copy tracks FungAMR evidence strength at Spearman
rho = 0.301, isolate-cluster bootstrap 95% CI 0.195-0.404, isolate-level
permutation p = 0.0002, with repeat observations within isolates resampled
rather than ignored. "What survives is the gradient rather than the level" is
the manuscript's own phrase, and it is a substantive finding with
clustering-aware inference behind it.

**Gap 3, no runtime benchmark, was correct** and is the one real gap.

The verdict below stands, and if anything is strengthened: the paper clears the
bar as a methods paper. But it clears it with more in hand than this document
first credited, and the drafting should not be shaped around deficits that are
not there.

## Where we are genuinely weaker

Three gaps, stated plainly.

**1. Scale of demonstration.** ABAQS is applied to 1700+ fungal and algal
genomes; REMAG to multiple simulated and real datasets of varying size and
origin. Our comparative benchmark runs on four isolates plus synthetic truth.
Reviewers in this category read application at scale as evidence of utility, and
four isolates will read as thin beside 1700 genomes.

*This is fixable with material we already have.* The 14.6% buffered-prevalence
figure across canonical resistance calls is the analogue of ABAQS's 1700
genomes: it is the tool applied across a corpus, and it is the number that shows
the quantity is not a corner case. It is currently labelled post hoc and placed
late. It must stay labelled post hoc -- it was not pre-registered and that does
not change -- but it belongs in the application section rather than buried,
where its honest label costs little and its absence costs a lot.

**2. No positive registered biological result.** Both published papers end with
the method doing something: ABAQS reveals different annotation challenges across
kingdoms, REMAG recovers plankton MAGs. Our registered cohort endpoints returned
four nulls and one not evaluable. Neither published paper contains anything
comparable, and the category warns that "small improvements ... will generally
not be suitable, unless novel biological results have been predicted and
verified."

The protection is that the first half of that clause does not apply: this is not
a small improvement to an existing algorithm but a different representation, and
the snippy measurement is the evidence. The paper must therefore be framed as a
representation-and-measurement contribution, and must not promise a predicted
and verified phenotype it does not have.

**3. No runtime benchmark.** Both papers have one -- REMAG gives computation
time its own numbered subsection. Ours appears incidentally in two artifacts and
nowhere as a dedicated measurement. This is cheap to fix and expected.

## Verdict

**Yes, the evidence can meet this journal's bar, as a methods paper, and it
cannot meet it as a discovery paper.** The distinction decides the draft.

A paper whose Results run calibration, derived-state benchmark against named
competitors on synthetic truth, the measured loss in snippy and TheiaEuk,
runtime, and then application across a corpus, with the cohort programme
reported honestly in a short subsection and in full in supplementary, is the
same kind of paper as the two read. It is competitive.

A paper that leads with the buffering thesis and reports five attempts to
demonstrate it is not that paper, and would struggle -- not because nulls are
disqualifying, but because the novelty claim would rest on something the
evidence does not support, and a reviewer would be right to say so.

Nothing in this changes a number, a threshold or a verdict. It is a decision
about which true thing the paper is about.

## What is not yet established

Whether *Bioinformatics* appears on OUP's Jisc-affiliated journal list, so
whether the APC is genuinely waived. And the archived Zenodo release is still
v0.1.0, which carries the phase defect; the abstract's availability sentence
cannot cite it.
