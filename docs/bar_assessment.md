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
rather than ignored.

**Corrected after the numbers audit (`numbers_audit.md`): I overstated this.**
The artifact attaches a confound to it that I quoted it without. Evidence
strength is not independent of study design -- strongly evidenced mutations were
characterised largely in resistant clinical isolates, which are selected for
homozygosity, while weakly evidenced ones are common polymorphisms from carriage
surveys -- so part of the gradient reflects which isolates each class was
discovered in rather than biology. The direction is also the opposite of the
naive reading: a wild-type copy survives more often where the evidence is
*weaker*. It remains worth reporting, with the confound attached wherever the
rho appears, but it is not a finding that zygosity tracks resistance biology and
should not be used as one.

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

---

## Stress-testing the methods verdict itself — 2026-12-25

The discovery question has been answered twice. The half never tested is the
half I said was fine. Four objections a hostile reviewer would raise, each
checked against the repository rather than argued.

### 1. "Presence-only scoring at chance is a tautology, not a benchmark"

**The strongest objection to the paper.** Of course a tool that does not try to
emit zygosity scores at chance on zygosity. Framed carelessly this reads as
beating competitors at a game only we are playing.

**Answered, and already in the draft.** The benchmark does not score tools on
outputs they do not produce; it scores the *derived state every representation
can be reduced to* — is any wild-type copy left? — which a presence list does
answer, by asserting the variant is there. The draft says this explicitly at
line 508. It must stay in the Results text and not migrate to a methods
footnote, because without it the central table looks rigged.

### 2. "Your only truth is your own simulator"

**Answered better than I had credited.** The posterior is checked against three
independent callers, not just synthetic data: bcftools versus FreeBayes over
272,093 shared sites at 99.765% exact-genotype agreement with AF Spearman 0.945;
GATK/FreeBayes at >= 99.8%; and DeepVariant, where GT agreement is 86.0-97.5%
**but the read-count posterior's MAP matches at 98.3-99.3% with ECE
0.003-0.011**.

That last contrast is the strongest single piece of evidence in the project and
is currently buried in a subsection. The hard calls disagree most exactly where
the posterior stays stable, and the disagreement is "almost entirely
bcftools-het sites DeepVariant calls hom-alt" — the het/hom boundary the library
exists to resolve. Independent callers disagree there; the posterior does not.

The concordance work is also correctly bounded: "neither caller is a reference
standard, so no precision or recall is derived from them." Reviewers notice that
kind of restraint.

### 3. "snippy is built for haploid bacteria; criticising it is a strawman"

**Partly fair, and the framing must respect it.** snippy does what it says. The
claim cannot be that snippy is defective. It is that snippy and TheiaEuk are
used on diploid fungal genomes, in practice, and that the heterozygosity is
**detected by the caller and removed by the filtering policy** — 0 of 27,355
reported against 135,987 of 169,048 raw. The defect is in the application, not
the tool, and the sentence has to say so.

### 4. No experimental confirmation of zygosity — confirmed absent

**There is none.** No ddPCR, Sanger, FISH or karyotyping anywhere in the
repository. Every validation is computational or caller-versus-caller. If a
reviewer demands orthogonal wet-lab confirmation that a call the library makes
heterozygous is truly heterozygous, there is no answer, and this project will
not be generating one.

**What makes this survivable is the venue.** Neither comparator paper has
experimental validation either: ABAQS is scored against BUSCO and PSAURON,
REMAG against binning metrics on simulated and real data. Computational
validation against independent computational standards is the norm in this
category. It is a limitation to state plainly in the Discussion, not a hole to
paper over.

### The question underneath all four

**"Why compute a number that predicts nothing?"** A reviewer who has read the
nulls will ask it, and the paper must answer it in its own voice rather than
leaving it implied.

The answer exists but is buried in an artifact: *"a wild-type copy remains" is a
genotype statement, not a claim of phenotypic susceptibility.* The contribution
is that presence-based annotation **cannot express the distinction**, and that
the distinction is common — 42.5% pooled, 14.6% restricted to the canonical set,
with a gradient against evidence strength at rho 0.301, p = 0.0002. Reporting a
genotype correctly does not require that the genotype predict a phenotype in
every cohort you can find. That sentence, or one like it, belongs in the
Discussion.

### Re-verdict

**Unchanged: it clears the bar as a methods paper.** The check made the case
stronger rather than weaker — objections 1 and 2 are already answered in the
repository, and objection 2's answer is better evidence than I had been giving
it credit for.

**Objection 4 is a real and permanent limitation** and should be stated as one.
**Objection 3 is a framing risk** that is entirely within our control.

What would change this verdict: if the derived-state justification were cut for
length, or if the snippy claim were written as "snippy is broken". Both are
drafting errors rather than evidence problems, and both are avoidable.

There is still no deadline. But the evidence is not the reason to wait.
