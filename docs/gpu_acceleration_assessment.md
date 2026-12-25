# Is there GPU work worth doing here? A searched answer

Written 2026-12-25 because the question had been answered from reasoning rather
than from looking. The short answer is no, and the reasons are worth keeping
because two of them are not about hardware.

## What exists, and it is real

GPU-accelerated secondary analysis is mature. NVIDIA Parabricks packages
GPU builds of BWA-MEM, DeepVariant, HaplotypeCaller and others, is free as a
container on NGC, and NVIDIA's own figures put germline analysis at under ten
minutes against about sixteen hours on CPU. Independent GPU ports of BWA-MEM
report roughly 3-6x end-to-end over BWA-MEM on datacenter cards (A40, A6000,
A100), with per-stage gains from 2x to 7.9x, and verify that the GPU code
reproduces BWA-MEM's own output. Partial acceleration of seed extension alone
gives about 2x. None of this is vapour.

## Reason one: the hardware does not qualify

Parabricks v4.7 lists Hopper, Blackwell and GB10-class GPUs and requires at
least 16 GB per GPU. v4.5.x accepted CUDA architectures 75, 80, 86, 89, 90, 100
and 120. Kaggle's free accelerators are the P100 (compute capability 6.0) and
the T4 (7.5). The T4 met the 4.5.x list and does not appear in 4.7's; the P100
fell outside even 4.5.x and was last covered around Parabricks 3.7. So the
current tool does not run on the hardware available here, and the independent
BWA-MEM GPU ports were benchmarked on datacenter cards with no published
consumer-GPU comparison.

This reason is the weakest of the three, because hardware changes.

## Reason two: DeepVariant is measurably bad on fungi

Searched for a retraining or accuracy study on a diploid *Candida* genome and
found none. The nearest evidence is worse than absence:

- A user running DeepVariant's pangenome mode on a **haploid fungal pangenome**
  reports good recall but poor precision, around **0.38 for indels**, with the
  regular linear-genome pipeline giving similar results.
- TrioTrain, the bovine retraining framework, exists precisely because extending
  DeepVariant to diploid species without Genome-in-a-Bottle resources is hard,
  and it needs trio data this project does not have.
- A separate preprint argues retraining DeepVariant per non-human species is
  impractical.

So the GPU-accelerated caller is the one with no established accuracy on this
clade, and the one fungal data point available is a precision figure that would
be disqualifying.

## Reason three: it would contaminate the thesis, which is the real objection

This is the reason that would stand even on an H100 with a *Candida*-trained
model.

TrioTrain's authors report that training on bovine genomes **alters
DeepVariant's priors for heterozygosity and copy number variation**. Those two
priors are the exact quantities this project is about. The buffering thesis is a
claim about heterozygosity in an obligately heterozygous diploid, and the dosage
work is a claim about copy number. Feeding the method's input through a caller
carrying a learned het and CNV prior from another species would put a prior on
heterozygosity upstream of a measurement of heterozygosity.

The library also consumes **allelic depths**, not genotypes. Its whole argument
is that a hard genotype call discards what you need. A GPU caller that is faster
at producing hard calls accelerates the step the project exists to argue
against. The useful output would be the same `AD` field `bcftools` already
produces on CPU.

## What the bottleneck actually is

Not compute. The nine CHIF-NET kernels pull paired FASTQ from ENA over HTTPS and
run `bwa` and `bcftools` at `THREADS = 4`. What has actually cost time in this
project, in order: a missing `dataset_sources` line that sent five kernels down a
dead download path, a concurrent-session cap of five, and a retry ladder that
spends about 1400 seconds backing off before it gives up. The 24 minutes each
failed kernel burned was almost entirely that ladder, not work. A 3-6x
alignment speedup against those is not the binding constraint.

The registered v1.26 comparison, the one piece of genuine machine learning here,
trained three architectures on 2,000,000 rows in about four minutes on CPU with
no `torch` installed. It did not want a GPU either.

## What would change this answer

A *Candida*-trained DeepVariant with published accuracy on a phased diploid
assembly, evaluated on allelic depths rather than hard calls, would be worth
revisiting -- and a phased diploid *C. albicans* assembly does exist, so the
training target is not hypothetical. Absent that, GPU time here would be
hardware in search of a problem, and the honest thing is to leave the slots
empty rather than fill them.

## Sources

- NVIDIA Parabricks overview and installation requirements, v4.5.1 / v4.7.0 /
  v4.7.1, docs.nvidia.com/clara/parabricks
- GPU acceleration of BWA-MEM, PMC10425913
- Seed-extension acceleration, TU Delft repository
- TrioTrain, Genome Research 35(8):1859 and PMC12315867
- DeepVariant pangenome mode on a fungal pangenome,
  github.com/google/deepvariant issue 1073
- GVRP preprint, biorxiv 2024.01.14.575595
- Phased diploid *C. albicans* assembly, PMC4054093

---

# A deeper search, 2026-12-25: two candidates that do survive

The assessment above searched callers and aligners only. Asked to look harder
and regardless of that conclusion, I searched simulation-based inference,
protein language models, structural prediction and GPU Bayesian frameworks.
**Two candidates survive, and the earlier blanket claim that nothing here is
GPU-shaped was too strong.** Neither is a result; both are proposals with named
risks.

## Candidate A: amortized neural posterior estimation on the existing simulator

`sbi` is a mature PyTorch package for recovering simulator parameters from
observations and returning a full posterior, amortized across observations. That
is structurally the problem this project already solves analytically, and the
simulator already exists in the package. Related packages: lampe, BayesFlow,
swyft, and sbijax on JAX.

**Why it is not a rerun of v1.26.** v1.26 trained a discriminative classifier on
a fixed binary label and returned NEGATIVE on the primary (+0.0117 against a
0.05 margin). Amortized NPE estimates the **joint posterior over copy number and
alt copies**, which marginalises over copy number rather than conditioning on a
supplied value -- and marginalising over copy number in the analytic model is
precisely what v1.26's registration pre-committed as the step a win would
license. The out-of-distribution arm did show the analytic posterior degrading
at copy numbers 10 and 12 (0.8370 against the network's 0.9480).

**The risk, named plainly.** v1.26 asked "does a learned model beat the analytic
posterior?" and the answer was no at the registered margin. Reaching for a
larger method until the answer changes is exactly the failure the pre-registration
discipline exists to prevent. Any v1.28 here must fix its margin in advance,
must not reuse v1.26's test set, and must treat a second negative as the
expected outcome rather than a reason to try a third method.

**Cost:** no new data at all. The simulator is already written.

## Candidate B: protein language model scores for ERG11, combined with ploidy

This is the stronger scientific proposition and the better answer to "novel".

**The gap is real.** ESM variant scoring has been applied to **Erg3** across five
*Candida* species in a 2025 mBio paper, scoring each missense substitution by the
log-likelihood gap between mutant and wild-type residue. AMRscope uses ESM2
embeddings to predict resistance but was trained on *M. tuberculosis*. Searching
specifically for ESM applied to **ERG11**, the azole target, returned nothing. The
method is established in this clade and has not been pointed at this gene.

**The data exists, but not here.** The project's own truth set carries only five
distinct ERG11 substitutions -- K143R, F126L, K128T, D116E, R467K -- which cannot
support any claim about score separation. FungAMR supplies the scale: 35,792
curated entries over 208 drugs, 246 genes and 95 fungal species, and it is the
first fungal resistance database to grade evidence for or against each mutation.
This project already cites FungAMR record counts and already uses its companion
tool ChroQueTas, so the dependency is not new.

**The genuinely novel part is the combination, not the scores.** A per-variant
effect score answers "how damaging is this substitution". This project answers
"how many copies carry it, and is a wild-type copy still there to buffer it".
Nobody has put those together. A substitution that ESM scores as severe but which
sits heterozygous beside an intact wild-type copy is a different clinical object
from the same substitution after loss of heterozygosity, and that distinction is
this project's own contribution.

**The risk, named plainly.** Circularity. If FungAMR's confidence grades rest
partly on conservation or structural reasoning, ESM will partly recapitulate the
label rather than predict it, and apparent performance would be an artifact. Any
registration must pre-specify how that is tested -- for instance by stratifying
on FungAMR's confidence tier and checking whether separation survives inside the
highest-evidence tier only, where labels came from phenotype rather than
inference.

**Hardware:** ESM-2 at 650M parameters is inference only and fits a T4 or P100
comfortably, so unlike Parabricks this does run on the hardware available.

## What has not changed

Nothing above rescues GPU variant calling. Parabricks still requires
Hopper/Blackwell-class cards, DeepVariant still has no published accuracy on a
diploid *Candida* genome, and the prior-contamination objection in the section
above still stands. The two candidates here are new analyses, not accelerations
of the existing pipeline.

Both are proposals. Neither has been registered, neither has been run, and
neither is promised to produce anything. The honest summary is that the earlier
"nothing is GPU-shaped" was wrong about scope: it was right about the pipeline
and wrong about the science that could sit beside it.

## Sources for this section

- sbi reloaded, arXiv 2411.17337 and JOSS 10.21105/joss.07754
- Neural methods for amortized inference, arXiv 2404.12484
- Erg3 loss-of-function with ESM-1b scoring, mBio 10.1128/mbio.01419-25
- AMRscope, bioRxiv 2025.09.12.672331
- FungAMR, Nature Microbiology s41564-025-02084-7
- Clinical Erg11 substitutions on a Cyp51 homology model, PMC4291385
