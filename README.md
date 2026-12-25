# mycoamr

Ploidy-aware annotation of fungal antimicrobial resistance variants.

![tests](https://img.shields.io/badge/tests-1187%20passing-brightgreen)
![mypy](https://img.shields.io/badge/mypy-clean-brightgreen)
![ruff](https://img.shields.io/badge/ruff-clean-brightgreen)
![python](https://img.shields.io/badge/python-3.10%2B-blue)
[![PyPI](https://img.shields.io/pypi/v/mycoamr)](https://pypi.org/project/mycoamr/)
![licence](https://img.shields.io/badge/licence-MIT-blue)
![status](https://img.shields.io/badge/status-v1.0.0-green)
![repository](https://img.shields.io/badge/repository-public-brightgreen)
![zenodo](https://zenodo.org/badge/DOI/10.5281/zenodo.25265236.svg)

> **Repository and archive.** The repository is public, and the version
> reported in the manuscript is tag `v1.0.0`. The concept DOI
> `10.5281/zenodo.25265235` always resolves to the latest archived version;
> the currently archived one is `10.5281/zenodo.25265236` (v0.1.0, 16
> December 2026), a snapshot that predates this release and the fixes in
> the `1.0.0` section of [CHANGELOG.md](CHANGELOG.md). Cite the concept DOI,
> or the version DOI minted for `v1.0.0` once it appears.

> **Status: v1.0.0, the submission release.** The library works end to
> end — VCF reading, gene-name resolution, zygosity, LOH, compound
> heterozygosity, annotation against FungAMR, and reporting — and has been
> run on real sequencing data from public isolates, where it reproduced a
> published LOH finding from raw reads. The version reported in the
> manuscript is tagged `v1.0.0`.
>
> Read [CHANGELOG.md](CHANGELOG.md) for what exists and, in particular, for
> the known limits, and [STRATEGY.md](STRATEGY.md) for what is still missing
> and why it matters. Several are consequences of what a VCF can and cannot
> say, not oversights.

---

## Why

Fungal AMR already has substantial software and database resources. mycoamr is
not the first fungal AMR tool; its proposed contribution is a different
analysis layer that must be evaluated against the relevant alternatives.

| Resource/tool | Input and primary task | Relationship to mycoamr |
|---|---|---|
| [FungAMR](https://arpcard.csu.mcmaster.ca/fungamrhome) | Curated fungal AMR mutation database | Evidence source used by mycoamr, not a substitute for interpreting a sample VCF |
| [ChroQueTas](https://github.com/nmquijada/ChroQueTas) | Genome/proteome screening against FungAMR | Assembly/proteome-only input; read-based comparison is out of scope and documented in `notes/chroqueta-scope.md` |
| [FUNGAR](https://doi.org/10.1186/s12859-026-06636-4) | Short-read screening using translated alignments and FungAMR | Read-level mutation detection; compare only overlapping supported mutation calls |
| [MARDy 2.0](https://academic.oup.com/bioinformatics/article/42/10/btag786/8943593) | Web platform for exploring antifungal-resistance data | Resource exploration and sequence/structure analysis, rather than the same VCF interpretation task |
| mycoamr | Consequence-annotated VCFs, with optional coverage and phase inputs | A Python library, with an R interface to its annotation entry point, for structured variant interpretation, preserving genotype/allele-fraction evidence, provenance, uncertainty, and optional LOH/compound-heterozygosity context |

These systems do not all solve the same task, so a single headline accuracy
comparison would be misleading. Compare mutation detection only on shared
inputs and supported loci, and separately test whether mycoamr's genotype,
phase, evidence-conflict, and LOH outputs improve interpretation against
labelled truth. The current FUNGAR comparison is a four-isolate, locus-level
concordance check (both tools agree on the four evaluable labelled ERG11
rows), not a general performance benchmark; the truth-set ablation is internal.

*Candida albicans* — 68% of FungAMR's entries — **has no known haploid or
homozygous form**. Clinical isolates carry a heterozygous SNP roughly every 267
bases. Calling it as haploid is not a simplification; it is wrong by
construction.

The zygosity state determines opposite phenotypic consequences.
A **heterozygous** ERG251 nonsense variant has been associated with azole
tolerance in clinical bloodstream isolates, while **homozygous** ERG251 loss
of function has been associated with impaired biofilm formation, decreased
virulence and decreased fitness without drug. These opposing consequences
highlight why zygosity must be preserved end-to-end, never silently
collapsed. In a serial cohort context, the direction of association between
zygosity and phenotype is a measurable — not yet proved — relationship.

## What it does

`mycoamr` starts where variant calling ends and stops before clinical
interpretation. It is a layer, not a pipeline. The convenience API annotates
one VCF; LOH scanning and phasing are separate analysis steps and are not
silently implied by this function.

```python
import mycoamr as ma

result = ma.annotate_vcf(
    "isolate_120.vcf",
    species="Candida albicans",
    declared_ploidy=2,
)
result["calls"]        # calls, zygosity, allele fraction and caveats
result["provenance"]   # database release and zygosity thresholds
```

`declared_ploidy` is provenance only; it does not override VCF genotypes or
measured allele fractions. The API does not perform alignment, variant
calling. Set `loh=True` with an optional BED/depth coverage file to add
genome-wide LOH scanning, and `phase=True` to assess compound heterozygosity.
Set `zygosity_posterior=True` and/or `loh_posterior=True` to attach the
beta-binomial `P(AA), P(Aa), P(aa)` (from each variant's retained read
counts, preferring `AD` over reconstructing counts from fraction × depth)
and the coverage-aware HMM `P(LOH)` to every call; their parameters are
recorded in `provenance`. The R API exposes the same options and output
structure.

## What it does not do

No alignment. No variant calling. No clinical interpretation. LOH and phasing
are opt-in, not silently implied.

## Design decisions

Taken from reading the primary sources; see
[`notes/source-findings.md`](notes/source-findings.md).

- **Zygosity is never silently collapsed.** `Zygosity.UNKNOWN` is a real state
  — it is what a haploid-called VCF from a diploid organism gives you — not a
  failure to be rounded away.
- **Tolerance and resistance are distinct.** All 101 isolates in Scott et al.
  (2025) were sensitive by EUCAST MIC, yet varied in supra-MIC growth. A
  boolean `resistant` flag cannot express that.
- **Thresholds are parameters, with citations.** Scott et al. use *two*
  heterozygosity windows in one paper — 0.15–0.85 for calling, 0.25–0.75 for
  counting. Hard-coding either would bake one lab's convention into every
  result.
- **Confidence keeps its sign.** 19,522 of FungAMR's 35,792 rows are `-3`:
  deep mutational scanning showing a mutation does *not* confer resistance.
  A tool that hides the sign misleads about its own coverage.
- **Absence is reportable.** ERG251 — the variant above — has no rows in
  FungAMR at all. "Not in database" must not be silently equivalent to
  "nothing found".

## Scope

**In:** haploid and diploid VCF reading, zygosity-aware interpretation, amino
acid substitution annotation, species-aware gene panels, database matching,
provenance-carrying output.

**Out:** alignment, assembly, variant calling (use MycoSNP-NF or GATK);
building a new resistance database (use FungAMR, MARDy, CanDRes); phenotype or
MIC prediction.

## Validated against real sequencing data

Not only synthetic fixtures. The package has been run end to end on public
SRA data aligned and called with standard tools:

```
bwa mem -> samtools sort -> bcftools mpileup/call -> bcftools csq -> mycoamr
```

On *C. albicans* SC5314 (`SRR1635038`, 25.8x, 85,326 variants):

- allele fraction measured for **100%** of variants from `FORMAT/AD`
- heterozygous density ~1 per 267 bp (approximately 1 per 171 bp in this isolate),
consistent with literature estimates of ~1 per 267 bases for C. albicans
- the NCBI reference calls the echinocandin target **`GSC1`**, not FKS1, and
  calls FCY1 `FCA1`; both resolved, so 22 variants that would otherwise have
  matched nothing were matched
- two ERG11 polymorphisms in this **susceptible** strain matched resistance
  records and were correctly flagged `conflicting_evidence` rather than
  reported as resistance

It also exposed a real bug: the LOH scan had compared the *fraction* of
variant sites that were heterozygous, which cannot work, because a VCF holds
only variant sites and 97.9% of them were heterozygous. An LOH tract is the
*absence* of heterozygous calls. See `notes/source-findings.md` §11.

Reproduce with `examples/make_real_vcf.sh` and `examples/validate_real_vcf.py`.

## Pre-registered cohort analysis

The buffering question — does losing the wild-type copy of a resistance gene
track fluconazole MIC? — is written down in
[`ANALYSIS_PLAN.md`](ANALYSIS_PLAN.md) **before** the cohort finishes. The
plan fixes the endpoints, the 95% genome-coverage rule, the Spearman test with
bootstrap and permutation, the mixed-effects model, and the multiple-testing
correction. `python -m mycoamr.cohort --results <dir>` (repeat `--results` to
combine batches) executes it and records
the plan's SHA-256 in the output, so a later edit cannot pass as the original.

Version 1.1 adds prediction 3's internal control: resistance loci inside LOH
tracts versus chromosome-matched positions in the same genomes
(`mycoamr.cohort.enrichment`). It is one pre-specified one-sided test,
reported separately and **not** part of the BH family.

Validation is separate from analysis and deliberately adversarial:

- `data/truth_set.tsv` labels a susceptible reference, a susceptible
  progenitor and its resistant descendant, a stably resistant pair, and
  the Ford patient-1/14 ERG11 transitions and the Coste 2007 group-A/C
  *ERG11* S405F series (18 evaluable variant labels; 1 further published
  label pending a VCF, Scott *ERG251* W145\*);
  `examples/evaluate_truth_set.py` reports precision/recall with their
  denominators, Wilson intervals and the false positives on the
  negatives. Orthogonal-caller concordance is caller agreement on
  shared sites, not accuracy against these labels.
- `examples/compare_fungar.py` intersects saved FUNGAR v2.0.3 calls with
  mycoamr's on four retained isolates; `examples/compare_fungar_expansion.py`
  extends this to eight isolates from four patients. Both tools call the
  labelled ERG11 K143R and F126L alleles in the truth-set isolates and
  concord at the added ERG11 R467K/V437I loci; this is mutation-presence
  concordance only, because FUNGAR does not output zygosity, allele fraction
  or LOH.
- `data/validation/capability_cases.md` documents what a mutation list,
  FUNGAR or an assembly-based caller cannot express: allele fraction and
  retained wild-type copy, LOH exposure, cis/trans phase, and acquired versus
  shared background. `notes/database-edge-cases.md` records the FungAMR
  decisions for ERG251, promoter, structural/CNV, aneuploidy and paralogue
  ambiguity.
- `examples/orthogonal_validation.py` re-calls one BAM with an orthogonal
  caller (FreeBayes, optionally GATK) and reports genotype concordance,
  rather than trusting one caller.
- `examples/synthetic_calibration.py` plants a known LOH tract and simulates
  reads at known allele fractions and depths, so the detection limits are
  measured rather than assumed.

Read-backed phasing has now been run on the four retained BAMs. It resolved
3 of 7 compound-heterozygous genes in patient 9's progenitor (1002), 2 of 4
in each patient-42 isolate, and none in the resistant 3795; every resolved
pair was cis, so no wild-type copy was lost by phase in these genes. Genes
with a pair beyond the ~300 bp fragment reach stay unresolved and are
reported as such, not guessed. `examples/phase_recovery.py` prints the
before/after table. `data/validation/README.md` lists every artifact and
what it does not show.

## Install

```bash
pip install mycoamr
```

From a clone, for development:

```bash
pip install -e ".[dev]"
pytest

# optional: only the mixed-effects model needs this
pip install -e ".[stats]"
```

No compiler needed: VCF reading is pure Python, so the default install
needs no `pysam` build step. BCF input is available via the optional
`bcf` extra (`pip install mycoamr[bcf]`), which converts BCF to text VCF
for the same parser.

## Use

```bash
mycoamr annotate isolate.vcf --species "Candida albicans"
```

The VCF must already carry protein consequences from SnpEff or VEP; `mycoamr`
interprets calls, it does not make them.

```python
from mycoamr.variants import read_vcf
from mycoamr.databases import fungamr
from mycoamr.annotate import ResistanceIndex, annotate

variants, read_report = read_vcf("isolate.vcf")
records, _ = fungamr.load()                      # fetched and cached, not bundled
index = ResistanceIndex(records, "Candida albicans")
calls, annotation_report = annotate(variants, index)

for call in calls:
    print(call.explain())
```

Other commands: `mycoamr panel`, `mycoamr db`, `mycoamr thresholds`.

With `--loh` (and optionally `--coverage`), the report adds an `LOH EXPOSURE`
section: each resistance call is ranked by how close it sits to the isolate's
own LOH tracts, with the local LOH density and its enrichment over the genome.

```bash
mycoamr annotate isolate.vcf --species "Candida albicans" --loh \
    --coverage isolate.cov.bed
```

The distance is descriptive, not a probability: a tract boundary can be
stable, and the report says so. `--phase` adds cis/trans resolution for
compound heterozygotes. `--zygosity-posterior` and `--loh-posterior`
(or `--bayes-zyg-loh` for both) attach per-call Bayesian posteriors with
their parameters in the JSON provenance.

### Worked example

An isolate carrying *ERG11* Y132F twice — once homozygous, once heterozygous
and recorded under the synonym `Cyp51` — plus a heterozygous *ERG251* nonsense
variant. Abridged from the real output:

```
  [MATCH] ERG11 Y132F  hom_alt  AF=0.99 (FORMAT/AD)
         evidence 1: engineered in same susceptible background, effect confirmed
         ! conflicting_evidence

  [MATCH] ERG11 Y132F  het  AF=0.53 (FORMAT/AD)
         called as Cyp51
         evidence 1: engineered in same susceptible background, effect confirmed
         ! conflicting_evidence
         ! heterozygous_evidence_gap

  [NOVEL] ERG251 W145*  het  AF=0.51 (FORMAT/AD)

  [NOVEL] FKS1 S638P  hom_alt  AF=1.00 (FORMAT/AD)
         ! haploid_genotype_call
```

Four things happened here that a conventional pipeline would not have shown:

1. The second Y132F was **recorded as `Cyp51`** and still matched, because gene
   names are resolved per species. The report says it was `called as Cyp51`
   rather than resolving it silently.
2. The heterozygous match carries **`heterozygous_evidence_gap`**: the matched
   records have no zygosity and came largely from haploid or homozygous
   backgrounds, so they do not establish what the heterozygous state does.
3. **ERG251 is reported at all.** FungAMR has zero *ERG251* rows, so a
   database-driven annotator drops it — and *ERG251* is the gene shown in 2025
   to drive azole tolerance. Genes of interest come from a curated panel, not
   only from the database.
4. **`haploid_genotype_call`** flags that the caller emitted a single allele for
   a diploid. Zygosity was recovered from read depths, but the whole VCF was
   probably produced in haploid mode.

Every report ends with a `WHAT THIS RESULT DOES NOT SHOW` section, generated
from what actually happened in that run.

## R interface

The R package wraps the same Python implementation as the CLI and Python API
through reticulate. **It is a thin interface, not a parallel implementation:**
it exports `annotate_vcf()`, `annotate_calls_df()` (calls as a data frame),
`panel_species()`/`panel_genes()`, `zygosity_presets()` and
`mycoamr_python_version()`, so
R users reach annotation, panels and thresholds without a second
implementation. Anything beyond that — the cohort statistics, the
benchmark harness — is Python-only and is called from R, if at all,
through reticulate directly.

What the R layer does guarantee is agreement: its testthat suite includes a
cross-language parity check that annotates the same VCF through both paths
and compares the results, and CI runs it, so the two cannot drift apart
silently.

From the repository root, install the Python package into the environment R
will use:

```bash
python -m pip install .
```

Then configure R to use that Python and install the local R package:

```r
install.packages("reticulate")
reticulate::use_python("/absolute/path/to/python", required = TRUE)
install.packages("r/mycoamr", repos = NULL, type = "source")

library(mycoamr)
calls <- annotate_vcf(
  "isolate.vcf",
  species = "Candida albicans",
  declared_ploidy = 2,
  phase = TRUE,
  loh = TRUE,
  coverage_path = "isolate.coverage.bed",
  coverage_format = "bed"
)
str(calls)
```

The source package is in [`r/mycoamr`](r/mycoamr).
The shared Python/R golden-output tests run from the same fixture set. The R
package exposes the same optional LOH, coverage and phase analyses as Python.
LOH requires a genome-wide VCF; coverage is recommended to distinguish LOH
from regions without mapped reads. Unphased compound variants remain
unresolved rather than being guessed.

## Licensing

The code is MIT. **The databases are not.** FungAMR is CC BY-NC-ND 4.0 — the
NoDerivatives term means a normalised copy must not be redistributed, so
`mycoamr` fetches it at runtime and transforms in memory rather than bundling
a derived copy. See [`LICENSE`](LICENSE) for the code licence and
[`DATA_LICENSES.md`](DATA_LICENSES.md) for the database terms.

## References

- Bédard et al. 2025, *Nature Microbiology* — FungAMR.
  doi:10.1038/s41564-025-02084-7
- Scott et al. 2026, *Microbial Genomics* 12(2):001659 — serial bloodstream
  isolates, ERG251 tolerance. doi:10.1099/mgen.0.001659. Preprint:
  bioRxiv 2025.10.27.684856 (threshold values were read from the preprint).
- Gador-Whyte et al. 2026, *Microbial Genomics* 12(5):001710 — review of fungal
  resistance databases and bioinformatic tools. doi:10.1099/mgen.0.001710

## Known limits

Explicit scope decisions, stated so they are not discovered by reviewers:

- **R package scope is annotation, cohort and calibration — deliberately
  not full parity.** The R package exports 16 functions (per-variant
  annotation/reporting with posteriors and P(no wild-type copy), cohort
  report/manifest, calibration scorers, panel/threshold helpers, synthetic
  generators and benchmark helpers) against the Python top-level surface
  of 51 names (`mycoamr.__all__`). The LOH atlas is not wrapped because it
  has no Python library API — it exists only as `examples/` scripts — so
  there is nothing to wrap; CLI entry points likewise stay Python-only.
  This boundary is pinned by `tests/test_r_scope_boundary.py`: changing
  it means changing the NAMESPACE, both READMEs and that test together.

- **BCF needs the optional `pysam` extra.** The default parser is pure
  Python (text VCF/VCF.gz); with `pip install mycoamr[bcf]`, `.bcf` paths
  are converted via pysam and read by the same parser (parity-tested).
  Without pysam, a `.bcf` path raises `ImportError` with install and
  `bcftools view` conversion alternatives rather than being misread.
- **One database adapter: FungAMR.** MARDy and CanDRes adapters are
  explicitly deferred in v1 (see `mycoamr.databases`); naming one without a
  local file is an error, never a silent substitution. A local file is
  parsed with the FungAMR schema.
- **No chromosome-level aneuploidy/CNV inference.** Copy number is modelled
  only per site, as states in the extended dosage posterior. There is no
  segmentation of chromosome arms, copy number is not carried into LOH
  scanning or annotation, and species-level aneuploidy records (e.g. for
  *C. neoformans*) are excluded from gene-level matching.
- **Tolerance is not modelled.** `Phenotype.TOLERANCE` exists as vocabulary
  (resistance and tolerance are different phenotypes), but inference emits
  only resistance/sensitivity from FungAMR confidence sign. A heterozygous
  tolerance-driving variant such as ERG251 loss-of-function has no FungAMR
  rows and is reported as novel with that caveat, not as tolerance.
- **Promoter and non-coding variants are recognised, not interpreted.**
  They are never matched to coding records, and promoter insertions are
  not inferred from coding calls; they are reported as not assessed.
- **Phase reaches only as far as the fragment length**, and **an LOH tract
  and a coverage gap are indistinguishable without a coverage track** —
  both are flagged per call rather than resolved by assumption.

## Known missing data

| Item | Why it matters | Recorded in |
|---|---|---|
| DeepVariant orthogonal validation | A third orthogonal caller for genotype concordance; scored on all four batch4 isolates 2026-12-17 (GT agreement 0.860–0.975; `data/validation/comparative_benchmark.md` §C) — now integrated, listed here for provenance | Manuscript draft, Results (orthogonal callers) |
| Scott per-variant SMG execution | The tolerance (SMG) replication primary endpoint; bulk heterozygosity replication is done; per-variant protocol executed 17/17 (primary rho = −0.593, p = 0.0145, but the exposure sits at its numerical floor — median |Δ| = 5.2e-06, hard count unchanged in all 17 — so the signed result cannot address the predicted direction; see `scott_primary_diagnostics.md`); full-cohort wave 64/66 in `results_full/`, two ENA fetch failures outstanding | `data/validation/scott_replication_protocol.md`; `data/validation/scott_buffering_replication.md` |
| 1 published variant label pending a VCF | Would grow the labelled truth subset beyond its current 18 evaluable locus–isolate combinations (Scott *ERG251* W145\*) — scored 2026-12-17 as the isolate-120 truth case (heterozygous, panel-novel), but still outside the 18-combination FungAMR truth subset | Manuscript draft, Discussion; `data/validation/scott_buffering_replication.md` |
| Atlas expansion partitions C/D/E | Frozen manifest (2,037 eligible runs in 97 further studies); calling complete and merged 2026-12-18 at 94 logged / 88 usable runs (1,401 recurrent windows, descriptive only) in `data/atlas_expansion_merged/` | `ROADMAP.md` §8 |

The 90-run A/B atlas itself is **complete**: 90 logged runs, 81 usable
at ≥90% genome coverage (partition A 42/45, partition B 39/45), merged
in `data/atlas_merged/` with the frozen held-out A/B analysis in
`data/validation/atlas_holdout_ab.md`.
