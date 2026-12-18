# Changelog

Notable changes to `mycoamr`. Dates in entries are the date of the change.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project follows [Semantic Versioning](https://semver.org/) from
its first release.

## [Unreleased]

### Added

- Packaging and API surface (2026-12-18): the package now ships a
  `py.typed` marker, so the annotations it already carried are visible
  to downstream type checkers instead of being erased to `Any` (PEP
  561); verified by installing the built wheel into a clean
  environment and type-checking a consumer, which now resolves
  `annotate_vcf -> dict[str, Any]`, `get_panel -> Panel | None` and
  `cohort.analyse -> SampleAnalysis`, and rejects a wrong argument
  type. `mypy` runs in `strict` mode (48 findings fixed: generic
  `list`/`dict`/`tuple` parameters given arguments, untyped helpers
  annotated, five stale `type: ignore` comments removed). The top
  level exports 40 names instead of 10: the nine subpackages are now
  bound, so `import mycoamr` alone reaches `mycoamr.cohort.analyse`
  (previously `AttributeError`), alongside the headline entry points
  (`read_vcf`, `get_panel`, `get_preset`, `p_no_wild_type_copy`),
  their types, and the posterior defaults. Names that collide across
  subpackages (`analyse`, `compare`, `Call`) are deliberately not
  flattened. `pandas`/`statsmodels` stay lazily imported.
- Derived-state comparative benchmark (2026-12-16):
  `mycoamr.benchmark.comparative` scores presence-only, hard-threshold,
  posterior-MAP and `P(no wild-type copy)` classifiers on the derived
  state compared tools can represent — whether any wild-type copy
  remains — against synthetic truth (single sites and het–het
  cis/trans pairs; `examples/comparative_benchmark.py`,
  `data/validation/comparative_benchmark.{md,json}`). Presence-only is
  at chance on carried Aa/aa sites, hard thresholds miss 9–17% of
  hom-alt sites and score 0.000 on trans pairs, phase-resolved
  `P(no WT)` scores 0.992 on those pairs; unresolved phase scores at
  the prior ceiling for every classifier and is reported as such.
  Panels also resolve the FUNGAR expansion loci by zygosity (9
  resistance-matched shared calls: 4 het, 5 hom-alt), score the
  completed DeepVariant smoke isolate (SRR1544616 PASS sites: GT
  agreement 0.930, posterior-vs-bcftools-GT ECE 0.006), and restate
  the truth-set ablation with denominators.
- Combined Ford + McTaggart v1.6 cohort run (2026-12-16):
  `data/validation/cohort_combined_v16.{md,json}` (46/46 isolates,
  12 series). Combined primary ρ = 0.053, p = 0.873 (PA0188 Δhard −1
  at 512× MIC rise, Δexpected +0.102; PA2062 Δhard 0 at 128×) —
  reported as the pre-registered estimate, not a rescue; excluding
  the low-coverage McTaggart series reproduces the Ford-only primary.

- BCF input via optional pysam extra (2026-12-16): `pip install
  mycoamr[bcf]` enables `.bcf` paths in `read_vcf`/`annotate_vcf` by
  converting BCF to text VCF through pysam and parsing it with the
  existing pure-Python parser (parity by construction). Without pysam,
  `.bcf` raises `ImportError` with install and `bcftools view`
  alternatives. Verified identical calls on a 105,837-variant real
  file converted VCF$\to$BCF$\to$mycoamr; core install stays
  compiler-free.

### Fixed

- **Found, deliberately NOT fixed — endpoint-affecting.**
  `zygosity.transitions.compare` reads `getattr(report, "compound", ())`
  from a `PhaseReport` whose attribute is `compound_genes`, so the
  fallback always wins and the inner `phase_for` always returns `None`.
  Every caller therefore evaluates `_buffered` with `phase=None`, which
  scores a heterozygote as buffered whatever its phase; the trans branch
  of `Transition.mechanism` is unreachable from a phase report. The
  defensive `getattr` is what hid it, and strict typing surfaced it.
  It is left unfixed on purpose: correcting the name changes
  `buffer_losses`, the pre-registered cohort primary endpoint, because
  an UNRESOLVED compound het gives `wild_type_copy_remains=None` and so
  moves `buffered_before` from `True` to `None`, reclassifying a
  transition from LOST to NOT_COMPARABLE. The Ford/McTaggart inputs hold
  178 unresolved compound-het genes against 7 cis and 0 trans
  (`data/validation/trans_search.json`), so the correction can only act
  through the unresolved path — the trans path the buffering thesis is
  about is empty in this data either way. To be fixed as a recorded
  analysis deviation with the endpoint recomputed, not as a cleanup.
  Rationale is pinned in a comment at the call site.
- Manuscript `[PENDING]` wording for DeepVariant now reflects the
  completed smoke isolate (PASS-only scoring; RefCall/NoCall rows are
  not hom-ref sites) and the truth-set pending-label count (DSY348
  scored; Scott ERG251 W145\* remains pending a VCF).

## [0.1.0] - 2026-12-16

First release, archived on Zenodo from the `v0.1.0` tag. There is no
PyPI release yet, and the API should be treated as unstable
(pre-release). Validation was still running at release: the
DeepVariant batch4, matched-substitution, Scott serial and atlas
expansion Kaggle kernels had not finished, so their results are not
in this archive and will follow in later software/dataset versions.

### Added

- GC/gene-density/mappability-matched atlas negative controls
  (2026-12-15): `examples/atlas_negative_controls.py` gains opt-in
  `--gc-matched --fasta data/reference/calb.fa` sensitivities —
  reference-derived window features (GC fraction, GFF gene count,
  singleton-20-mer mappability proxy), a covariate-stratified
  Control 1 label permutation, a 5-window spatial block permutation
  for window non-independence, and covariate-tiered Control 2 donor
  matching with exact window length. On partition A at B=10,000
  (`data/validation/atlas_negative_controls_A10k_stratified_gc_matched.*`,
  protocol amendment 2026-12-15; frozen primary and quartile results
  reproduced identically): covariate-matched and block null means
  1254.6 and 1222.4 vs 814 observed (two-sided p = 0.0002 each), and
  panel enrichment still unsupported under GC matching (one-sided
  p = 0.67, Holm 1.0; 18/19 panel windows fully covariate-matched).
  The manuscript draft now reports the coverage-quartile and matched
  sensitivities and the residual limits (aligner mappability, tracts
  longer than one block, local coverage correlation).
- Expanded variant truth set (2026-12-15):
  `examples/build_variant_truth_expansion.py` appends 14 variant labels
  to `data/truth_set.tsv` (8 evaluable Ford ERG11 labels for patients
  42/1/14; 6 pending Coste et al. 2007 ERG11 labels with no VCF yet).
  Evaluable variant labels rise from 6 (2/0/0/4) to 14 (7/0/1/6;
  precision CI 0.65–1.00 on n=7, recall 0.875 CI 0.53–0.98 on n=8) in
  `data/validation/truth_report_expanded.{md,json}`. Truth reports now
  state precision/recall denominators with a small-n caution, and
  orthogonal concordance is labelled caller agreement, not accuracy,
  in the report renderer, manuscript, ROADMAP and validation README.
- Manuscript final 90-run numbers and 10,000-permutation negative
  controls (2026-12-15): `manuscript/bioinformatics_draft.md` now
  reports the merged 90-run atlas (81 usable, 115,103 rows, 1,432
  recurrent windows), the frozen A/B held-out replication (590/814,
  72.5%), and the v1.3 probabilistic sensitivity (rho 0.596), with
  pilot/interim language removed; figures regenerated. The atlas
  negative controls gain a B=10,000 sensitivity on partition A
  (`atlas_negative_controls_A10k.*`: Control 1 two-sided p=0.0002;
  Control 2 p=0.5396, Holm 1.0) and coverage-quartile stratification
  (`atlas_negative_controls_A10k_stratified.*`, `--stratify-coverage-
  quartiles` in `examples/atlas_negative_controls.py`); the frozen
  B=1,000 primary is unchanged.
- Atlas expansion partitions C/D frozen and kernel C launched
  (2026-12-15, before any expansion outcome): 90 further studies
  drawn with seed 20261216 under the recorded rule (2,037 eligible
  runs in 97 remaining studies; smallest run per study) in
  `data/validation/atlas_expansion_manifest.tsv`, with the rule
  written into `data/validation/ANALYSIS_DEVIATIONS.md` first.
  Kaggle kernels `kaggle/loh_atlas_c` (pushed, running) and
  `kaggle/loh_atlas_d` (notebook ready) use the identical pipeline;
  D's push waits on Kaggle's five-session batch CPU limit.
- Complete 90-run LOH atlas (2026-12-15): the
  Kaggle atlas continuation kernels completed; outputs are integrated as
  `data/atlas_a2/` (5 runs) and `data/atlas_b2/` (15 runs), exactly the
  frozen-manifest gaps of the original A/B sessions, giving 45/45 runs per
  partition. `examples/merge_atlas.py` now builds `data/atlas_merged/`
  (90 logged, 81 usable at the 90% gate, 115,103 window rows, 1,432
  recurrent windows), and the frozen held-out analysis
  (`data/validation/atlas_holdout_ab.{md,json}`) replicates 590 of 814
  A-discovery candidates in B (72.5%); the A-partition negative controls
  were re-run unchanged (`atlas_negative_controls_A.*`).
  `examples/run_atlas_continuation.py --missing-only` now counts
  `atlas_a2`/`atlas_b2` so integrated runs are not re-run locally.
- Measured het-step trans prior for unresolved buffering partners
  (2026-12-15, v1.3 sensitivity; ANALYSIS_PLAN.md v1.3, timing
  disclosed there): unresolved same-gene partners no longer ride on
  the flat 0.5 of v1.2 when het-site steps can be counted from the
  isolate's own het sites. `p_trans_unresolved_at` now prices the
  reference-matching block-switch model measured genome-wide by
  read-backed phasing in the four BAM-retained isolates
  (`examples/measure_trans_prior.py`, counts in
  `data/validation/trans_prior/`): step-only same-gene fit
  q = 0.0271 per het-site step over 46,641 resolved pairs (genome-wide
  q = 0.0375 over 872,382), shipped as `DEFAULT_TRANS_SWITCH_Q` with
  the 0.5 asymptote retained at large separation and the per-bp block
  off (weak within the ≤600 bp short-read reach). Flat 0.5 is recovered
  explicitly with `trans_q=None` (CLI `--no-buffering-trans-model`) or
  when no het positions are supplied. `examples/calibrate_buffering_priors.py`
  now loads the trans_prior JSONs (`--trans-prior-dir`) and
  `data/validation/buffering_calibration.{md,json}` are regenerated
  with the pooled fits (and flat-vs-measured sensitivity on real
  panel sites: median |ΔP(no WT)| 0.217, n = 590). The regenerated
  cohort sensitivity is v1.3 (rho 0.596 vs 0.590 flat; series 15
  Δexpected 1.287 vs −0.249); the pre-registered hard primary count is
  unchanged.
- Long-read validation status update (2026-12-15):
  `docs/LONGREAD_VALIDATION_PLAN.md` now records that
  `examples/measure_trans_prior.py` works on any BAM (short- or
  long-read) and has been run on the four short-read isolates, while
  the ONT/SC5314 execution itself is still pending (minimap2 not yet
  in the environment, reads not yet downloaded).
- All-timepoints sensitivity for the Ford cohort (2026-12-15, post hoc,
  not pre-registered): Δunbuffered vs Δlog2 MIC over every consecutive
  pair in MIC-rank order, reported as
  `sensitivity.consecutive_pairs` in the cohort report, so the 17
  intermediate isolates the baseline→endpoint primary discards enter
  (27 pairs, 10 patients). Inference is cluster-aware —
  patient-cluster bootstrap CI and within-patient permutation in
  `mycoamr.cohort.stats` (`cluster_bootstrap`,
  `within_cluster_permutation`) — because pairs within a patient are
  correlated. Mixed-model rows now include every isolate with a
  numeric MIC and VCF (same 37 in Ford). Primary, secondary BH family
  and thresholds unchanged; see ANALYSIS_PLAN.md (2026-12-15 addendum).
- Supplementary directional evidence for the Ford primary endpoint
  (2026-12-15, post hoc): `bootstrap_directional` in
  `mycoamr.cohort.stats` (bootstrap P*(rho* > 0) over valid resamples,
  from the same resamples as the primary CI), carried as
  `supplementary_directional` in the cohort report — alongside a BCa
  interval (`bootstrap_bca_ci`) — and combined with the existing
  80%-power MDE framing (mean sample rho ≈ 0.75 at n = 10), a refined
  100,000-resample run, and leave-one-series-out stability by
  `examples/cohort_directional_evidence.py`
  (`data/validation/cohort_directional_evidence.{md,json}`). The
  pre-registered two-sided primary test is unchanged; the proportion
  is labelled descriptive — not a posterior probability and not a
  one-sided p-value (see the 2026-12-15 entry in ANALYSIS_PLAN.md).
- Validation expansion (2026-12-15): Ford et al. LOH-map chromosome-presence
  truth labels (`loh_chr3`/`loh_chr5` isolate metrics in
  `mycoamr.benchmark.truth`, positives-only, 34 labels;
  `examples/build_ford_loh_truth.py`), the Scott et al. 2026 cohort
  manifest and bulk replication (`data/scott2026_cohort.tsv`,
  `examples/build_scott2026_manifest.py`, `examples/scott_bulk_replication.py`)
  with a pre-registered per-variant SMG protocol
  (`data/validation/scott_replication_protocol.md`), a FUNGAR benchmark
  protocol and report (`data/validation/fungar_benchmark_protocol.md`,
  `examples/fungar_benchmark_report.py`), a natural-trans search across
  all local VCFs (`examples/search_trans_cases.py`; 43 isolates, 0 trans),
  panel-interval support in `examples/orthogonal_validation.py`
  (`--intervals`) with `examples/make_panel_intervals.py`, and a local
  resumable atlas continuation runner (`examples/run_atlas_continuation.py`)
  replicating the Kaggle kernels' pipeline exactly. Priority language
  ("first" claims) removed from STRATEGY.md and the draft specification;
  contributions are stated in bounded form throughout.
- `mycoamr.zygosity.buffering` — the joint quantity the buffering thesis
  needs: per-variant **P(no wild-type copy remains)**, combining the
  beta-binomial genotype posterior, the LOH HMM posterior as a genotype
  prior (a duplicated haplotype turns a heterozygous site AA or aa), and
  phase with same-gene partners (in trans removes the last copy; unresolved
  phase contributes a stated 0.5 trans prior). It is deliberately *not* a
  product of the three ingredients: a confident hom-alt call is unbuffered
  at P(LOH)=0, and deep heterozygous counts are not overridden by a tract
  prior. Carried on every call as `p_no_wild_type_copy` when buffering is
  requested (`annotate(..., buffering=True)`, `annotate_vcf(...,
  buffering=True)`, CLI `--buffering`), with its two assumptions in
  provenance; summed per isolate it is the expected unbuffered count
  reported as a labelled sensitivity beside the pre-registered hard count
  (ANALYSIS_PLAN.md v1.2).
- Extended dosage posterior in `mycoamr.zygosity.posterior` —
  `posterior_from_counts_extended`, `posterior_from_multiallelic_counts`,
  `dosage_states`, `DosageState`/`DosagePosterior` and
  `dosage_posterior_for_variant`. The three-state posterior was
  conditional on diploid biallelic genotypes, so a ~10% minor-population
  site read as confident hom-ref and a triploid 1/3 site as confident
  het. The extended model adds copy-number dosage states (1/3, 2/3,
  quarters; haploid via `copy_numbers=(1,)`, where no het state exists),
  subclonal minor-alt/minor-ref fraction states, and a
  Dirichlet-multinomial over full per-allele count vectors for
  multiallelic sites instead of summed alt depths. States sharing an
  expected fraction across copy numbers are merged rather than split by
  prior. The legacy three-state default (and its calibration) is
  unchanged and reproducible from the extended API with
  `copy_numbers=(2,)`, `include_subclonal=False`, legacy priors.
- `examples/bayes_zyg_loh.py --dosage` — emits the extended posterior
  in `ZYG_PROB` (copy numbers from `--ploidy`/`--copy-numbers`,
  `--no-subclonal` to drop the fraction states). Legacy mode no longer
  sums alt depths at multiallelic sites (`ZYG_PROB=.` there) and emits
  `.` for haploid samples instead of a diploid posterior.
- `examples/phase_recovery.py` — scores a read-backed phased VCF gene by
  gene against its unphased input: which compound-heterozygous genes became
  cis, which stayed unresolved because one pair lies beyond the fragment
  reach, and how many genotypes were phased. Run on the four retained Ford
  BAMs it resolved 3 of 7 compound genes in patient 9's progenitor, 2 of 4
  in each patient-42 isolate, and none in the resistant 3795; every resolved
  pair was cis, so no wild-type copy was lost by phase in these genes.
- `ANALYSIS_PLAN.md` — a pre-registration for the Ford 2015 cohort analysis,
  committed before the cohort results existed. It fixes the endpoints, the
  95% coverage exclusion, the statistical tests and the sensitivity analyses,
  and its SHA-256 is written into every report.
- `mycoamr.cohort` — series endpoints under a mechanical tie rule, the
  coverage gate for genome-wide LOH, Spearman with bootstrap and permutation,
  Benjamini-Hochberg correction, and an optional mixed-effects model.
  `python -m mycoamr.cohort` writes Markdown and JSON, accepts several
  `--results` directories so batches combine, and names missing VCFs rather
  than imputing them.
- `mycoamr.cohort.enrichment` — prediction 3's internal control: whether
  resistance loci fall in LOH more often than chromosome-matched random
  positions in the same genomes, with a one-sided permutation test. The
  v1.1 extension in `ANALYSIS_PLAN.md` records it before fixed-pipeline
  results; it is reported separately and is not part of the BH family.
- `mycoamr.benchmark` — truth-set scoring, caller concordance, and synthetic
  read/LOH simulation. The truth set includes susceptible negatives, and a
  resistance match whose database records conflict on direction is not
  counted as asserted resistance; a heterozygous-evidence gap is reported
  but does not erase an otherwise asserted call.
- `examples/evaluate_truth_set.py`, `examples/orthogonal_validation.py` and
  `examples/synthetic_calibration.py` expose those checks as runnable steps.
- The cohort notebook keeps BAMs for four truth-set isolates (`KEEP_BAMS`),
  so read-backed phasing and orthogonal calling can be run on them.
- `kaggle/repair/` — a standalone kernel for the five batch-1 isolates whose
  ENA downloads failed, so the cohort reaches its full 42 isolates without
  re-running the twelve that already succeeded. Its output combines with
  batch 1 in `python -m mycoamr.cohort`.
- `kaggle/repair2/` — the four isolates still missing after that run (one
  from each batch). It re-downloads a mate whose gzip check fails instead of
  failing the isolate, and keeps `SRR1542425`'s BAM for the patient-9
  comparison and orthogonal calling. Recovering these restores the patient 9
  and patient 30 series.
- `mycoamr.variants.coverage` — covered regions from `samtools depth`,
  `mosdepth` or BED output, so an LOH candidate holding no variants can be
  told apart from a region no read mapped to. On real data this was better
  than a third of all candidates. `detect_format` tells the two input
  formats apart; `--coverage` and `--coverage-format` expose it on the CLI.
- `mycoamr.zygosity.phase` — cis/trans resolution for compound
  heterozygotes, reporting whether any wild-type copy remains. The library
  consumes phase and never invents it: with unphased input it says so.
- `mycoamr.zygosity.loh` — loss-of-heterozygosity scanning by window, with
  explicit refusals for a haploid species, too few windows, or a genome-wide
  heterozygosity rate too low to be informative.
- `mycoamr.zygosity.hmm` — a coverage-aware hidden Markov model over the
  same windows. It separates a zero-count window that was sequenced from one
  that was not, which the counting scan cannot do from a VCF alone, and
  reports model-averaged LOH bp with an expected false-call length or an
  explicit refusal. Reported in the cohort analysis as a labelled,
  non-pre-registered sensitivity.
- `mycoamr.zygosity.proximity` — LOH proximity scoring. For each resistance
  call it reports whether the locus is inside a tract, the distance to the
  nearest tract edge on the same chromosome, the local LOH density and its
  fold enrichment over the genome. `--loh` reports expose this as an
  `LOH EXPOSURE` section (JSON: `loh_exposure`); the text states plainly
  that the order is descriptive and not a probability of unbuffering.
- Disjunctive gene tokens (`Fks1 or Fks2`) are indexed under every candidate
  gene and flagged, recovering a confidence-8 record that was reachable
  under neither name. Chromosome-level aneuploidy rows are counted and kept
  out of the gene index.
- `BCSQ` parsing, so `bcftools csq` output is readable alongside SnpEff
  `ANN` and VEP `CSQ`. `bcftools csq` is haplotype-aware, which suits an
  obligate heterozygote.
- Panels for *C. auris* and *N. glabratus*, bringing the total to four.
  *C. albicans* is the only diploid among them.
- CGD identifier mapping, including `orf19`/`Assembly 22` systematic names.

### Fixed

- Scott serial Kaggle kernels (`kaggle/scott_call_{1,2,3}`, re-pushed at
  v5 on 2026-12-15): their v4 runs died on the first run of each batch --
  ENA's FASTQ host refused connections (`curl rc=7`, leaving truncated
  files) and the cap step used `set -o pipefail` under `/bin/sh`, which
  dash rejects. Pipelines now run under bash explicitly; the
  `gunzip | head` cap keeps pipefail off (head SIGPIPEs gunzip) and
  instead validates `gzip -t` plus an exact expected line count; ENA
  resolution retries the portal API with deterministic-path fallback;
  downloads are gzip-validated `.part` retries; and failures are isolated
  per run (`scott_failures.tsv`) with resume-skip for completed runs.
- DeepVariant batch4 orthogonal-calling kernel
  (`kaggle/deepvariant_batch4`, re-pushed at v9 on 2026-12-15): the
  previous version resolved FASTQs through a single unretried portal-API
  call that returned no URLs, then died on `files[0]`; it also
  re-indexed the read-only dataset reference on every run. It now uses
  the same hardened ENA fetch as the Scott kernels (portal retries,
  deterministic-path fallback, gzip-validated `.part` downloads), copies
  and indexes the reference once, isolates failures per run
  (`deepvariant_failures.tsv`), skips completed calls, and deletes
  FASTQs/BAMs per isolate to stay within the working-disk cap.
- `examples/release_readiness.py` now reports against the merged 90-run
  atlas (`data/atlas_merged/`, 81 coverage-qualified runs) and the frozen
  A/B held-out result instead of the superseded 45-run pilot files.
- `examples/readbacked_phase.py` completed every phasing measurement and
  then crashed while writing its output: the cohort VCFs are bgzipped, and
  the rewrite opened the input as text. It now decompresses by suffix, so a
  gzipped input produces the phased VCF instead of a traceback and an empty
  file. This is why the four retained BAMs had never produced phase.
- The LOH statistic could never fire on a real VCF. It compared the
  *fraction* of variant sites in a window that were heterozygous, but a VCF
  holds only variant sites, so on a real *C. albicans* sample 97.9% of them
  were heterozygous and the figure sat at 1.0 almost everywhere. It also
  built windows from the variants present, so the variant-free windows that
  a tract actually produces were never constructed. All seven tests passed
  against the bug, because the fixture seeded its tract with homozygous
  calls — the same misconception the code held.
- A chromosome's final, short window could never be marked covered, because
  it was judged against the full window size.
- The LOH HMM crashed with `IndexError` when a `##contig` line declared a
  zero-length contig: an empty window list was still iterated. Zero-length
  contigs are now skipped, with a test.
- The Kaggle cohort pipeline capped reads by taking the first 7M pairs with
  `gunzip | head`. Part of the ENA FASTQs are coordinate-sorted, BAM-derived
  files, so that kept a genomic prefix rather than a sample: 14 of 38
  isolates fell below the 95% coverage gate, with gaps that always began at
  position 0 of Chr7 and ChrR. The pipeline now counts the pairs and keeps a
  uniform ~7M-pair sample across the whole file, using the same Park-Miller
  stream for both mates, and retries corrupt ENA payloads. On SRR1544598
  this moved coverage from 78.3% to 99.80% of bases at >=10x. All cohort
  VCFs need the rerun; the repair kernels are superseded.
- The Kaggle cohort notebook looked for the reference dataset only at the old
  `/kaggle/input/<slug>` mount. Kaggle moved mounts to
  `/kaggle/input/datasets/<owner>/<slug>`, so the lookup silently fell back
  to an NCBI URL that was briefly returning 404. The notebook now checks both
  layouts and prints which path supplied the reference.
- Coverage format detection was unsound as first written: a depth file
  covering the start of a contig reads `chr1 1 30`, and 30 > 1, so it looked
  exactly like a BED interval.
- The phasing example dropped data. Both mates of a pair carry one read
  name, so `dict(zip(names, calls))` kept whichever mate came last, silently
  accepting a disagreement between them.
- Example scripts hardcoded paths from the session that produced them and
  could not run anywhere else.

### Known limits

Stated plainly, because a tool that hides these is worse than one that does
not exist:

- From a VCF alone, an LOH tract and a coverage gap are indistinguishable.
  Supply `--coverage` to resolve it; without it, candidates are reported as
  `coverage_uncertain`.
- Read-backed phasing reaches only as far as the fragment length. Pairs
  further apart than the library's 90th-percentile insert size cannot be
  phased from short reads at all.
- Aneuploidy and copy number are modelled only at the level of a single
  site's read counts (the extended dosage posterior). Copy number is not
  inferred per chromosome or carried into LOH scanning or annotation;
  for *C. neoformans* the species-level aneuploidy records in FungAMR
  are still excluded from gene-level matching.
- Tolerance, as distinct from resistance, is not modelled.
- Promoter and non-coding variants are recognised but not interpreted; see
  `notes/source-findings.md`.
- BCF input is not supported (pure-Python text VCF/VCF.gz parser); a `.bcf`
  path is refused with the `bcftools view` conversion command.
- Only the FungAMR database adapter is implemented. MARDy/CanDRes adapters
  are explicitly deferred; `annotate_vcf(database_name=...)` without a
  local file refuses unknown names instead of loading FungAMR under them.
- Buffering priors are calibrated, with bounds, in
  `data/validation/buffering_calibration.md`: residual-het default 0.02
  vs pooled density-ratio estimate 0.074 (negligible sensitivity on real
  panel variants); unresolved trans now uses the measured het-step
  model (q = 0.0271/step, same-gene fit over 46,641 resolved pairs,
  0.5 flat asymptote at large separation; flat recovery via
  `trans_q=None`) instead of the flat 0.5 alone, against the resolved
  short-range panel bound 0/53 (Wilson [0, 0.068]). The measured-vs-flat
  difference is load-bearing for het-het pairs (median |ΔP(no WT)|
  0.217 on partnered panel sites) and caveated per estimate; the fit
  covers only the ≤600 bp / ≤8-step short-read reach, with long-read
  execution still pending (`docs/LONGREAD_VALIDATION_PLAN.md`).
