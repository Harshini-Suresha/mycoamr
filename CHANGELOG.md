# Changelog

Notable changes to `mycoamr`. Dates in entries are the date of the change.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project follows [Semantic Versioning](https://semver.org/) from
its first release.

## [Unreleased]

## [1.1.0] - 2026-12-28

The validation release: the version archived alongside the manuscript. It
carries the registered endpoints scored since 1.0.0 (v1.36 positive, v1.37
negative, v1.39 positive, v1.40 registered and unrun) together with the data
and scorers behind them, which 1.0.0 predates by 318 commits.

### Added

- Version strings are now checked for agreement
  (`tests/test_version_strings_agree.py`, 2026-12-28). The R package sat at
  0.1.0 through the whole of the 1.0.0 release while Python said 1.0.0,
  because nothing compared them. Brought to 1.1.0 with the rest.

- `P(no wild-type copy)` can now be computed at a locus whose copy number is
  not two (2026-12-25). `posterior_from_counts_extended` already produced a
  dosage posterior over arbitrary copy number, but it could not be handed to
  `p_no_wild_type_copy`, which called `as_tuple()` on a three-state posterior;
  both routes raised `AttributeError`, so the quantity the library is named
  for was unreachable on an amplified locus. `p_no_wild_type_copy` now accepts
  a `DosagePosterior`, and `BufferingEstimate` carries it as `dosage`.
  The dosage API (`posterior_from_counts_extended`, `DosagePosterior`,
  `DosageState`, `dosage_states`) is exported from the top level, and R gains
  `dosage_p_no_wild_type_copy` (17 exports).

  On an isolate with *ERG11* at about eight copies and 52 reference against
  766 alternate reads, the three-state reading reports P(no wild-type copy)
  = 1.0 -- it must treat all 52 reference reads as error -- where the dosage
  reading reports about 0.09, keeping the one copy that is not mutant. At
  `copy_numbers=(2,)` with the three-state priors the two agree to 1e-12, so
  this is a generalisation and not a second model.

  Calibrated after wiring, which qualified the capability rather than
  confirming it (`examples/calibrate_supplied_copy_number.py`, 2,000 reps per
  cell). Supplying copy number instead of inferring it recovers the exact
  dosage label at four copies (0.818-0.857 overdispersed against 0.434
  inferred) but not at eight (0.564 at depth 400, against 0.990
  well-specified: a dispersion limit more reads do not fix). The binary is
  asymmetric: a retained wild-type copy is called at 0.995-1.000, while the
  all-mutant state -- the unbuffered call -- reaches only 0.771 to 0.869 at
  eight copies and dips non-monotonically with depth. The error is in the
  cautious direction, but `P(no wild-type copy)` should be read above four
  copies as evidence a wild-type copy remains and not as evidence none does.

  The copy number this depends on is itself an estimate, so its error was
  measured too (`examples/calibrate_copy_number_error.py`): the two error
  directions move opposite each other, and underestimating is the dangerous
  one. At a true four copies read as two, a locus with one wild-type copy left
  is called unbuffered in 0.210 of cases at depth 400 against 0.188 at depth
  50 -- it rises, because more reads make a misspecified posterior more
  confident in the wrong state. Overestimating instead raises misses (0.405
  worst cell) and drops false unbuffered calls to 0.002 or below.

  That asymmetry suggested rounding an ambiguous ratio up, which was then
  tested under a multiplicative error on the depth ratio
  (`examples/calibrate_copy_number_distribution.py`) and **withdrawn**: it
  moves the dangerous error by under 0.002 with every 95% interval crossing
  zero, since a multiplicative error rarely lands at the midpoint where the
  rule fires, and a blanket ceiling is measurably worse -- misses up 0.009 to
  0.011, intervals excluding zero, and the chance of supplying the right copy
  number halved. Round to nearest; the residual is a limit to state, not one
  to tune away. The reassuring part is that realistic uncertainty degrades the
  behaviour mildly rather than sharply: 0.019 to 0.025 at the adjacent state
  against 0.009 to 0.031 at exact specification.

  Partner variants clear only the mass with exactly one wild-type copy
  remaining: a partner occupies one copy and cannot clear the three wild-type
  copies of a `1/4` state. Subclonal mass describes a population mixture
  rather than a copy count and is excluded with a caveat. The LOH update
  describes one haplotype replacing another in a diploid, not tandem
  amplification, and is not applied above two copies; `p_loh` is recorded and
  a caveat says it did not re-weight.

### Fixed

- `data/gong2023/calling/out/*.coverage.tsv` was being swallowed by the
  blanket `*.tsv` ignore, so the coverage tables backing the registered
  chromosome-5 covariate were untracked while the VCFs beside them were not
  (2026-12-25).
- The README's count of the Python top-level surface said 40 names where
  `__all__` held 47 before this change and 51 after (2026-12-25).

## [1.0.0] - 2026-12-21

The submission release: the version reported in the manuscript.
Everything below under 1.0.0 was previously listed as Unreleased.


### Added

- R interface widened from 6 to 16 exports (2026-12-19): the package
  reached only per-variant annotation, so the cohort layer that computes
  the registered endpoints, and the calibration machinery, were Python-only.
  Added `cohort_report` (the same analysis as `python -m mycoamr.cohort`,
  returning the report structure the JSON records, plan SHA-256 included),
  `cohort_load_manifest`, `calibration_scores` (Brier, log loss, expected
  calibration error), `reliability_table`, `zygosity_posterior_from_counts`
  (the per-site beta-binomial primitive, for counts that never came from a
  VCF), `benchmark_scenarios`, `simulate_zygosity_counts`,
  `synthetic_calibration_grid`, `simulate_loh_vcf` and `wilson_interval`.
  A calibration claim can now be reproduced end to end from R: simulate
  counts with known truth, score them, check the metrics, without touching
  Python directly. Each export validates its arguments in R before anything
  crosses into Python, and is documented by a hand-written `.Rd`
  (`roxygen2` is not a build dependency). Verified beyond unit tests by
  running the real Ford cohort through `cohort_report`, which returns
  primary rho 0.4637248, matching the committed Python value
  0.46372475716366934. The R suite goes 45 → 121 tests and `R CMD check`
  on the built tarball is Status: OK. What stays Python-only stays so
  deliberately: the command-line pipelines, which have no meaning as R
  calls, and the LOH atlas, which has no Python library API either, living
  only in `examples/`.
- A cross-sectional replication cohort was found after all, in another
  species (2026-12-19), registered as plan v1.13 and correcting v1.10.
  v1.10 recorded the cross-sectional endpoint as having no public
  replication; its sweep searched *C. albicans* only, studies of >=40
  isolates only, and archive metadata rather than supplementary tables,
  where per-isolate MICs live. The conclusion should have been "none in
  *C. albicans* at this size, by these means", and the sweep's docstring now
  says so. Widening the species found Keighley et al., J Fungi 2022;8:896,
  BioProject PRJNA865384: 83 *C. tropicalis* bloodstream isolates with
  per-isolate MICs, real spread (66 susceptible, 6 dose-dependent, 11
  resistant) and a cross-sectional frame -- every isolate the first
  recovered from its patient, which is what the Ford serial cohort cannot
  supply. All 83 runs carry public FASTQ and 77 sample aliases carry the
  paper's own isolate identifiers, so its MIC table joins to the reads
  directly; both were verified against the ENA portal rather than assumed,
  because the paper's Data Availability statement directs readers to the
  corresponding author. `examples/cross_sectional_candidate_ctropicalis.py
  --check` re-derives all of it. Two requirements are registered as
  blocking: mycoamr has no *C. tropicalis* panel, and the collection is
  partly enriched for resistance, so the primary is pre-specified on its
  50-isolate national-survey subset. The *C. parapsilosis* collections found
  alongside it (PRJNA997443, 51 isolates; a 43-isolate Kuwait set) are set
  aside on heterozygosity, not availability: 0.16-0.95 heterozygous variants
  per kb against 2-6 in *C. tropicalis* and 3.2-9.9 in *C. albicans*, too
  homozygous for a buffered fraction to vary. Nothing has been run: no read
  downloaded, no variant called, no endpoint computed. This is a cohort and
  a registered plan, not a replication.
- Repeat-aware null for the LOH concentration result (2026-12-19),
  registered as plan v1.12. The v1.11 promotion left one control
  outstanding: the unique-20-mer mappability covariate correlates with
  repeat content, so matching on it may partially condition on the cause.
  The control now matches on the reference GFF's curated repeat annotation
  instead of the proxy -- merged `repeat_region`, `long_terminal_repeat`,
  `mobile_genetic_element` and `centromere` features, 141 intervals over
  233,845 bp, the annotation carrying the MRS that Todd et al. report as a
  recombination hotspot. The caution was correct and is now quantified:
  distance to the nearest annotated repeat correlates with the k-mer proxy
  at Spearman rho 0.299, and windows overlapping a repeat average 0.8955
  unique 20-mers against 0.9845 outside -- real signal, but about 9% of
  shared rank variance, which is what makes the annotation-based null
  informative rather than a restatement. The effect does not attenuate:
  matching on repeat overlap and distance gives a null mean of 1365.4
  (obs/exp 0.596), and a five-way match adding the original three
  covariates gives 1226.0 (0.664), both p = 0.0002, with observed 814 below
  the minimum of all 10,000 permutations by 518 and 382 windows. The
  five-way obs/exp is indistinguishable from the block permutations'
  0.664-0.673. Stratum diagnostics are reported because a five-way tercile
  match could fragment strata until nothing moves, which would force the
  null toward the observation: 81 strata per run, median size 15, 99.995%
  of labels still movable. The manuscript now says eight null models rather
  than six. The control removes the annotated repeat landscape as a
  *sufficient* explanation; it does not identify the explanation, and
  unannotated repeats, segmental duplications and fine-scale aligner
  mappability remain uncontrolled.
- Atlas provenance index (2026-12-19): `examples/atlas_provenance.py` maps
  each of the 12 atlas claims to the 31 artifacts behind it and the script
  that produced each, with computed SHA-256, size, row count and
  tracked-status, and a `--check` flag that exits non-zero on any gap. It
  hashes the *committed* bytes via `git cat-file`, not the working copy:
  the repository sets `core.autocrlf=input` and several atlas tables were
  written with CRLF, so git stores LF while the file on disk has CRLF and
  `git diff` reports no difference — digests taken from disk would not have
  reproduced from a clone. Writing it surfaced a discrepancy it exists to
  prevent: the manuscript reports 1,432 recurrent windows and a 3.8% median
  rate while the committed table holds 1,405 and 3.7%, because 1,432 minus
  27 mappability-withheld windows is 1,405. Both are correct and the
  relationship is now stated in both places. Also tracks 11 previously
  untracked atlas tables by `.gitignore` rule rather than force-add.
- Intervals on every reported association (2026-12-19): each association in
  the manuscript now carries an interval. Most already existed in the
  cohort JSON and had simply never been quoted; two were genuinely missing
  and were added to the library rather than to a side script. Two of the
  new intervals cross zero and are reported as such rather than dropped.
- Tests for the two interval estimators the claims rest on (2026-12-19):
  18 tests, and `_partial_cluster_ci` extracted from inline code in
  `cohort/report.py` into a named, parameterised function (resamples, seed,
  alpha), verified behaviour-identical. `cohort/enrichment.py` coverage
  rises 81% → 95%. The first clustering test was wrong and proved nothing
  — it built every isolate identically in both arrangements, so both
  intervals were degenerate and it compared 0.0 to 0.0; it is now a test
  that coarser clusters give a wider interval, holding between-unit spread
  fixed while varying granularity.
- LOH is spatially concentrated far beyond chance, reported post hoc
  (2026-12-19): across 42 runs and 1,432 windows, 814 are polymorphic
  against a null expectation of 1,210-1,367 depending on the model — an
  obs/exp of 0.60-0.67, p = 0.0002 under all six nulls (label permutation,
  covariate-matched, block permutation at sizes 3, 5 and 10, and a circular
  shift), with the observed value falling below the minimum of all 10,000
  permutations under every one of them; the lowest null minimum is 1161,
  still 347 windows above the observation. Reported as a discovery, not a
  confirmation, and outside the BH family, because the protocol registered
  Control 1 as an upper-tail question and the result is lower-tail: the
  two-sided switch was made in the 2026-12-14 amendment after the pilot was
  seen.
- Measurement of how often a reported resistance variant keeps a wild-type
  copy (2026-12-18, extended 2026-12-19):
  `examples/fungamr_zygosity_gap.py` establishes that this is
  unrepresentable in FungAMR's schema rather than merely absent — 35,792
  records across 30 columns, none recording zygosity, allele fraction or
  copy number; free text mentions zygosity in 130 records (0.36%), all in
  `notes`; 24,602 records (68.7%) concern diploid species. This now opens
  the abstract as the paper's motivation.
- Evidence-strength gradient across FungAMR confidence tiers, labelled post
  hoc (2026-12-18).
- Caller concordance reported over the union rather than the intersection
  (2026-12-18), which is the comparison that can disagree.
- Data provenance recorded per source, and contributors bound to the
  analysis plan (2026-12-18).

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
- Kaggle wave integrated (2026-12-18): all 19 tracked kernels reached
  COMPLETE and were downloaded/integrated (the detached watcher had
  died silently; its handlers were invoked directly and it gained a
  `--once` mode for cron/launchd scheduling, with tests). Scott
  full-cohort batches flattened into `results_full/` (64 VCFs; 99/101
  with the frozen set); atlas E downloaded (8/8) and the C+D+E
  expansion merge re-run (94 logged, 88 usable, 125,187 rows, 1,401
  recurrent windows; `data/atlas_expansion_merged/`); matched-
  substitution v1.5 endpoint integrated at 26/26 (declared untestable
  by its stratum audit); DeepVariant truth cases (4/4) scored against
  the bcftools primaries by the new `examples/score_deepvariant_truth.py`
  (exact GT 0.851–0.901, AF rho 0.939–0.972). ChroQueTas minimum
  protocol executed locally: assemblies complete, but v1.0.1 scores
  0/44 protein–isolate combinations (insertion guard trips on the
  terminal stop from its own extraction);
  `data/validation/chroqueta_assembly_comparison.{md,json}`. New
  tests: CLI subcommands/error paths, `python -m mycoamr.cohort`
  entry point (was 0% covered), DeepVariant-truth scoring, watcher
  `--once` (930 → 945 tests).
- Kaggle completion pass (2026-12-17): pushed atlas C3/D3 continuations,
  a C4 repair (the seven partition-C runs no completed session covered)
  and a Scott-call-1 repair (three ENA-fetch failures); fixed the
  ChroQueTas assembly kernel (v1.0.1 ships `FungAMR_db/db-v20250811.tgz`,
  not a root `FungAMR_db.tgz`; env now includes `seqkit`/`emboss`) and
  re-pushed it. Downloaded and integrated atlas C2/D2/D-original,
  Scott-call-1 (9/12), DeepVariant batch4 (4/4) and
  matched-substitution batch 1 (9/26); created matched-substitution
  batch-2/-3 kernels. DeepVariant panel C is now four isolates
  (GT agreement 0.860–0.975); the Scott frozen protocol ran interim at
  14/17 cases (primary rho -0.442, p=0.109; isolate-120 *ERG251* W145\*
  truth case passes heterozygous/panel-novel); the atlas expansion
  interim merge (`data/atlas_expansion_merged/`) covers 47 logged /
  43 usable runs. `kaggle/watch_downloads.py` downloads and integrates
  each remaining kernel as it finishes. See `notes/kaggle-status.md`.
- `merge_atlas.py` now skips exact-duplicate runs shared between a
  session and its continuation (identical QC record and window rows)
  and still rejects differing duplicates; `tests/test_merge_atlas.py`
  updated accordingly.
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

### Changed

- The availability statement no longer offers the Zenodo record as the
  citable version of this work (2026-12-19). It read "archived at
  doi:10.5281/zenodo.25265236" and "the Zenodo record is the citable copy",
  which would have pointed reviewers at a snapshot the work has moved past.
  Verified rather than assumed: the DOI resolves (HTTP 200 to
  zenodo.org/records/25265236) and holds v0.1.0 published 2026-12-16, with
  a 228 MB repository zip, the wheel and the sdist. The analysis reported
  now sits 27 commits beyond it, four of which changed the library -- among
  them the `phase_for` defect that read a `compound` attribute the phase
  report has never defined, so it returned no phase for every gene and a
  heterozygous pair in trans was scored as buffered, inverting the quantity
  the work measures. The statement now cites the record for permanence
  only, says in the paper that it predates the analysis and should not be
  used to reproduce it, and defers archiving the reported version to
  acceptance. No new deposit was made and the existing record is unchanged:
  a DOI is permanent by design, and releasing is held by the standing
  decision while open items remain.
- The Python requirement is a floor, not an equality (2026-12-19).
  `.onLoad` declared `mycoamr==<R package version>`, demanding the two
  version numbers move in lockstep. It holds today, both being 0.1.0, but
  it rejects any Python release ahead of the R package, which is the normal
  state between releases. It is now `mycoamr>=`, because this package wraps
  the Python API rather than reimplementing it: a newer Python `mycoamr` is
  fine, R simply does not expose whatever it added. An existing test
  asserted the `==` form and so had encoded the pin as intended behaviour;
  it now asserts the floor and that the equality is gone.
- The novelty claim for the LOH concentration result is withdrawn
  (2026-12-19). A literature check established that LOH clustering near
  long repeats is already known (Todd et al. 2019, doi:10.7554/eLife.45954,
  which reports the MRS on chromosome 7 as a recombination hotspot), so the
  result is now presented as robust rather than novel. A caution is added
  that the unique-20-mer mappability covariate correlates with repeat
  content, so matching on it may partially condition on the cause; a
  repeat-aware null is the right next control and has not been run. The
  novelty that does hold — that no published count exists of how often a
  reported resistance variant is buffered — is claimed instead.
- The manuscript's description of the R interface is corrected
  (2026-12-19). It read "annotation, call table and panel/threshold
  helpers", which undersold it: checking the returned fields showed R
  already received the complete per-variant payload, including
  `p_no_wild_type_copy`, the zygosity and LOH posteriors and compound
  heterozygosity. The stale test count (945) is now 1,006, and
  "`R CMD check` clean" is qualified: it is clean on the built tarball with
  a discoverable Python, and errors with `python_not_found` in a bare
  environment, as any reticulate package would.
- Scott is reported as untestable rather than contradictory (2026-12-18),
  with the serial-data ceiling stated; registered as plan v1.9, which also
  refuses two proposed cohort additions.
- The cross-sectional replication endpoint is recorded as having no public
  replication (2026-12-19), registered as plan v1.10. A sweep of all 28
  ENA studies with >=40 isolates
  (`examples/cross_sectional_mic_sweep.py`, with a `--check` guard that
  caught three studies missing from the first pass) found none usable: ENA
  has no susceptibility field among its 196 returnable `read_run` fields,
  and every candidate failed on design — laboratory-evolved panels,
  engineered strains, no per-isolate MIC, or outcome-selected cohorts. The
  largest two, PRJNA1264048 (378 isolates) and PRJNA689765 (370), carry no
  phenotype attributes at all. The cause is biological: fluconazole
  resistance is rare in unselected *C. albicans*, so wide surveys report
  near-total susceptibility while resistance-enriched studies are small and
  conditioned on outcome. The registered hypothesis that the weaker design
  requirement would be easier to satisfy is recorded as wrong.

### Fixed

- **A single site crashed the R calibration wrappers, and two other
  length-1 arguments crashed their callees** (2026-12-19). A length-1 R
  vector crosses into Python as a bare scalar, not a one-element sequence,
  so anything that iterates it or calls `len()` on it fails — while two or
  more elements work silently. `calibration_scores` and `reliability_table`
  failed on one site with "object of type 'int' has no len()";
  `synthetic_calibration_grid` failed on a single depth with "'int' object
  is not iterable" and, given a single scenario name, iterated the string
  character by character so `"well_specified"` became the unknown scenario
  `"w"`. The `truths` defect had a structural cause: the shared validator
  returned only the posteriors, so both call sites coerced `truths`
  themselves and both got it wrong the same way. It now returns both,
  coerced, in one place that cannot be bypassed. Every argument crossing
  into Python as a sequence is now exercised with exactly one element
  (`test-single-value-arguments.R`), including a check that one site and
  two identical sites agree on the per-site scores and differ only in `n`,
  so a future regression cannot pass by returning something merely
  plausible. Probed and found already correct: `priors` and
  `posterior_priors` (length 3), `results` and `depths_path`, `tract`, and
  `reps = 1`.
- **Two reported null models had no committed provenance, and both figures
  were wrong** (2026-12-19). The six-null table reported block permutation
  at 3 and 10 windows with null means of 1225.4 and 1209.8, and no
  committed file contained either figure — they were carried over from
  working output that was never archived. The atlas provenance index,
  written three commits earlier for exactly this purpose, covered only the
  block size 5 the frozen run used and was not consulted when the rows were
  added; that is the process failure, not the index. Both models are
  re-run at the frozen run's parameters and committed. That the invocation
  matches is checkable rather than asserted: the three models independent
  of block size reproduce the committed values to every recorded decimal
  place (1366.9478, 1254.6359, 1226.2150), with observed 814, universe
  1,432 and 42 runs throughout. The true means are 1225.6889 and 1209.6847,
  so the published cells were wrong by 0.29 and 0.12 and are corrected to
  1225.7 and 1209.7. The block permutation is stochastic and the discarded
  run used different draws, so this is sampling noise rather than a coding
  error; it is recorded because an uncheckable number is a defect whatever
  its size. Every derived claim survives, re-verified against the committed
  files: both obs/exp values, both p-values, the abstract's 1,210-to-1,367
  range, the lowest null minimum of 1161 and the 347-window gap above the
  observation. The provenance index now covers both files and reports 13
  claims over 35 artifacts with no gaps.
- **Cohort reports named a plan version that no longer existed**
  (2026-12-19). Amending `ANALYSIS_PLAN.md` to v1.11 without re-running the
  reports left both carrying the v1.10 hash. Regenerated; a key-by-key diff
  shows exactly two differences, the hash and the timestamp, with every
  estimate, interval and p-value unchanged. The same slip had been fixed
  for v1.10 two commits earlier, so a deviations entry now records it as a
  recurrence rather than a one-off.
- **The shared-site rate was computed over the intersection** (2026-12-18),
  which cannot disagree by construction; corrected to the union.
- **Gene-name resolution in the cohort phase grouping (no endpoint
  impact).** `cohort.metrics.analyse` called `phase_analyse(variants)`
  with no `resolve_gene`, so `CompoundHet.gene` held the raw consequence
  name while `transitions.phase_for` matches on `canonical_gene` — for a
  gene the annotator and the panel spell differently the two never meet
  and the phase is dropped silently. The same defect class as the
  `compound`/`compound_genes` lookup, one layer up; the CLI already
  passed a resolver. Live, not theoretical: of 5,557 distinct
  consequence gene names in the Ford VCFs, `canonical_gene` rewrites two
  and **both are panel genes** — `FCA1` → `FCY1` (flucytosine) and
  `GSC1` → `FKS1` (echinocandins). Every azole panel gene is spelled
  identically, which is why the fluconazole analysis never exposed it.
  Recomputed on identical inputs: **zero differing fields**, the
  pre-registered primary unchanged to the last digit, because neither
  affected gene carries a compound het in this cohort. Preventive, not
  number-changing. `tests/test_phase.py` gains
  `TestGeneNameResolutionReachesTheTransition`, including a source-level
  assertion that the cohort passes a resolver, since an omitted argument
  cannot be caught behaviourally on today's data.
- **Guard for the silent-`getattr` defect class.**
  `tests/test_getattr_names_are_real.py` parses the package and asserts
  that every `getattr(obj, "literal", default)` names an attribute some
  class actually defines, with a short justified allowlist for
  third-party objects (`converged` on a statsmodels fit, verified
  present). A typo in such a literal is invisible to the type checker
  and to any test whose double repeats the misspelling, which is how the
  phase bug survived three weeks and four passing tests. Verified by
  reinstating that bug: the guard fails on `transitions.py:compound`,
  and passes once reverted. An audit of the suite's five hand-built
  doubles found no other case — the one structural flag
  (`FakeAnnotated` carrying `gene`/`mutation`, which the real
  `AnnotatedCall` lacks) is a false positive, proved by a divergent
  double showing production reads through `.call` for fake and real
  alike.

- **Phase lookup in `zygosity.transitions.compare` (endpoint-affecting,
  recomputed before and after).** `phase_for` read
  `getattr(report, "compound", ())` from a `PhaseReport` whose attribute
  has always been `compound_genes`, so the fallback always won and it
  returned `None` for every gene. Every caller then evaluated `_buffered`
  with `phase=None`, scoring any heterozygote as buffered whatever its
  phase, and the `TRANS` branch of `Transition.mechanism` was
  unreachable — the opposite of the library's central claim. Present
  since the first commit of the transition measurement (`0e364f4`); the
  defensive `getattr` is what hid it, and `mypy --strict` surfaced it.
  Fixed, with a regression test for the TRANS, no-compound-het and
  UNRESOLVED cases (945 → 948 tests).
  The combined 12-series cohort was recomputed on identical inputs with
  the one-line lookup as the only difference. **The pre-registered
  primary endpoint does not move** (it is `unbuffered_delta`, not
  `buffer_losses`: rho = 0.0529, p = 0.8728, n = 12, identical to the
  last digit). One series moves — Ford patient 15, `buffer_losses` 2 → 0
  — and one secondary, `buffer_losses_vs_log2_fold`, from rho −0.0458
  (p = 0.873) to rho +0.0875 (p = 0.921): null before, null after, sign
  now in the predicted direction. The recorded `cohort_combined_v16.json`
  reproduces exactly from the buggy code (zero differing fields), so it
  was always reproducible from committed code; the defect was in what
  that code computed, not in the repository's ability to reproduce it.
  Recorded artifacts are left at their 2026-12-16 values, with the
  corrected run written alongside rather than over them. Full record
  in `data/validation/ANALYSIS_DEVIATIONS.md`, artifacts in
  `data/validation/phase_fix_recompute/`. The manuscript's "zero in 10
  of 12 series (patients 14 and 15, with 1 and 2 losses)" was correct for
  the old numbers and is updated to "zero in 11 of 12 series (patient 14,
  with 1 loss)", which strengthens the "acquisition dominates loss"
  reading.
- **Scott primary endpoint shown to have no exposure variation
  (post hoc).** `examples/scott_primary_diagnostics.py` reproduces the
  frozen primary (rho = −0.593, p = 0.0145, n = 17) from the recorded
  deltas and shows it is not interpretable: leave-one-out is stable
  (rho ∈ [−0.703, −0.538]), but the exposure's median |delta| is
  5.2e−06, 8 of 17 cases lie within 1e−6 of zero, and collapsing
  sub-resolution values to ties gives rho = −0.424 (p = 0.091) at 1e−6
  and −0.146 (p = 0.586) at 1e−3. Within the 14 cases that did not
  change, rho = −0.688 — stronger than the full sample. `Delta hard
  unbuffered` is 0 in all 17. Scott therefore cannot address the
  predicted direction rather than contradicting it;
  `data/validation/scott_primary_diagnostics.{md,json}`.
- Manuscript `[PENDING]` wording for DeepVariant now reflects the
  completed smoke isolate (PASS-only scoring; RefCall/NoCall rows are
  not hom-ref sites) and the truth-set pending-label count (DSY348
  scored; Scott ERG251 W145\* remains pending a VCF).
- CI lint step (`ruff check .`) failing on 13 findings: implicit
  string concatenations in `examples/score_deepvariant_truth.py`,
  unused import/f-string/nested-if in `kaggle/watch_downloads.py`,
  and executed-kernel notebook style — fixed in code/config (notebook
  ignores extended with rationale) and the ONT trans-prior notebook's
  missing `outputs`/`execution_count` fields restored so it is valid
  nbformat again. `ruff check .` is clean.
- ChroQueTas assembly kernel argument order: `-f <db>` now precedes
  `-s Candida_albicans` (the script validates the species against
  `$FungAMR` at parse time, so `-s` first always failed).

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
