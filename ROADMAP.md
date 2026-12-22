# Roadmap

Status as of 2026-12-13. The library works locally; validation, package
release preparation and publication work remain. The primary target is an
Oxford *Bioinformatics* paper. No submission or public release is planned
until the required work is complete and approved.

## 1. Before anything is published

The package must be able to take a VCF and produce an interpretation. Until
then there is nothing for a user to install.

**This is now done** — the end-to-end path works. What remains before publishing
is checking, not building: see §1a.

- [x] Data model (`model.py`)
- [x] Zygosity thresholds, cited and configurable (`zygosity/`)
- [x] FungAMR adapter — runtime fetch, no vendored copy (`databases/fungamr.py`)
- [x] Mutation notation parser — 99.99% token coverage (`databases/notation.py`)
- [x] Species-scoped gene identity (`panels/genes.py`)
- [x] VCF reading with transparent allele-fraction extraction (`variants/`)
- [x] Annotation: variants × database → calls (`annotate/`)
- [x] Curated gene panel, independent of database coverage (`panels/panel.py`)
- [x] Report output (`report/`)
- [x] CLI (`cli.py`)
- [x] Worked example: the ERG251 case, end to end, in the README

## 1a. Before publishing: checks, not features

The path works. These are the things that should be true before strangers
install it.

- [x] Test on a real annotated VCF from a public *C. albicans* dataset, not
      a hand-written one — done twice, SRR1635038 (SC5314, 25.8x) and
      SRR1544621 (isolate 3795, 87.1x), both built from raw reads by
      `examples/make_real_vcf.sh`. It found the LOH statistic could never
      fire on a real VCF; see notes section 11
- [x] Confirm gene names in a real SnpEff-annotated *C. albicans* VCF match
      what the panel and synonym rules expect — **they do not**; see
      `notes/source-findings.md` §7. Systematic ids are now detected and warned
      about loudly
- [x] Fetch CGD's identifier mapping file so systematic ids (`C5_00660C_A`,
      `orf19.922`) resolve to gene names instead of only warning — done from
      CGD's own feature table, `A22-s09-m01-r01`; see
      `notes/source-findings.md` §8
- [x] Verify the Assembly 22 `_A`/`_B` haplotype convention — confirmed from
      CGD's own feature table; 6,694 of 6,699 `_B` features have no gene name,
      which the resolver now handles
- [x] Coverage-aware LOH HMM and proximity scoring — added; the HMM
      separates sequenced zero-variant windows from unsequenced ones, and the
      report ranks calls by distance to existing tracts (`LOH EXPOSURE`). See
      `STRATEGY.md` §3
- [x] LOH scanning — done, but **not** from
      `C_albicans_SC5314_haplotype_variations.tab`: that file lists every
      variation twice, has empty allele and feature columns, and covers under
      5% of heterozygous positions. Computed from the sample's own
      heterozygosity density instead; see `notes/source-findings.md` §10.4
- [x] Consider `ORF19_Assembly22_mapping.tab` as a lighter alternative to
      the 4.3 MB feature table — **not available.** Both plausible URLs under
      `chromosomal_feature_files/` return 404 and the directory listing is not
      served, so there is nothing lighter to switch to. Closed as unavailable
      rather than left open
- [x] Resolve the Scott et al. preprint status — the preprint (bioRxiv
      2025.10.27.684856) was peer-reviewed and published as *Microb Genom*
      2026;12(2), doi:10.1099/mgen.0.001659. Citations updated; the preprint
      doi is kept alongside because the threshold values were read from its
      Methods and the published text has not been re-checked against them
- [x] Resolve the reference-version mismatch (`A21-s02-m09-r08`/`r09`) —
      confirmed in the published Methods as an intra-paper mismatch (r08 for
      alignment and the repetitive-region GFF, r09 for the SnpEff database);
      both are superseded by r12. This project does not lift their
      coordinates: it uses one RefSeq SC5314 A22 reference consistently and
      compares at gene/protein level only. See `notes/source-findings.md`
      §2.3.
- [x] Decide the `Fks1`/`Fks2`, `Hap1A/B`, `Fcy2J/L` synonym
      cases, or document declining them
- [x] Add panels for a second species so the design is proven beyond one
      organism — *A. fumigatus* added; it exposed two real bugs, see
      `notes/source-findings.md` §9
- [x] Add *C. auris* (1,033 FungAMR records) and *N. glabratus* (2,895) —
      done; four panels now, and *C. albicans* is the only diploid of the four
- [x] README badge, changelog, contribution note — added; fixing the README
      caught its status block still saying VCF reading, annotation, panels and
      reporting were "not yet implemented", long after all four worked

## 2. Publishing, in order

The release and manuscript requirements are one preparation programme, not
separate lists. Complete the three phases below before submission.

| # | where | what it gives | notes |
|---|---|---|---|
| 1 | **GitHub** (public) | stable source and issue tracking | repository is currently private/local |
| 2 | **PyPI** | `pip install mycoamr` | test installation before release |
| 3 | **R distribution** | installable R interface | CRAN, r-universe or another stable source |
| 4 | **Zenodo** | DOI for the exact source and test data | archive a tagged release |
| 5 | **Bioconda** (optional) | a common genomics package channel | recipe and review; not a submission blocker |
| 6 | **Bioinformatics (Oxford)** | the primary journal submission | check article type and KCL Read and Publish eligibility |

### Rules for publishing

- An early public release may use **0.1.0** while the API is moving. The
  publication-readiness milestone is **v1.0.0**, after the Python API, R
  interface and documented validation are stable.
- **PyPI version numbers are permanent.** A version cannot be re-uploaded even
  after deletion. Test on TestPyPI first.
- Do **not** publish before the end-to-end path works. A package that installs
  and does nothing is worse than no package.
- FungAMR is CC BY-NC-ND 4.0: **never** ship database content in the
  distribution, in any transformed form. See `notes/source-findings.md` §1.1.

## 3. Release phases

### Phase 1 — complete the Python library release

- [x] Make the repository public and add a complete contributor/release setup. (Done 2026-12-22: `gh repo view` reports the repository PUBLIC; CONTRIBUTING.md, LICENSE, CITATION.cff, CHANGELOG.md, docs/RELEASE_CHECKLIST.md and the CI/release workflows are in place.)
- [ ] Publish a stable `v1.0.0` release, not an indefinite development build.
- [ ] Publish the package on PyPI and verify `pip install mycoamr` in a clean
      Python environment.
- [ ] Create a Zenodo DOI for the release and link GitHub releases to Zenodo.
- [ ] Preserve the MIT licence and ensure third-party licence obligations are
      documented.
- [x] Complete API and CLI documentation, including all public entry points.
- [x] Configure clean-environment installation jobs for Linux and macOS.
- [x] Configure the CI matrix for supported Python versions, tests, mypy and
      ruff.
- [x] Verify hosted CI on Linux/macOS and Python 3.10–3.12 on the private
      `copilot/ci-validation-2026-12-12` branch; all six Python jobs and the
      R package job pass.
- [x] Include example fixtures and worked end-to-end commands in the source.
- [x] Test every reproducibility command from the repository README. Bare
      `pytest` now works from a checkout (`pythonpath` is configured), and the
      CLI, Python API, wheel/sdist install, and R `R CMD check` commands were
      re-run on 2026-12-14.
- [x] Record exact dependency versions and software versions used in validation.

The current source builds Python `0.1.0` wheel and sdist distributions. A
fresh-environment install passed with 599 tests before the four held-out and
power-sensitivity checks were added; the current tree has 1,187 passing tests.
Wheel/sdist builds, Twine, `pip check`, Ruff, mypy, R package check and
Python/R golden-output comparison also pass locally. Hosted CI passes on the private verification branch. The
API remains pre-release because scientific validation is incomplete. No public
release, PyPI upload or Zenodo DOI creation has been performed.

Phase 1 is complete when an unaffiliated user can install the package, run
the public examples, reproduce the test suite, and reproduce the documented
validation without access to the author's local workspace.

### Phase 2 — complete and validate the R interface

The R deliverable must be a proper package, not an undocumented
`reticulate` convenience wrapper.

- [x] Create a `mycoamr` R package for CRAN or r-universe distribution.
- [x] Provide native R documentation, examples, reference pages and package
      checks.
- [x] Define the interface contract shared with Python: species, thresholds,
      filtering, declared-ploidy metadata, annotation, LOH/coverage, phase,
      reports and provenance.
- [x] Use a reticulate bridge or an equivalent supported integration when it
      avoids duplicating the core implementation.
- [x] Provide explicit environment setup for the Python backend and useful
      diagnostics for missing or mismatched installations.
- [x] Add an R/Python golden-output fixture for the shared `annotate_vcf`
      operation.
- [x] Add a cross-language parity test that compares calls, reports and
      JSON-equivalent structures.
- [x] Test package installation in a clean R environment and document supported
      R/Python version combinations.
- [x] Publish a companion R reference manual and worked R notebook or vignette.

The R source package now builds and passes `R CMD check --no-manual`
with status `OK`.

Do not claim R support until the package passes clean-install and cross-language
parity checks. Native R reimplementation is unnecessary if a fully tested,
version-pinned bridge gives the same API and same outputs.

### Phase 3 — complete scientific validation

Complete the atlas and analytical evidence before journal submission:

The saved kernel-A and kernel-B sessions logged 70/90 runs (40/45 and 30/45)
and 64 meet the 90% genome-coverage threshold before both sessions stopped at
the 12-hour cap; most missing runs were ENA URL-resolution failures. The
continuation kernels for the 20 missing runs completed on 2026-12-14; their
outputs are downloaded (`data/atlas_a2/`, 5 runs; `data/atlas_b2/`, 15 runs),
the merged 90-run atlas is built under `data/atlas_merged/` (90 logged, 81
usable), and the frozen A/B held-out analysis has run: 590 of 814 discovery
candidates (72.5%) meet the same rule in held-out B
(`data/validation/atlas_holdout_ab.md`).
The cohort analysis has all 42/42 isolates. Ten patient series have complete
endpoints; the primary association is rho=0.464, p=0.180, 95% CI
[-0.168, 0.887]. The expanded truth-set run (63 rows in
`data/truth_set.tsv`, built by `examples/build_variant_truth_expansion.py`
and `examples/build_ford_loh_truth.py`) evaluates 56 rows and skips 7
the current report (`data/validation/truth_set_report.md`) evaluates
60 rows, skips 3, and its 18 evaluable variant labels yield
11/1/2/4 TP/FP/FN/TN: precision 0.917 (Wilson 95% CI 0.65-0.99, n=12) and
recall 0.846 (0.58-0.96, n=13), up from 2/0/0/4 on six labels
(CIs 0.34-1.00). One published label (Scott ERG251 W145*) still has no VCF. Denominators are still single-digit, so reports carry
a small-n caution; orthogonal-caller concordance is agreement on
shared sites, not accuracy, and is never substituted for these labels.
An exploratory 29/13 study-level split of the 42-run atlas found 453/598
polymorphic-window candidates in the held-out studies, using a stricter
five-assessed-study threshold than the atlas rule. This post hoc pilot does
not complete the 90-run atlas, cohort, or comparative-validation requirements
below. The frozen A/B split is now designated discovery/held-out validation;
the protocol and input-integrity checks are documented in
`data/validation/README.md` and implemented in
`examples/heldout_atlas_validation.py`. It was locked before B results were
inspected, but was not prospectively preregistered.

- [x] Merge the 90-run LOH atlas and replace pilot language with final results. (Done 2026-12-15: `data/atlas_merged/` 90 logged / 81 usable, 115,103 window rows; manuscript draft now reports final numbers.)
- [ ] Expand beyond the 90-run pilot where feasible (optional compute;
      the 90-run pilot stands without it). Original draw, recorded in
      `data/validation/ANALYSIS_DEVIATIONS.md`: 2,449 eligible ENA runs,
      90 studies drawn with seed `20261212`, smallest eligible run per study,
      45 disjoint runs per partition, one run per study (partitions A/B).
      Expansion partitions C/D were frozen 2026-12-15 in the same log
      (2,037 eligible runs in 97 further studies, seed `20261216`;
      manifest `atlas_expansion_manifest.tsv`) before any expansion run.
- [x] Establish independent negative controls for resistance-gene and
      recurrent-window claims. The protocol was frozen before B continuation
      outputs were read and the pilot result is in
      `data/validation/atlas_negative_controls.{md,json}` and the rule in
      `atlas_negative_controls_protocol.md`. The label permutation rejects
      exchangeability in the concentration direction (p = 0.002); the
      window-level panel test finds no enrichment (p = 0.52, Holm 1.0), so the
      atlas reports panel overlap descriptively. The separate cohort
      matched-position test is positive (Prediction 3). The same unchanged
      controls must be re-run on the frozen A partition once the 90-run atlas
      is merged.
- [x] Complete orthogonal-caller validation across isolates spanning the
      heterozygosity range. Done 2026-12-18
      (`examples/orthogonal_union_concordance.py`,
      `data/validation/orthogonal_union_concordance_{genome_wide,panel}.md`).
      Concordance is now reported over the **union** of sites beside the
      shared-site rate, so a site only one caller reports counts as a
      disagreement about whether a variant is present: genome-wide
      bcftools/FreeBayes 99.848% on shared sites but 53.9% on the union,
      and 51.5-76.3% on the union across the seven panel-interval
      isolates. Those seven span 3.4-13.5 het/kb within the panel
      intervals (four-fold), which the four genome-wide isolates
      (4.6-7.0) do not. Comparison required dropping explicit reference
      calls, emitted unevenly by the callers. Caller disagreement
      concentrates where the posterior is least confident (mean max
      posterior 0.9585 / 0.9833 / 0.9921 for sites reported by one, two
      and three callers; the panel set reproduces the ordering), so the
      caller-only sites are a population the posterior already marks as
      doubtful. **Still not accuracy against truth, and still must not be
      cited as such**; the truth-set evaluation remains the separate
      measurement.
- [x] Run the synthetic LOH calibration grid for known tract lengths and
      heterozygosity densities, and the read calibration grid across allele
      fractions and depths. Five of six planted LOH tracts were detected with
      zero listed false-positive bp; the 5 Mb / 0.5 het-per-kb case was
      correctly refused as unusable.
- [x] Evaluate and checksum the truth-set evaluation, with precision, recall,
      false positives and confidence intervals. The current expanded result
      is in `data/validation/truth_set_report.md` (18 evaluable variant
      labels, 11/1/2/4; precision CI 0.65-0.99 on n=12, recall CI
      0.58-0.96 on n=13); `truth_report_expanded.{md,json}` (14 labels)
      and `truth_report_complete.{md,json}` (six labels) are retained as
      history. Variant labels remain few enough that every report carries
      denominators and a small-n caution, and 1 further published label
      (Scott ERG251 W145*) is pending a VCF.
- [x] Compare with FUNGAR for short-read mutation detection on shared
      supported loci and report incompatible inputs rather than imputing
      scores. The comparison now covers eight isolates from four patients
      (`data/validation/fungar/`, `data/validation/fungar_expansion/`) and
      the database-match conflict-handling ablation is in the truth report.
      It remains a descriptive locus-concordance check, not an accuracy
      estimate, and does not test zygosity, phase or LOH.
- [x] Document the ChroQueTas input incompatibility: it requires an assembled
      genome/proteome and cannot consume these reads. The scope decision,
      upstream limitations and reviewer minimum protocol are in
      `notes/chroqueta-scope.md`; this is not a negative tool evaluation.
- [x] Demonstrate the recurrent-window rule on a study-level held-out split
      for the 42-study pilot; this is exploratory and post hoc.
- [x] Run the fixed kernel-A discovery/kernel-B held-out analysis after both
      complete QC manifests and atlas tables are available; report it as
      held-out replication, not external population validation. Done
      2026-12-15 on the merged 90-run atlas: 590 of 814 A-discovery
      candidates replicate in B (72.5%, `data/validation/atlas_holdout_ab.md`).
- [x] Report effect sizes and confidence intervals for biological
      associations. Done 2026-12-19. Most intervals already existed in the
      cohort JSON and were simply not quoted; they are now in the
      manuscript. Two were genuinely missing and are computed in the
      source rather than a side script: the partial correlation
      (`cohort/report.py`, bootstrap over isolates) and the prediction-3
      enrichment ratio (`cohort/enrichment.py`, isolate-cluster bootstrap,
      because loci within an isolate share its LOH landscape). Both are now
      in the Markdown report as well as the JSON. They qualify the claims:
      the partial rho's interval only just excludes zero on Ford
      (0.041-0.762) and does not exclude it on the combined cohort
      (-0.055-0.632), and the enrichment ratio's lower bound sits just
      above 1.0 (1.060-2.848).
- [x] Report a model-conditional, post hoc minimum detectable effect for the
      null cohort analysis; it is not observed power and does not change the
      pre-registered endpoint or test.
- [x] State every analysis deviation and preregistration change before release.
      `data/validation/ANALYSIS_DEVIATIONS.md` collects the dated deviations,
      the exact atlas population/selection rule, and the difference between
      pre-registered rules and post hoc decisions.
- [x] Archive both the atlas tables and the code that produces each
      result. Done 2026-12-19. `data/validation/atlas_provenance.md`
      (from `examples/atlas_provenance.py`) maps each of 12 atlas claims
      in the manuscript to the committed tables behind it and the script
      that wrote them, 31 artifacts in all, with each artifact's row
      count and the SHA-256 of its **committed** bytes. Eleven tables
      were present but untracked, caught by the global `*.tsv` rule, and
      are now committed under explicit exceptions. Hashing is of the git
      blob, not the working copy: `core.autocrlf=input` means several
      atlas tables sit on disk with CRLF while git stores LF and
      `git diff` hides it, so a working-copy digest would not reproduce
      from a clone. `--check` exits non-zero if any claimed artifact goes
      missing or untracked. The exercise also surfaced that the
      manuscript's 1,432 recurrent windows and 3.8% median rate are the
      pre-withholding figures while the committed table holds 1,405 and
      3.7% (1,432 - 27), which is now stated in both the index and the
      manuscript instead of looking like a mismatch.

The manuscript must explicitly identify what existing tools fail to do:
zygosity-preserving fungal AMR annotation, phase-aware buffering, coverage-aware
LOH interpretation, or the specific capability being measured. Then it must
show a reproduction or benchmark that proves the claimed improvement.

## 5. R access

Python remains the core implementation. A native R package will expose the
same user-facing operations rather than requiring R users to learn Python:

```r
library(mycoamr)
calls <- annotate_vcf(
  "isolate.vcf",
  species = "Candida albicans",
  declared_ploidy = 2
)
```

`declared_ploidy` is provenance only; genotype and measured allele fraction
drive interpretation. Both language interfaces support VCF annotation,
optional LOH scanning with coverage input, and phase-aware compound
heterozygosity analysis. Publishing only a thin, unvalidated bridge is not a
deliverable.

## 6. Source questions and their resolution

From `notes/source-findings.md`; no source question is left undecided.

- **Comparators.** Benchmark ChroQueTas and FUNGAR only on overlapping
  mutation-detection tasks. Neither is a direct comparator for mycoamr's
  full genotype, phase or LOH outputs. FUNGAR mutation detection has been
  compared on eight isolates (`data/validation/fungar/`,
  `data/validation/fungar_expansion/`); ChroQueTas cannot consume read
  inputs and is scoped out in `notes/chroqueta-scope.md`.
- **Scott et al. reference versions.** The published Methods confirm an
  intra-paper mismatch: alignment and the repetitive-region GFF use
  `A21-s02-m09-r08`, the SnpEff database uses `A21-s02-m09-r09`, and both
  are superseded by `r12`. Resolved by not lifting their coordinates: this
  project uses one RefSeq SC5314 A22 reference for alignment, calling and
  annotation, records it in provenance, and compares at gene/protein level
  only. No positional concordance with Scott et al. is claimed.
- **Paralogues and ambiguous tokens.** Decided, not curated into one symbol:
  `Fks1`/`Gsc1` canonicalise together; `Fks2` stays distinct; the
  disjunctive `Fks1 or Fks2` is preserved and labelled ambiguous (a direct
  Fks1 record clears the label for that locus); `Pdr1`/`Pdr3`,
  `Hap1A`/`Hap1B` and `Fcy2J`/`Fcy2L` remain distinct genes. See
  `notes/source-findings.md` §14 and `notes/database-edge-cases.md`.
- **Promoter variants.** FungAMR's 36 promoter records (PbCyp51, Mfs1,
  Cyp51 and Cyp51A promoters; no *C. albicans* rows) are kept separate from
  coding genes. A coding substitution cannot inherit a promoter record, and
  promoter insertions are not inferred from coding VCF calls; they are
  reported as not assessed. See `notes/database-edge-cases.md`.

## 7. Deliberately out of scope

- No wet-lab validation.
- No new database — FungAMR, MARDy, CanDRes and others already exist. The
  proposed contribution is a VCF-centric ploidy-aware interpretation layer,
  not another catalogue; comparative evidence is still required.
- No attempt to resolve source disagreement. Where databases conflict, the
  conflict is reported.

### Future improvement checklist

- [x] Add random‑slope for time in the cohort mixed‑effects model and report bootstrap intervals. (Slope fit reported alongside intercept model; patient-cluster bootstrap CIs in cohort report, 2026-12-15.)
- [x] Increase GATK orthogonal validation to include a third caller (DeepVariant) and recompute concordance. (Done 2026-12-17: four-isolate batch COMPLETE and scored PASS-only in `data/validation/comparative_benchmark.md` §C — GT exact agreement 0.860–0.975, posterior-MAP vs bcftools GT 0.983–0.993, ECE 0.003–0.011.)
- [x] Run 10 000‑permutation negative controls for both atlas Controls and stratify by coverage quartile. (Done 2026-12-15 on partition A as a sensitivity beside the frozen B=1,000 primary: `atlas_negative_controls_A10k.*` Control 1 two-sided p=0.0002, Control 2 p=0.5396 Holm 1.0; coverage-quartile stratification in `atlas_negative_controls_A10k_stratified.*`; GC/gene-density/mappability-matched and spatial-block sensitivities in `atlas_negative_controls_A10k_stratified_gc_matched.*`.)
- [ ] Submit the OSF registration draft (retrospective registration;
      draft finalized 2026-12-15 in `docs/OSF_REGISTRATION_DRAFT.md`,
      requires the author's OSF account). No prospective claim is made
      for any section (author decision 2026-12-15): the A/B atlas is a
      pilot drawn from the 2,449 eligible runs, locked before B; C/D
      and Scott rules were frozen before their outcomes existed
      (recorded in `data/validation/ANALYSIS_DEVIATIONS.md`), and the
      registration documents those freezes retrospectively.
- [x] Publish a conda/micromamba environment file so the exact dependency versions can be reinstalled. (`environment.yml` in repo root.)
- [x] Add a "known‑missing‑data" table to `README.md` and a "future‑work" subsection to `ROADMAP.md`. (Done 2026-12-15: `README.md` §Known missing data; §8 below.)

## 8. Future work — removing each stated scope limit

Each limit below is currently stated scope in `README.md` §Known
limits and the manuscript Discussion. None is claimed as solved.

- **Ford power / Scott MIC.** Ford n = 10 cannot be enlarged (fixed
  published cohort; 80% power only at mean ρ ≈ 0.75), and Scott MIC
  is invariant (100/101 at 0.5 mg/L), so a MIC replication needs a
  different serial cohort with MIC variation, protocolled before
  outcomes are inspected. Scott SMG execution (17 serial cases,
  35 called runs) is the separate tolerance endpoint and is ready
  to run (`examples/scott_buffering_replication.py`) once calling
  for the serial cases completes.
- **Chromosome-level CNV/aneuploidy.** Needs coverage/heterozygosity
  segmentation calibrated on simulated gains and isolates with
  published karyotypes before any chromosome-level claim; until
  then copy number is per-site dosage only.
- [x] **BCF input.** Done 2026-12-16 via the optional `pysam` extra
  (`mycoamr[bcf]`; core stays dependency-light): pysam converts BCF to
  text VCF for the existing parser, with VCF/BCF parity tests including
  a 105,837-variant real-file equivalence check.
- **MARDy/CanDRes adapters.** Implement only from local files with
  recorded provenance and schema-mapping tests; never a silent
  FungAMR-schema substitution.
- **Tolerance modelling and promoter/non-coding interpretation.**
  Both need a phenotype/effect model beyond FungAMR sign and
  validation data; until then tolerance matches are reported as
  novel (not tolerance) and promoter variants as not assessed.
- **Direct head-to-head on zygosity/phase/LOH.** No compared tool
  emits those quantities, so the removing step is a synthetic
  diploid truth benchmark (known zygosity/phase/LOH; comparators
  scored on derived hard states they can represent) plus, for
  ChroQueTas, the assembly-level minimum protocol in
  `notes/chroqueta-scope.md`. FUNGAR presence-only concordance
  and the missed-calls hard-call benchmark remain the current
  comparators.
