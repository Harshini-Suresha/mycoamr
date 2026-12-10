# Changelog

Notable changes to `mycoamr`. Dates are the date of the change, not of a
release; nothing has been released yet.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project will follow [Semantic Versioning](https://semver.org/) from
its first release.

## [Unreleased]

Nothing is published yet: no PyPI release, no tag, no public repository. The
version in `pyproject.toml` is `0.0.1.dev0` and the API should be treated as
unstable.

### Added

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
- `mycoamr.benchmark` — truth-set scoring, caller concordance, and synthetic
  read/LOH simulation. The truth set includes susceptible negatives, and a
  resistance match whose database records conflict on direction is not
  counted as asserted resistance; a heterozygous-evidence gap is reported
  but does not erase an otherwise asserted call.
- `examples/evaluate_truth_set.py`, `examples/orthogonal_validation.py` and
  `examples/synthetic_calibration.py` expose those checks as runnable steps.
- The cohort notebook keeps BAMs for four truth-set isolates (`KEEP_BAMS`),
  so read-backed phasing and orthogonal calling can be run on them.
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
- Aneuploidy and copy number are not modelled. For *C. neoformans* that
  excludes more than half of FungAMR's content for the species.
- Tolerance, as distinct from resistance, is not modelled.
- Promoter and non-coding variants are recognised but not interpreted; see
  `notes/source-findings.md`.
