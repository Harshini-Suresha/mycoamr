# Roadmap

Status as of 2026-12-10. Nothing is published; the repository is local only.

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
- [ ] Resolve the reference-version mismatch (`A21-s02-m09-r08`/`r09`)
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

Do these together once §1 is done, not one at a time.

| # | where | what it gives | notes |
|---|---|---|---|
| 1 | **GitHub** (public) | priority, timestamped authorship, outside issues | repo is private/local until §1 lands |
| 2 | **PyPI** | `pip install mycoamr` | name checked free 2026-12-10 |
| 3 | **Zenodo** | a DOI per release, so the software is citable | hooks onto GitHub releases; one-time setup |
| 4 | **Bioconda** | how fungal genomics users actually install | recipe + review; slower |
| 5 | **JOSS** *(optional)* | peer-reviewed, citable software paper (~1,000 words) | not a research paper; decide later |

### Rules for publishing

- Release as **0.1.0**, not 1.0 — signals the API may still move.
- **PyPI version numbers are permanent.** A version cannot be re-uploaded even
  after deletion. Test on TestPyPI first.
- Do **not** publish before the end-to-end path works. A package that installs
  and does nothing is worse than no package.
- FungAMR is CC BY-NC-ND 4.0: **never** ship database content in the
  distribution, in any transformed form. See `notes/source-findings.md` §1.1.

## 3. R access

The library is Python. R users get it through `reticulate`, which is the
standard bridge and needs no second implementation:

```r
library(reticulate)
mycoamr <- import("mycoamr")
calls <- mycoamr$annotate_vcf("isolate.vcf", species = "Candida albicans")
```

A thin R package wrapping this — so the call really is
`library(mycoamr); annotate_vcf(...)` — is a later, cheap addition worth doing
once the Python API has stopped moving. Writing it now would mean maintaining
two interfaces to an API still under design.

Not worth a native R reimplementation: VCF handling, pipeline integration and
the fungal AMR tool ecosystem are all Python.

## 4. Open questions carried from the sources

From `notes/source-findings.md`:

- Locate the ChroQueTas repository — the Landrylab URL 404s.
- Resolve the reference-version mismatch in Scott et al.
  (`A21-s02-m09-r08` vs `-r09`).
- Check whether Scott et al. 2025 has left preprint status before citing.
- Curate or deliberately decline: `Fks1`/`Fks2` (real paralogues in
  *S. cerevisiae*), `Fks1 or Fks2` (curator ambiguity — must not resolve),
  `Pdr1`/`Pdr3`, `Hap1A`/`Hap1B`, `Fcy2J`/`Fcy2L`.
- Decide how to represent promoter variants, which are separate FungAMR
  entries and currently resolve to themselves.

## 5. Deliberately out of scope

- No wet-lab validation.
- No new database — FungAMR, MARDy, CanDRes and others already exist. This is
  the missing *importable library*, not another catalogue.
- No attempt to resolve source disagreement. Where databases conflict, the
  conflict is reported.
