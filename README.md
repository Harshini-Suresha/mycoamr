# mycoamr

Ploidy-aware annotation of fungal antimicrobial resistance variants.

> **Status: early development.** The data model and zygosity logic exist and
> are tested. Database adapters, VCF reading, annotation, panels and reporting
> are not yet implemented.

---

## Why

Every existing fungal AMR tool is a command-line pipeline, a workflow, or a web
portal. None is an importable library, and most handle diploidy badly:

| Tool | Form | Heterozygosity |
|---|---|---|
| ChroQueTas | shell script | limited — needs assemblies |
| FUNGAR | CLI | — |
| TheiaEuk | WDL workflow | haploid calling only |
| MycoSNP-NF | Nextflow | haplotype-aware |
| Pathogenwatch | GUI + CLI | cannot detect heterozygous variants |
| FunResDB | web portal | unable to handle heterozygosity |

*Candida albicans* — 68% of FungAMR's entries — **has no known haploid or
homozygous form**. Clinical isolates carry a heterozygous SNP roughly every 267
bases. Calling it as haploid is not a simplification; it is wrong by
construction.

And the zygosity state itself carries the phenotype. A **heterozygous** ERG251
nonsense variant drives azole tolerance in a clinical bloodstream isolate,
while **homozygous** ERG251 loss of function causes impaired biofilm formation
and reduced virulence. Collapsing het to hom does not lose precision — it can
invert the meaning of the call.

## What it does

`mycoamr` starts where variant calling ends and stops before clinical
interpretation. It is a layer, not a pipeline.

```python
import mycoamr as ma

db     = ma.databases.load("fungamr")
sample = ma.read_vcf("isolate_120.vcf", species="Candida albicans", ploidy=2)
calls  = ma.annotate(sample, db)

calls.heterozygous()   # the subset other tools collapse, drop or never see
calls.novel()          # variants no database describes — a real result
calls.provenance()     # audit trail, for ISO verification
```

Each step is independently callable and testable. That modularity is not
aesthetic: ISO-standard verification by clinical laboratories requires it.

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

## Install

```bash
pip install -e ".[dev]"
pytest
```

## Licensing

The code is MIT. **The databases are not.** FungAMR is CC BY-NC-ND 4.0 — the
NoDerivatives term means a normalised copy must not be redistributed, so
`mycoamr` fetches it at runtime and transforms in memory rather than bundling
a derived copy. See [`LICENSE`](LICENSE).

## References

- Bédard et al. 2025, *Nature Microbiology* — FungAMR.
  doi:10.1038/s41564-025-02084-7
- Scott et al. 2025, bioRxiv 2025.10.27.684856 — serial bloodstream isolates,
  ERG251 tolerance. **Preprint; check status before citing.**
- *Microbial Genomics* 2026;12(5):001710 — review of fungal AMR databases and
  tools.
