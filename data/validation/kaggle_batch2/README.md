# Kaggle batch 2 VCFs (not tracked)

67 MB across 23 files, excluded by `.gitignore`
(`data/validation/kaggle_batch*/vcf/`). Consequence-annotated VCFs produced on
Kaggle, intermediate to the FungAMR expansion comparison.

`examples/compare_fungar_expansion.py` reads them, so **that comparison cannot
be re-run from a clean clone** without regenerating this directory.

## Regenerating

The accessions are recorded in the comparison's own output under
`data/validation/fungar_expansion/`, which is tracked. Each VCF is
`examples/make_real_vcf.sh` on that accession followed by `bcftools csq`
against the tracked GFF.

## What is tracked instead

`data/validation/fungar_expansion/comparison.md` and `comparison.json` — the
comparison itself, with per-variant provenance.
