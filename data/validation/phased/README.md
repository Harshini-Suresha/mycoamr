# Phased VCFs (not tracked)

94 MB in four VCFs, excluded by `.gitignore`
(`data/validation/phased/*.vcf`). These are intermediate alignment-and-phasing
products, not results, and are too large to carry in the repository.

`examples/capability_cases.py` reads them, so **a clean clone cannot re-run
the capability cases** until they are regenerated.

## Which accessions, and what is tracked

The four are `SRR1542425`, `SRR1544598`, `SRR1544616` and `SRR1544621`, part
of the Ford et al. (2015) cohort, and they appear in the tracked
`data/cohort-run.log` and `data/batch4/mycoamr-ford-2015-cohort-bams.log`.

The VCFs are the only thing missing. Everything beside them in this directory
**is** tracked — each accession's `.log`, `.report.txt` and `.recovery.md` —
and the reports carry the provenance that matters: species and declared
ploidy, the database version (`fungamr FungAMR_070425`), the zygosity windows
used, and the citation they come from. So the published numbers can be
checked against a recorded state without rebuilding anything.

Each VCF is `examples/make_real_vcf.sh` on the accession, then phased. Expect
several hours per accession, dominated by the download.

## One narrower gap

The aggregate output, `data/validation/capability_cases.json`, holds only
`generated_utc`, `species`, `note`, `pairs` and `synthetic_trans` — no
accession, sample or run identifier anywhere in it. The per-case reports
beside it do carry that, so the information is not lost, but the aggregate
does not name its own inputs the way the project's other validation outputs
do. Adding it there is the correct fix and has not been done.
