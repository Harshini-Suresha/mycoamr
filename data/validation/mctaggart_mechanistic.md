# McTaggart 2020 mechanistic deep-dive (post hoc, descriptive)

Generated 2026-12-16 from the four called VCFs in `data/mctaggart2020/vcf/`
with `annotate_vcf(buffering=True, zygosity_posterior=True, loh=True,
coverage_path=<run>.cov.bed)`. This is a post hoc descriptive analysis of
the two v1.6 series, written after the combined primary (ρ = 0.053,
p = 0.873) was computed; it does not change any pre-registered endpoint.
It explains *why* the hard-count deltas are −1 and 0 despite 512× and
128× MIC rises, at locus level.

## PA2062 (SP2512 MIC 2 → SP2683 MIC 256): acquired homozygous ERG3 A255T

- Baseline called VCF: no A255T variant at ERG3 (chr pos 992020); ERG3
  carries only A351V het (novel, P(no WT) ≈ 0.0001) among panel calls.
- Endpoint called VCF: ERG3 A255T **hom_alt, AF 1.0000 (0 ref / 99 alt),
  P(no wild-type copy) = 1.0**, annotated `novel=true`, `n_records=0`
  (no FungAMR resistance record matches it).
- Matched ERG11 calls are unchanged in state: E266D het AF 0.61 → 0.57,
  D116E het AF 0.36 → 0.63, both with heterozygous-evidence gaps;
  P(no WT) ≈ 0.10 in both isolates (LOH-posterior driven).
- Cohort Δhard = 0 because the pre-registered count only includes
  database-matched resistance calls. The resistance-associated change
  mycoamr *does* report — an acquired, already-unbuffered ERG3 allele —
  is novel to the database. This is the Ford patient-9 route (acquired
  unbuffered, not buffered-then-lost), at a locus the matched-count
  endpoint cannot see.
- Note on provenance: McTaggart et al.'s Table 4 (as transcribed in
  `data/mctaggart2020_cohort.tsv`) lists ERG3:A255T against this pair;
  in the called VCFs it is present only in the endpoint isolate.

## PA0188 (SP0206 MIC 0.5 → SP0369 MIC ≥256): no new matched variant

- Baseline already carries ERG11 E266D **hom_alt, AF 1.0, P(no WT) ≈ 1.0**
  (best confidence 8, `conflicting_evidence`) at MIC 0.5 µg/mL, plus
  V488I/D116E hets. Endpoint matched set is the same three alleles;
  E266D reads AF 0.973 with `zygosity_unknown`, P(no WT) 0.9995.
- P(no WT) on the two hets rises 0.052 → 0.104 (LOH posterior), giving
  Δexpected +0.102 against Δhard −1 (the baseline hom call drops out of
  the hard count when its genotype reads unknown in the endpoint).
- Consistent with McTaggart et al.'s report of no nonsynonymous
  azole-gene mutation in the endpoint: the MIC rise enters through a
  route outside matched panel mutations. The instrument's contribution
  here is negative evidence at locus level — the matched set is
  unchanged — which bounds what a database-matched unbuffered count
  can explain in this series.

## Scope lesson (for manuscript Discussion)

The combined null (ρ = 0.053) is not evidence that zygosity acquisition
is irrelevant: in PA2062 it happened (ERG3, homozygous from arrival,
P = 1.0) but outside the database-matched count. In PA0188 it did not
happen at matched loci at all. A database-matched hard count conflates
"no zygosity change" with "change at an unmatched locus" — a stated
limit of the endpoint, now demonstrated on independent data rather
than asserted. Panel-gene AF-band counts (fraction of panel variants
with AF in ~1/3 or ~2/3 bands: PA0188 8.4% → 14.0%, PA2062 12.5% → 9.9%)
are descriptive only and are not chromosome-level CNV inference.
