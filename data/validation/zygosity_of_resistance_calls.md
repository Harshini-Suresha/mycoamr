# Zygosity of resistance-gene calls in *Candida albicans*

How often does a resistance-gene variant call carry zygosity information that a
presence/absence annotation would discard?

**68.6% of resistance-gene calls are heterozygous** (95% CI 64.8% to 72.4%),
across **81 isolates** and **7,141 calls**, with the isolate as the unit of
independence.

| statistic | value |
|---|---|
| isolates | 81 (0 failed) |
| resistance-gene calls | 7,141 |
| heterozygous calls | 4,743 |
| mean het fraction (per isolate) | **68.6%** |
| median | 65.3% |
| sd across isolates | 17.2% |
| 95% CI | 64.8% to 72.4% |
| range | 33.7% to 96.2% |

Pooling all calls and ignoring clustering gives 66.4%. That interval would be
too narrow, because calls within an isolate are not independent, so it is recorded but
not used for inference.

## By cohort

| cohort | n | mean | range |
|---|---|---|---|
| `data/batch4` | 4 | 87.2% | 69.1% to 96.2% |
| `data/matched_substitution` | 26 | 77.4% | 44.4% to 95.9% |
| `data/mctaggart2020` | 4 | 70.6% | 63.2% to 78.2% |
| `data/coste2007` | 9 | 66.5% | 34.0% to 93.8% |
| `data/validation/kaggle_repair2` | 3 | 65.0% | 56.4% to 76.0% |
| `data/validation/kaggle_batch2` | 11 | 63.2% | 55.7% to 90.1% |
| `data/validation/kaggle_batch1` | 12 | 59.8% | 55.3% to 82.4% |
| `data/validation/kaggle_batch3` | 12 | 59.1% | 33.7% to 88.3% |

## Method validation

Re-annotating `SRR1542425` with this invocation reproduced the committed artifact
exactly - hom_alt 2, het 77, unknown 1, n 80 - so this measures the same thing the
existing per-isolate annotations measured.

## Caveats

- These cohorts were assembled for the buffering analyses, so they over-represent
  azole-exposed and serially sampled isolates. **This is not a random sample of
  *C. albicans*.**
- *C. albicans* is constitutively heterozygous at 3.2-9.9 het SNPs/kb genome-wide, so a
  high fraction follows from the organism's biology. **This is not enrichment at
  resistance loci and must not be presented as such.** The point is that the
  representation mismatch is structural rather than incidental.
- `data/batch4`, the four isolates an earlier draft relied on, is the **most**
  heterozygous cohort of the eight at 87.2%. The four-isolate figure of 87% was not
  representative, and the honest number is the one above.
