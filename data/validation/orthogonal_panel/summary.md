# Orthogonal caller concordance — resistance panel intervals

Callers: bcftools (primary cohort pipeline), FreeBayes, GATK 4.6.2.0
HaplotypeCaller. Scope: `data/validation/panel_intervals.bed`
(14 panel genes ±2 kb, `examples/make_panel_intervals.py`), via
`examples/orthogonal_validation.py --intervals`. Seven BAMs: the
four retained batch-4 isolates, SC5314, and the two
heterozygosity-extreme isolates added 2026-12-15 from batch5
(SRR1554310, SRR1554304), extending the panel to the
heterozygosity tails the original five did not cover.

## Pooled

| comparison | shared sites | exact-genotype rate (shared) | AF Spearman (mean, range) |
|---|---|---|---|
| freebayes_vs_gatk | 3798 | 0.9932 | 0.969 (0.893–0.994) |
| primary_vs_freebayes | 3800 | 0.9947 | 0.946 (0.884–0.987) |
| primary_vs_gatk | 5118 | 0.9959 | 0.930 (0.884–0.976) |

## Per isolate (primary vs GATK)

| run | primary sites | GATK sites | shared | exact rate | AF Spearman |
|---|---|---|---|---|---|
| SRR1542425 | 888 | 925 | 789 | 1.0000 | 0.884 |
| SRR1544598 | 639 | 659 | 570 | 0.9982 | 0.929 |
| SRR1544616 | 647 | 662 | 571 | 1.0000 | 0.948 |
| SRR1544621 | 493 | 512 | 434 | 1.0000 | 0.948 |
| SRR1554304 | 1367 | 1471 | 1232 | 0.9862 | 0.976 |
| SRR1554310 | 1112 | 1139 | 966 | 0.9969 | 0.921 |
| SRR1635038 | 623 | 659 | 556 | 1.0000 | 0.901 |

Exact-genotype agreement on shared sites is at or near 100% for
most comparisons; per-isolate discordance is in the table above.
Caller-only sites are more numerous for FreeBayes, which also
calls systematically fewer heterozygotes in panel regions; those
sites are reported in the per-run `concordance.json` files and
are not treated as agreement or disagreement here. This is
caller concordance in panel regions, not a comparison of
resistance interpretation. DeepVariant remains pending on Linux
(see `data/validation/README.md` §orthogonal).
