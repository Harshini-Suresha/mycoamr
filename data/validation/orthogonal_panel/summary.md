# Orthogonal caller concordance — resistance panel intervals

Callers: bcftools (primary cohort pipeline), FreeBayes, GATK 4.6.2.0
HaplotypeCaller. Scope: `data/validation/panel_intervals.bed`
(14 panel genes ±2 kb, `examples/make_panel_intervals.py`), via
`examples/orthogonal_validation.py --intervals`. Five BAMs: the four
retained batch-4 isolates plus SC5314. Primary heterozygous counts
in panel regions span 303–822 across isolates, including the
LOH-reduced resistant isolate 3795.

## Pooled

| comparison | shared sites | exact-genotype rate (shared) | AF Spearman (mean, range) |
|---|---|---|---|
| freebayes_vs_gatk | 2160 | 0.9995 | 0.979 (0.967–0.992) |
| primary_vs_freebayes | 2168 | 0.9995 | 0.950 (0.914–0.971) |
| primary_vs_gatk | 2920 | 0.9997 | 0.922 (0.884–0.948) |

## Per isolate (primary vs GATK)

| run | primary sites | GATK sites | shared | exact rate | AF Spearman |
|---|---|---|---|---|---|
| SRR1542425 | 888 | 925 | 789 | 1.0000 | 0.884 |
| SRR1544598 | 639 | 659 | 570 | 0.9982 | 0.929 |
| SRR1544616 | 647 | 662 | 571 | 1.0000 | 0.948 |
| SRR1544621 | 493 | 512 | 434 | 1.0000 | 0.948 |
| SRR1635038 | 623 | 659 | 556 | 1.0000 | 0.901 |

Exact-genotype agreement on shared sites is at or near 100% for
every comparison (2 discordant genotypes in isolate 3731).
Caller-only sites are more numerous for FreeBayes, which also
calls systematically fewer heterozygotes in panel regions; those
sites are reported in the per-run `concordance.json` files and
are not treated as agreement or disagreement here. This is
caller concordance in panel regions, not a comparison of
resistance interpretation. DeepVariant remains pending on Linux
(see `data/validation/README.md` §orthogonal).
