# Can a public cohort decide the LOH architecture test?

FungAMR release `FungAMR_070425`, joined to ENA *C. albicans* WGS
runs by `examples/build_fungamr_ena_cohort.py`. CNV and aneuploidy
records are excluded: a whole-chromosome duplication has no locus to
place in a 10 kb window.

- joined runs (SC5314 reference excluded): 63
- **most genes in any single study: 2**
- genes pooled across every study: 4 (Erg11, Erg3, Fks1, Tac1)
- isolates carrying variants in >=2 genes: 19
- isolates carrying variants in >=3 genes: **0**

Plan v1.16 needs at least 3 distinct windows and 10 observations.
**Verdict: no public cohort reaches the registered minimum.**

| study | runs | runs with MIC | genes | gene list |
|---|---:|---:|---:|---|
| PRJNA991137 | 8 | 8 | 2 | Erg11, Fks1 |
| PRJNA926612 | 6 | 6 | 2 | Erg11, Fks1 |
| PRJNA664290 | 5 | 5 | 2 | Erg11, Erg3 |
| PRJNA689765 | 16 | 16 | 2 | Erg11, Tac1 |
| PRJNA893091 | 1 | 1 | 1 | Erg11 |
| PRJNA1264048 | 2 | 2 | 1 | Tac1 |
| PRJNA257929 | 15 | 15 | 1 | Erg11 |
| PRJNA892132 | 5 | 5 | 0 | -- |
| PRJNA613282 | 5 | 5 | 0 | -- |

**Scope.** This covers runs where FungAMR records a resistance variant
*and* an ENA WGS run exists under a matchable strain label. A curated
database's silence is not nature's: isolates may carry variants in more
genes than FungAMR records for them, and runs whose strain labels do not
match are invisible here. The survey bounds what is reachable from the
public archive by this route, not what exists.

## Reproduce

```bash
python examples/survey_multigene_cohorts.py
```
