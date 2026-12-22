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

## Can the 15 ambiguous numeric labels be recovered? No, and they may be worse than ambiguous

Asked on 2026-12-22, because 15 of the 63 usable runs -- a quarter of the
cohort -- are withheld as `ambiguous_numeric_label`, and recovering them
would be the cheapest real increase in *n* available to the
matched-substitution endpoint, whose design sensitivity says it can only
detect an increment 3.5 times the one observed.

The route tried was FungAMR's `pubmed_ids`: if a record's PubMed ID
identified the study a bare numeric strain token came from, "21" could be
scoped to one BioProject and matched there. **It does not.** The same PubMed
IDs appear across different studies:

| study | pubmed_ids seen |
|---|---|
| PRJNA926612 | 15380275, 18591282, 18955538, 20145084 |
| PRJNA991137 | 15380275, 18591282 |
| PRJNA893091 | 9228762 |

15380275 and 18591282 are carried by runs in **both** PRJNA926612 and
PRJNA991137, so the identifier does not separate them and the ambiguity
survives.

The attempt turned up something sharper than the failure. Those PubMed IDs
are old -- 9228762, 15380275 and 18591282 are from 1997, 2004 and 2008 --
while the deposits they are attached to are recent, with SRR23/SRR25
accessions. The identifiers point to the papers that first *described the
mutations*, not to the cohorts these runs come from. A bare token "21" in a
FungAMR record sourced from a 2004 paper is therefore being matched to
sample alias "21" in a 2023 BioProject on the strength of the number alone.

**That is most likely a false match rather than an ambiguous one.** Two
different runs illustrate it directly: SRR23500626 (alias 21, PRJNA926612)
and SRR25130076 (label 21, PRJNA991137) both matched a strain numbered 21,
in different studies, on the same pair of PubMed IDs. At most one can be
right and both may be wrong.

So the flag is not merely conservative, it may be charitable, and the right
treatment is the current one: these runs stay out. The survey's scope
paragraph above says a curated database's silence is not nature's; this adds
that a curated database's *numbering* is not an identifier. Recovering them
needs a study-level strain manifest from the depositing authors, not more
inference from what is published.
