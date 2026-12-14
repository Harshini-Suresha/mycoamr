# FungAMR edge-case decisions

Database: FungAMR `FungAMR_070425`, loaded through
`src/mycoamr/databases/fungamr.py`.
Load report: 35,792 rows, 35,791 loaded, one row skipped for an unparseable
confidence, zero unparseable mutation fields; 40,398 expanded records across
95 species.

The expansion from rows to records is expected: one source row can describe
several genes or several mutations, and each is indexed separately.

## Decision table

| Edge case | Release evidence | Current behaviour | Decision | Consequence |
|---|---|---|---|---|
| ERG251 | 0 records in 95 species | ERG251 is in the *C. albicans* panel, so calls are reported as novel in a panel-only gene; they never match a resistance record | Keep ERG251 as a database blind spot, not a resistance assertion | A heterozygous ERG251 variant can be reported as novel with zygosity; it cannot be called resistant from FungAMR. Scott et al. 2026 shows why this matters: heterozygous ERG251 W145* drives azole tolerance without changing MIC. |
| Promoter variants | 36 records; all `Indels`; genes `PbCyp51 promoter` (15), `Mfs1 promoter` (8), `Cyp51 promoter` (7), `Cyp51A promoter` (6); no *C. albicans* rows | `_is_feature` keeps promoter/terminator tokens separate from coding genes; the VCF substitution path does not emit promoter structural tokens | Do not collapse promoter records into coding genes; do not infer promoter insertions from coding VCF calls; report promoter variants as not assessed | No false-negative claim. A coding CYP51 substitution cannot silently inherit a promoter TR record, and a promoter TR will not be counted as a coding hit. |
| Structural changes | 898 CNVs, 1,548 tandem repeats, 642 indels, 478 loss-of-function, 51 other records | Parsed into `StructuralChange` with the raw token preserved; the substitution matcher does not produce or look up these tokens | Retain for database audit/context; do not score structural records in the cohort comparison | Structural FungAMR rows are not evidence for or against any isolate in the current read-based analysis. |
| Aneuploidy / CNV | 244 chromosome-like records across 7 species; 92 in *C. albicans*; examples `Chr3x3`, `Chr(i(5R))`, `Chr3/Chr5/Chr7` with `Trisomy`; 222 *C. albicans* structural records total | `is_aneuploidy_record` keeps chromosome tokens out of the gene index (`ResistanceIndex.aneuploidy_records`=92 for *C. albicans*). Gene-level structural rows remain indexed but cannot match a substitution. No CNV/aneuploidy caller is run | Do not map LOH to CNV or aneuploidy; keep LOH as a separate read-backed observation; make no structural-resistance claim | The analysis does not call CNV, aneuploidy or isochromosomes. LOH is not a FungAMR term: the database has no LOH tokens. |
| Paralogue ambiguity | `Fks1 or Fks2` has 4 records (S629P, anidulafungin, *Nakaseomyces glabratus*); direct `Fks1` S629P has 108 records; `Pdr1` has 1,352 records and `Pdr3` 34, with no disjunctive token | The disjunctive FKS token is indexed under both genes. `AMBIGUOUS_GENE_ATTRIBUTION` is attached only when every record for the locus comes from the ambiguous token; one direct attribution clears it. Gene canonicalisation is species-scoped; no rule merges Pdr1 and Pdr3 | Preserve the ambiguity rather than picking a paralogue. Keep Pdr1 and Pdr3 distinct. A direct Fks1 record outranks an ambiguous one. | `Fks1 or Fks2` S629P can match, but the caveat says the source did not decide which paralogue carried it. Pdr1/Pdr3 are never silently merged. |

## Combination records

5,502 expanded records carry `co_mutations`; these are rows whose evidence
depends on other mutations. The matcher checks that the partners are present
in the same gene before applying the record. If they are absent, the record
is retained as `requires_more` and the call gets
`COMBINATION_INCOMPLETE` (the enum value is `combination_incomplete`).

The canonical case is *Aspergillus fumigatus* Cyp51A: TR34 and L98H are weak
or absent alone and strong together. Flattening the row into two independent
records would overstate each one. The current behaviour is a decision to
under-call rather than over-call.

## Confidence and conflicting evidence

The one skipped row has no usable confidence. Records with a negative
confidence are sensitivity evidence, not resistance evidence; the report keeps
the two directions separate. If a locus has both directions, the call carries
`CONFLICTING_EVIDENCE` and both records remain visible. Settlement by picking
the stronger score would hide a real disagreement in the source.

## Stop codons and synonymous changes

Two related notation issues are preserved rather than normalised:

- 514 records use `X` for a stop; no records use `*`. The parser keeps both
  tokens, so a VCF consequence written with `*` would not automatically match
  a database record written with `X`.
- 151 records are synonymous (`G89G`) and are preserved as substitutions.

No current cohort call is a stop-gained variant, so this does not affect the
reported analysis. If stop-gained matching becomes important, the safe fix is
to try both stop spellings at lookup time while preserving the source token in
the output. Do not normalise the stored token, because the raw notation is part
of the provenance.

## What is deliberately not done

- No structural-variant caller, CNV caller, aneuploidy caller or assembly
  step. Those inputs are not present.
- No promoter-specific scoring.
- No LOH database lookup; LOH is computed from the VCF and reported as a
  read-backed state.
- No attempt to convert a novel ERG251 or MRR1 variant into a resistance call
  from gene identity alone.

## Reproduce the counts

```bash
.venv/bin/python - <<'PY'
from collections import Counter
from mycoamr.databases import fungamr
from mycoamr.model import StructuralChange
from mycoamr.panels.genes import is_aneuploidy_record

records, report = fungamr.load()
print(report)
print(Counter(r.mutation_type.value for r in records))
print("ERG251", sum("ERG251" in r.gene.upper() for r in records))
print("promoter", sum("promoter" in r.gene.lower() for r in records))
print("aneuploidy", sum(is_aneuploidy_record(r.gene) for r in records))
print("structural kinds", Counter(
    r.mutation.kind for r in records if isinstance(r.mutation, StructuralChange)
))
PY
```
