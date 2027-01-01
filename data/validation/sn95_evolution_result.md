# SN95 fluconazole evolution — result

Scored 2027-01-01 on the complete cohort, 51 of 51 called, per
`sn95_evolution_protocol.md` and its 2026-12-31 amendment. Registered
before any read was fetched; scored once, on the whole cohort.

## Verdict: null on both endpoints

**Primary — genome-wide LOH burden, evolved vs untreated parents.**

| | n | mean burden |
|---|---:|---:|
| evolved | 44 | 0.35745 |
| parents | 3 | 0.35680 |

Difference **+0.00065**, stratified bootstrap 95% CI
**[-0.00132, +0.00383]**, which spans zero. Exact permutation over all
parent sets: one-sided *P* = 0.234 in the selection direction, two-sided
*P* = 0.830. The protocol makes the estimate and interval the result
rather than the *P* alone, and the interval excludes nothing of interest:
the largest effect it tolerates is 0.38 percentage points of the genome.

**Secondary — panel loss of the wild-type copy.** Per-isolate sum of
P(no wild-type copy) over FungAMR-matched calls in *ERG11*, *TAC1*,
*MRR1* and *UPC2*: evolved 0.1002, parents 0.1063. The evolved mean is
**lower** than the parent mean, the opposite of the registered direction;
one-sided *P* = 0.115, two-sided *P* = 0.333.

And the flat statement the secondary was built to make: **no isolate in
the cohort, evolved or parent, carries any panel call at
P(no wild-type copy) > 0.95.** Not one of 47 lineages evolved in
fluconazole lost the wild-type copy at a panel resistance locus. A median
of 2 panel calls was assessed per evolved isolate, so this is not an
absence of calls to assess.

## What the distribution looks like

Evolved burden ranges 0.35344 to 0.41517 with SD 0.00899; the three gated
parents sit at 0.35590, 0.35694 and 0.35756. Six of 44 evolved isolates
exceed every parent, the highest at 0.41517 — about 16% above the parent
level. So there is a small upper tail, and the registered contrast is
nonetheless null because the other 38 sit at the parent value. The tail is
reported because it exists, not as a finding: no tail analysis was
registered and none is claimed.

The uniformity is itself worth stating. Roughly 35.6% of covered windows
sit in an LOH tract in *every* isolate including the untreated parents,
which is the SN95 background's own LOH landscape rather than anything
selection produced.

## Isolates dropped by the gate

`SRR36652814` (parent), `SRR36652825`, `SRR36652883`, `SRR36652889`.
Published here as the amendment requires. Three parents and 44 evolved
isolates clear the gate, against the amendment's floor of 3 and 30, so the
endpoint is evaluable.

**A correction to the launch record.** `sn95_evolution_launch.md` described
`SRR36652893` as failing on a 30x mean-depth line. That was a proxy, not
the registered gate. The protocol gates on coverage — 95% of the genome at
>=10x over >=80% of each 10 kb window — and SRR36652893 passes it at
1405 of 1427 windows despite 18.28x mean depth. The scorer applied the
registered gate, which is why 44 evolved isolates are gated here and 43
were counted there. The registered gate governs.

## What this does and does not establish

It does not test the MIC prediction: this cohort has no per-lineage MIC,
which `new_cohort_screen.md` recorded before the run was launched. What it
tests is the mechanistic step upstream — whether fluconazole selection
drives loss of the wild-type copy — and the answer here is that it did
not, at these four loci, in these lineages, at 0.7 µg/mL.

The load-bearing limitation is that **we cannot show these lineages became
resistant.** Without per-lineage MICs, a null on mechanism is consistent
with selection having produced no resistance to explain. That is a limit
of the cohort, it was known and recorded before scoring, and it is not
resolved by this result.
