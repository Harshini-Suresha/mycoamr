# Capability cases: what bulk AMR tools cannot express

Evidence artifact: `data/validation/capability_cases.json`  
Reproducer: `examples/capability_cases.py`  
Related logs: `data/validation/compare_patient9.log`,
`data/validation/compare_patient9_phased.log`,
`data/validation/compare_patient42_phased.log`,
`data/validation/phased/*.recovery.md`

These cases are illustrative, not accuracy estimates. They show states that a
single-isolate mutation list, FUNGAR or an assembly-based caller cannot
represent without additional analysis. The two patients are from Ford et al.
2015 (eLife, doi:10.7554/eLife.00662).

## Summary

| Capability | Patient 9 (1002 -> 3795) | Patient 42 (3731 -> 3733) |
|---|---|---|
| MIC | 0.125 -> 128 µg/mL | 256 -> 256 µg/mL |
| ERG11 resistance calls | K143R hom_alt, F126L het | K143R hom_alt, F126L het |
| Derived buffering state | 1 unbuffered, 1 buffered | 1 unbuffered, 1 buffered |
| Acquired vs shared | Both ERG11 calls acquired; MRR1/CDR1/CDR2 LOH acquired | All ERG11 calls and MRR1/CDR1/CDR2 LOH shared |
| Transition headline | 0 -> 1 unbuffered; 1 acquired already unbuffered | 1 -> 1 unbuffered; 0 acquired |
| Phase | 18 genotypes phased; CDR1/FCY1/FKS1 cis; CDR2/FCY2/MRR1/TAC1 unresolved | 14 + 14 genotypes phased; FCY1/FKS1 cis; FCY2/TAC1 unresolved |
| Why it matters | Two resistance mutations, but only one is unbuffered; LOH exposes an uncurated MRR1 variant | Same mutation pattern with no MIC change; a single-isolate view would over-read shared LOH as acquired |

## Case 1: wild-type buffering and LOH exposure in patient 9

Patient 9 is the strongest case: fluconazole MIC rose from 0.125 to 128 µg/mL,
and the later isolate gained two curated ERG11 resistance substitutions.

| Locus | 1002 | 3795 | Derived state | Evidence |
|---|---|---|---|---|
| ERG11 K143R | absent | hom_alt, AF 1.00 | acquired, unbuffered | curated resistance; `combination_incomplete`, `conflicting_evidence` |
| ERG11 F126L | absent | het, AF 0.50 | acquired, buffered | curated resistance; `heterozygous_evidence_gap` |
| MRR1 Q350L | absent | hom_alt, AF 1.00 | LOH-exposed | novel in FungAMR; `homozygous_by_loh`; in acquired Chr3R LOH |
| MRR1 S757P | absent | het, AF 0.51 | buffered, in LOH | novel in FungAMR; `in_loh_tract` |

The transition report for this pair:

```text
2 resistance mutation(s) compared; 0 -> 1 unbuffered; 0 lost a buffer;
1 acquired already unbuffered; 2 not comparable
```

The two ERG11 calls have different biological states. K143R arrived
homozygous, so no wild-type copy remains at that codon. F126L arrived
heterozygous, so a wild-type ERG11 copy still remains. A mutation-count report
sees two ERG11 resistance mutations; a buffering-aware report sees one
unbuffered and one buffered. Neither state can be inferred from the mutation
names alone.

The LOH pattern is locus-specific, not genome-wide. In the later isolate,
MRR1, CDR1 and CDR2 lie in an acquired Chr3R LOH tract, while ERG11 and TAC1
do not. MRR1 Q350L is homozygous inside that tract and is flagged
`homozygous_by_loh`; MRR1 S757P is heterozygous inside the same tract and is
flagged `in_loh_tract`. FungAMR does not curate either MRR1 substitution, so a
database-only report would dismiss them as novel/VUS. Ford et al. independently
reported a persistent Chr3R LOH associated with a homozygous MRR1 mutation in
this patient, which supports the LOH context even though the exact Q350L
identity is not asserted here.

What the other tools can say:

- **VCF / bcftools csq:** `ERG11 K143R` has GT `1/1`; `ERG11 F126L` has GT
  `0/1` and AF 0.50. The file carries the raw genotype and allele fraction, but
  no LOH tract, no phase and no derived buffered/unbuffered state. A naive
  "count resistance mutations" filter reports 2.
- **FUNGAR:** reports K143R with 56 reads/48 pairs and F126L with 11 reads/11
  pairs. The retained output does not state that F126L is heterozygous, that
  it retains a wild-type copy, or that the MRR1 variants are inside an
  acquired LOH tract.
- **ChroQueTas:** requires an assembled consensus genome, not reads. An
  assembly can report that a variant is present, but it cannot report AF 0.50,
  the retained wild-type copy, or the LOH tract state; a heterozygous site may
  be collapsed to one allele during assembly. This is an input-level
  limitation, not a measured ChroQueTas run.

Impact: the patient has a 1024-fold MIC increase, but the number of
*unbuffered* resistance alleles is one, not two. Reporting "two ERG11
resistance mutations" overstates the fixed resistance burden; reporting only
one loses the buffered F126L allele that could become exposed later. The
MRR1 case shows the same problem for an uncurated variant: presence/absence
calling misses that LOH has already removed the wild-type copy.

## Case 2: patient 42 is a no-change control

Patient 42 has the same ERG11 pair in both isolates and no MIC change
(256 -> 256 µg/mL).

| Locus | 3731 | 3733 | Interpretation |
|---|---|---|---|
| ERG11 K143R | hom_alt, AF 0.99 | hom_alt, AF 0.99 | shared, unbuffered |
| ERG11 F126L | het, AF 0.36 | het, AF 0.36 | shared, buffered |
| MRR1 Q350L | hom_alt, AF 1.00, in LOH | hom_alt, AF 1.00, in LOH | shared LOH background |
| MRR1/CDR1/CDR2 loci | in LOH | in LOH | shared background |

The transition report is `1 -> 1 unbuffered; 0 lost a buffer`, and the paired
comparison says `CALLS GAINED: none`.

A single-isolate report on either 3731 or 3733 would see two ERG11 resistance
mutations, MRR1 Q350L homozygosity and LOH at MRR1/CDR1/CDR2. Without the
progenitor, that pattern could be read as acquired LOH-driven resistance. The
paired comparison labels the LOH and mutations as shared background and finds
no acquisition. This is the specificity control: LOH presence alone is not
evidence of resistance evolution, and the same mutation pattern can be stable
in one patient and acquired in another.

Impact: this is why the unit of analysis is a pair, not a genome. A method that
reports LOH or homozygosity without a matched progenitor cannot distinguish
shared ancestry from acquired exposure.

## Case 3: phase and explicit unresolved ambiguity

Read-backed phasing was run on the four BAMs. The real recovery tables show
both resolution and its limits:

| Isolate | Genotypes phased | Resolved cis | Unresolved genes |
|---|---:|---|---|
| 1002 | 18 | CDR1, FCY1, FKS1 | CDR2, FCY2, MRR1, TAC1 |
| 3731 | 14 | FCY1, FKS1 | FCY2, TAC1 |
| 3733 | 14 | FCY1, FKS1 | FCY2, TAC1 |
| 3795 | 10 | none | FCY2, TAC1 |

All resolved pairs were cis. No natural trans pair was resolved in these four
isolates. The important capability is not that trans was observed; it is that
the tool reports **unresolved** when the reads do not span the pair, rather
than silently assuming cis or trans. For 1002, MRR1 has five heterozygous
coding variants and remains unresolved; a VCF-only report has no way to say
whether a wild-type copy remains.

Why the unresolved state is common: the fragment-length reach is finite. For
1002 the median fragment is 162 bp and the 90th percentile is 288 bp; for 3795
it is 178/323 bp. Pairs farther apart than the fragment reach cannot be
phased from these short reads. That is a property of the library, not a
failure of the method, and the report says so.

### Constructed trans control

No natural trans pair was available, so a constructed control demonstrates the
state the tool can represent. Both isolates have one heterozygous ERG11
variant, so the variant list is identical; only the phase changes from cis to
trans.

```text
1 resistance mutation(s) compared; 0 -> 1 unbuffered; 1 lost a buffer
mechanism: second mutation in trans; no wild-type copy remains
```

A VCF/FUNGAR/ChroQueTas comparison would see no change: the genotype is
heterozygous in both isolates and the mutation is present in both. Only phase
turns the second state into "no wild-type copy remains." This is a
constructed unit-level control (`tests/test_transitions.py::TestPhaseMakesTransVisible`),
not clinical evidence; it is included because the four BAMs did not yield a
natural trans pair.

## Tool capability matrix

| State | VCF/csq | FUNGAR | ChroQueTas | mycoamr |
|---|---|---|---|---|
| Per-site GT/AF | yes | read/pair support only | no (consensus assembly) | yes |
| LOH tract / LOH exposure | no | no | no | yes |
| cis/trans phase | only when the VCF is phased; usually unphased | no | no | read-backed; unresolved reported explicitly |
| Buffered vs unbuffered resistance allele | derived manually | no | no | yes |
| Shared vs acquired in a patient | no; needs a pair | no | no | yes, paired design |
| Novel variant in a resistance gene with LOH context | no | no | no | yes, flagged as novel plus LOH state |

The VCF row is deliberately fair: VCF can encode GT and AF. The gap is the
derived state, not the existence of the genotype field. FUNGAR and ChroQueTas
are optimized for mutation presence; they do not claim to solve zygosity,
phase or LOH.

## Caveats

- These are two illustrative patients, not a cohort estimate. The patient 42
  control has stable MIC, so it cannot establish that the shared ERG11 pair
  causes its resistance.
- MRR1 Q350L and S757P are not FungAMR-curated. They are used to show LOH
  exposure and database blind spots, not as independent resistance evidence.
- No natural trans pair was resolved; the trans case is constructed.
- ChroQueTas was not run on assemblies for this note. Its limitation is
  inferred from its documented assembly input and its published coding-only
  scope; it is not a measured ChroQueTas accuracy result.
- FUNGAR was run on four isolates only. Its combined read/pair support does not
  report AF, phase or LOH; this is a statement about the retained output, not
  a claim that no FUNGAR mode can ever emit allele counts.
- The case studies show interpretability, not clinical utility. Prospective
  testing is still needed.

## Reproduce

```bash
.venv/bin/python examples/capability_cases.py

.venv/bin/python examples/compare_isolate_pair.py \
  data/batch4/vcf/SRR1542425.csq.vcf.gz \
  data/batch4/vcf/SRR1544621.csq.vcf.gz 1002 3795

.venv/bin/python examples/compare_isolate_pair.py \
  data/batch4/vcf/SRR1544598.csq.vcf.gz \
  data/batch4/vcf/SRR1544616.csq.vcf.gz 3731 3733

.venv/bin/python examples/phase_recovery.py \
  data/batch4/vcf/SRR1542425.csq.vcf.gz \
  data/validation/phased/SRR1542425.phased.vcf
```

The JSON writes the transition counts, per-locus calls, LOH states and phase
summaries used above.
