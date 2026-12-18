# ChroQueTas assembly-level comparison (minimum protocol, executed)

Protocol: `notes/chroqueta-scope.md` steps 1–4. Labelled as an
assembly-level concordance check only, not a read-backed
zygosity/LOH comparison. The read-level FUNGAR comparison remains
the primary external baseline.

## What ran

- Assemblies (MEGAHIT, from the Kaggle kernel; reused as-is):
  `data/validation/chroqueta_assembly/<run>/megahit/final.contigs.fa`
- ChroQueTas v1.0.1, genome mode, defaults `--min_id 90 --min_cov 75`,
  species `Candida_albicans`, FungAMR formatted DB `db-v0.6.0`.
  Local rerun 2026-12-18 in a conda env (bioconda `emboss` 6.6.0,
  `seqkit` 2.14.0, `miniprot` 0.18-r281, `blast` 2.17.0+, `mafft` v7.526);
  outputs in `data/validation/chroqueta_assembly/local/<run>/`.

The original Kaggle kernel failed on all four isolates: its command
placed `-s Candida_albicans` before `-f <db>`, and ChroQueTas.sh
validates the species against the `$FungAMR` listing at parse time,
so it reported `ERROR: unknown option for '-s/--species'` against the
default DB path. The kernel notebook is fixed (`-f` before `-s`).

## Result: 0 of 44 protein–isolate combinations scored

ChroQueTas screens 11 proteins for *C. albicans* (Cap1, Cdr1, Cyp51,
Erg3, Fur1, Mrr1, Mrr2, Rta2, Squalene_epoxidase, Tac1, Upc2).
In all 4 isolates × 11 proteins its per-protein TSV is the single
line `WARNING: genome contains insertions for <protein> and thus AMR
are not calculated`, and each `AMR_summary.txt` reads "No AMR
mutations found". **Zero mutations are reported, including in the
three fluconazole-resistant isolates.**

## Why: the insertion guard trips on the terminal stop codon

ChroQueTas scores a protein only if `check_InDels_mafft` counts zero
gaps in the reference line of its MAFFT alignment. Its own miniprot
extraction includes the terminal stop (`*`): extracted proteins are
reference length + 1 aa in 10 of 11 cases (Cdr1 +12), each ending in
`*` where the reference proteins have none. The stop aligns as an
insertion, the subject line carries a gap, and scoring is refused
for the whole protein. This is verifiable on the copied outputs:

- SRR1544621 Cyp51: extracted 529 aa vs reference 528 aa; the only
  differences are K143R (position 143: ref K, extracted R) and the
  terminal `*`. blastp: 99.811% identity, 0 gaps, e-value 0.0.
- Extracted Cyp51 residue 143 is K in the susceptible progenitor
  SRR1542425 and R (K143R) in all three resistant isolates
  (SRR1544598, SRR1544616, SRR1544621) — exactly the read-backed
  calls (truth set, Supplementary Table S2). Extraction and
  assembly are correct; scoring never runs.

So the assembly-level concordance is: **no overlapping scored
substitutions exist to compare** — ChroQueTas-as-run (v1.0.1, genome
mode, MEGAHIT assemblies) reports nothing on this cohort, for a
mechanical reason in its extraction/guard interaction, not because
the assemblies lack the alleles.

## Interpretation guardrails

- This is not evidence that ChroQueTas is less accurate on inputs it
  was tested with (its own test genomes may not trip the guard).
  It is a documented failure of this pipeline combination
  (MEGAHIT assembly → miniprot extraction → v1.0.1 insertion guard).
- A proteome-mode diagnostic (stop-stripped extracted proteins as
  `-p` input) was also attempted and produced no per-protein
  outputs (proteome mode expects target-named inputs); not pursued,
  as it deviates from protocol step 2.
- Heterozygous sites (e.g. ERG11 F126L) would in any case be
  represented by a single consensus allele in an assembly; no
  zygosity claim is made in either direction.

## Assembly statistics

| run | contigs | total bp | N50 | max contig | Cyp51 aa143 |
|---|---:|---:|---:|---:|:--:|
| SRR1542425 | 1191 | 14,579,158 | 50,945 | 215,399 | K |
| SRR1544598 | 1110 | 14,555,118 | 58,827 | 310,274 | R |
| SRR1544616 | 1082 | 14,523,461 | 57,668 | 238,352 | R |
| SRR1544621 | 851 | 14,425,873 | 78,761 | 318,281 | R |

Machine-readable version: `chroqueta_assembly_comparison.json`.
