# ChroQueTas scope decision

**Update 2026-12-16:** the minimum protocol below is now implemented as a
queued Kaggle kernel (`kaggle/chroqueta_assembly/`: ENA fetch of the four
batch4 isolates, MEGAHIT assembly, ChroQueTas v1.0.1 with
`--min_id 90 --min_cov 75`; per-isolate failure isolation, assembly stats
reported). It is in `kaggle/queue_all.py` at lowest priority and was
waiting for a free session slot at preparation time. Until it completes,
the decision below stands for the read-based comparison; the kernel's
output, when it lands, is an assembly-level concordance check only.

**Update 2026-12-18 (executed locally):** the kernel run failed on all
four isolates because its command placed `-s` before `-f` (the script
validates the species against `$FungAMR` at parse time); the notebook is
fixed. Re-run locally on the kernel's MEGAHIT assemblies, ChroQueTas
v1.0.1 completes but scores **0 of 44** protein–isolate combinations:
its insertion guard (`check_InDels_mafft` = 0 gaps required) trips on
the terminal stop codon its own miniprot extraction includes
(extracted = reference + 1 aa), so every protein is unscored and zero
mutations are reported — including ERG11 K143R, which is verifiably
present in the extracted Cyp51 sequences. Full record:
`data/validation/chroqueta_assembly_comparison.md`. The scope decision
below is unchanged for the read-based comparison.

Decision: **not run** in the current read-based comparison. This is an
input-incompatibility scope-out, not a negative result and not evidence that
ChroQueTas is less accurate.

## Documented input requirement

ChroQueTas v1.0.1 (Bédard et al. 2025, doi:10.1038/s41564-025-02084-7)
accepts:

- a fungal genome FASTA (`-g/--genome`; GBK and GBFF annotation files are also
  accepted), or
- a proteome FASTA (`-p/--proteome`).

It does not accept FASTQ reads, BAM files or unassembled read alignments.
The current comparison starts from the four retained BAMs plus four
additional paired FASTQ runs; there is no assembly stage. Running ChroQueTas
on this cohort would therefore require a new assembly workflow, not a
same-input comparison.

The upstream limitations are also relevant:

- ChroQueTas screens 8,285 of the 35,792 FungAMR mutations and 57 of the 95
  species in the current release.
- It reports only mutations tested to cause resistance on their own, not
  mutations that require partners.
- It does not consider gene duplication/loss, disruption, translocation or
  aneuploidy. Those are central to the LOH/CNV states analysed here.
- Its output is a per-protein consensus call; it does not report read-backed
  allele fraction, zygosity, LOH exposure or cis/trans phase.

These statements come from the ChroQueTas v1.0.1 README sections
"Instructions" and "Limitations"; they are not results of a local run.

## Why this matters for the comparison

FUNGAR was chosen as the read-level mutation-presence baseline because it can
consume the paired FASTQs directly. ChroQueTas occupies a different unit of
analysis: an assembled genome or proteome. Comparing mycoamr to ChroQueTas on
the same isolates would require assembling each isolate, deciding how to
handle heterozygous sites in a consensus, and then comparing coding calls
without allele fraction or phase. That would answer a different question.

Calling ChroQueTas "not run" is honest. Calling it "failed" or "worse" would
not be.

## If a reviewer requires it

A defensible minimum would be:

1. Assemble a small subset (for example, the four original isolates) with a
   documented assembler and report assembly statistics.
2. Run `ChroQueTas.sh -g assembly.fasta -s Candida_albicans -o out` with
   default `--min_id 90` and `--min_cov 75`.
3. Compare only coding substitutions that both outputs can represent.
4. Label the result as an assembly-level concordance check, not a read-backed
   zygosity/LOH comparison.
5. Keep the read-level FUNGAR comparison as the primary external baseline.

Until that is done, the manuscript should say that ChroQueTas was out of scope
because it requires an assembly/proteome and cannot represent the
heterozygosity, allele-fraction, LOH or phase states that define this work.

## References

- ChroQueTas v1.0.1 README: https://github.com/nmquijada/ChroQueTas
- Bédard C, et al. FungAMR: a comprehensive database for investigating fungal
  mutations associated with antimicrobial resistance. *Nature Microbiology*
  (2025). doi:10.1038/s41564-025-02084-7
- Gador-Whyte AP, et al. (2026). doi:10.1099/mgen.0.001710. Review noting
  coding-only scope and limited resolution of minor populations/heterozygosity.
