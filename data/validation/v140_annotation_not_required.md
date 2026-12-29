# v1.40 needs no consequence annotation

Written 2026-12-29, before v1.40 is scored and while 24 of its 28 isolates are
still being called.

## What prompted this

v1.40's batch 1 returned four isolates. All four carried raw DeepVariant VCFs
with no `bcftools csq` step and therefore no BCSQ field -- the same shape of
input that made v1.37's first scoring void, where zero variants at every azole
and every control locus was a broken input rather than a null result.

The reflex was to annotate them as v1.37's were. Three of the four then failed:
`bcftools csq` 1.25 aborts on them with

    Assertion failed: (hap->stack[i].node->type != HAP_SSS), function
    hap_finalize, file csq.c, line 2667

after reporting 17 overlapping complex variants it had already skipped. The
crash is deterministic: two runs on the same isolate produced the same exit
code, the same 76,297 records and the same content hash. Normalising first with
`norm -a -m-` does not help, and only bcftools 1.25 is installed here. The same
command succeeded in-kernel on the bcftools-called v1.38 VCFs, so this is a
fault in csq's haplotype finaliser on DeepVariant's variant representation, not
a configuration error.

Three repairs were considered: dropping the overlapping records, running csq in
local (`-l`) mode, or reporting the three isolates as failures. Each was a
change to one arm of a registered caller comparison. Dropping overlapping
records was measured first and flagged 8,167 of 108,683 records, 7.51%, far
beyond the 17 csq named; removing 7.5% of one arm of a caller comparison would
bias it. `-l` abandons the haplotype awareness the v1.38 design explicitly
justifies for an obligate heterozygote. Reporting three of four as failures
would have put the endpoint near its NOT EVALUABLE floor of 24.

## Why none of them is needed

None of the three is necessary, because v1.40 does not use consequence
annotation at all. Its registered test is

> Per site scored by both callers: the posterior from DeepVariant's read
> counts, and proxy truth from the bcftools genotype, exactly as v1.39.

`examples/score_v140_af_rule.py` reads sites through `_load_pass_sites`
(`examples/comparative_benchmark.py:109`), which keeps a site only if it is
PASS, biallelic with single-base REF and ALT, and carries allele depths, and
returns its genotype and those depths. It never reads BCSQ. Protein
substitutions matter to v1.37, which scores resistance calls matched to
FungAMR; they are irrelevant to v1.40, which scores genotype posteriors
against a Brier baseline.

Two measurements confirm it rather than arguing it:

- The crashing isolate SRR12823711 yields **59,800 scorable sites** from its
  raw, unannotated VCF.
- For SRR20760346, the one isolate that did annotate, the raw and the
  csq-annotated VCF yield **identical** site sets: 44,051 each, compared equal.

All four of batch 1 load: 59,800, 58,494, 44,051 and 57,191 sites.

Note also that the records which crash csq are indels and multi-nucleotide
variants, which `_load_pass_sites` discards anyway at its single-base filter.
The crash is downstream of everything v1.40 reads.

## Decision

v1.40 is scored directly from the raw DeepVariant VCFs. No annotation step, no
filtering, no re-running of kernels, and no change to either arm. The
registration is untouched and nothing about the test moves.
`examples/annotate_v140_calls.py` is removed as it was never needed; it existed
for a few hours only, and no v1.40 result was computed with or without it.

v1.37's annotation step remains necessary and unchanged. Its 50 annotations
were re-checked by record count while this was investigated and all 50 are
intact, so v1.37's reported score is unaffected. The record-count guard added
to `examples/annotate_v137_calls.py` stays: the crash shown here leaves a file
that is valid gzip and still carries BCSQ in its header, which the previous
check would have accepted as annotated.
