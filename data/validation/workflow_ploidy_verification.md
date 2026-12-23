# What MycoSNP-NF and TheiaEuk actually do with heterozygosity

Verified 2026-12-23 from each pipeline's own source, replacing Table 1's
secondary citation of Gador-Whyte et al. 2026 for two of its four
unverified rows. **One row was wrong, and correcting it strengthens this
work's claim rather than weakening it** — which is stated plainly because the
direction is the one an author wants, and a reader is entitled to check it.

## MycoSNP-NF — Table 1 was WRONG; it does not retain heterozygosity

Table 1 recorded "het preserved: ✓ (haplotype-aware calling)". That is
incorrect for the pipeline as shipped, on two independent grounds, both read
from `CDCgov/mycosnp-nf` at `master`:

1. **Variant calling is haploid by default.** `conf/modules.config` passes
   `--sample-ploidy "${params.sample_ploidy}"` to GATK HaplotypeCaller, and
   `params.sample_ploidy` is **1** in both `nextflow.config` (line 74) and
   `nextflow_schema.json` (`{"type": "integer", "default": 1,
   "description": "Ploidy of sample (GATK)"}`). At ploidy 1 GATK emits one
   allele per site; a heterozygous site cannot be represented.

2. **The default genotype filter excludes heterozygotes even at ploidy 2.**
   `gatkgenotypes_filter` carries `--min_percent_alt_in_AD "0.8"`, requiring
   at least 80% alt reads in the allelic depth. A true heterozygote sits near
   50%, so it fails this filter. Retaining heterozygosity therefore requires
   changing **two** defaults, not one.

The likely source of the error is the name of the caller: GATK
*HaplotypeCaller* performs local haplotype reassembly, which is
"haplotype-aware" in a sense unrelated to retaining diploid genotypes. The
two were conflated. Corrected in Table 1 with this evidence.

## TheiaEuk — Table 1 was right, and is now primary-sourced

Table 1 recorded "het preserved: — (haploid calling)". Confirmed from
`theiagen/public_health_bioinformatics` at `main`:
`tasks/gene_typing/variant_detection/task_snippy_variants.wdl` calls
**snippy 4.6.0** (`staphb/snippy:4.6.0`) with `--mapqual`, `--basequal`,
`--mincov`, `--minfrac`, `--minqual` and `--maxsoft`, and **no ploidy option
is passed because snippy has none**: it is built for haploid microbial
genomes and reports one consensus allele per site. `min_frac` defaults to 0,
mirroring snippy's own default. So the row stands, now on primary evidence
rather than a citation.

## What this does and does not establish

**Does:** the two workflow entries in Table 1 are now read from the
pipelines' own configuration rather than summarised from a review, and the
central capability claim — that no compared tool retains heterozygosity,
allele fraction, phase and LOH together — is unaffected by the correction and
better supported than before.

**Does not:** this is a reading of defaults, not an execution. A user *can*
set `--sample_ploidy 2` and relax `min_percent_alt_in_AD` in MycoSNP-NF; the
claim here is about what the pipeline does as shipped, which is what Table 1
is about. Nothing here tests output quality, accuracy or runtime, and
Pathogenwatch and FunResDB remain unverified because they are hosted services
with no configuration to read and no fair way to script them.

## Provenance

Read over HTTPS from the projects' public repositories on 2026-12-23;
`nextflow.config`, `nextflow_schema.json` and `conf/modules.config` for
MycoSNP-NF, `task_snippy_variants.wdl` and
`workflows/theiaeuk/wf_theiaeuk_illumina_pe.wdl` for TheiaEuk. Both at their
default branches, so a future reader should pin a commit if the claim is
re-checked.
