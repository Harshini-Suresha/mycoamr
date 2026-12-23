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

**Third confirmation, from the pipeline itself.** Running
`nextflow run CDCgov/mycosnp-nf --help` prints the filter default in its own
help text:

```
--gatkgenotypes_filter [string] Filter criteria for script filterGatkGenotypes
  [default: --min_GQ "50" --keep_GQ_0_refs --min_percent_alt_in_AD "0.8"
            --min_total_DP "10" --keep_all_ref]
```

So the 0.8 alt-fraction requirement is confirmed from the config, the JSON
schema, and the running pipeline independently.

The likely source of the error is the name of the caller: GATK
*HaplotypeCaller* performs local haplotype reassembly, which is
"haplotype-aware" in a sense unrelated to retaining diploid genotypes. The
two were conflated. Corrected in Table 1 with this evidence.

**A reproducibility note, stated neutrally.** MycoSNP-NF declares
`nextflowVersion = '!>=21.10.3'`, but its `nextflow.config` defines Groovy
functions (`def check_max(obj, type)` at line 241) which Nextflow 26.10.9
refuses to parse: `Unexpected input: '('`. Running it requires pinning an
older runtime (`NXF_VER=23.10.1` works). This is a breaking change made
upstream in Nextflow rather than a defect in MycoSNP-NF, and it is recorded
only so that anyone reproducing this comparison knows to pin the version. The
pipeline was run unmodified; patching a tool while benchmarking it would
invalidate the comparison.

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

## Running MycoSNP-NF in 2026: four distinct incompatibilities

Recorded because a reader reproducing this comparison will hit them, and
because one of the four is a real defect in the pipeline rather than
ecosystem drift. Attempted on macOS arm64 with conda 25.7.0.

1. **Config will not parse on current Nextflow.** `nextflow.config` defines
   Groovy functions (`def check_max(obj, type)`, line 241). Nextflow 26.10.9
   rejects this: `Unexpected input: '('`. Upstream change, not their fault.

2. **Bioconda channels.** A conda install with only the `defaults` channel
   yields `nucmer: command not found` (exit 127) and the log's own hint to
   configure conda-forge and bioconda. Local environment, not their fault.
   Those seven bioinformatics packages (mummer, bwa, samtools, bcftools,
   gatk4, picard, seqtk) all do have osx-arm64 builds. An earlier draft of
   this file drew from that the conclusion that "Apple Silicon is not the
   obstacle it is often assumed to be", which was a wider claim than seven
   lookups support, and it is wrong. The pipeline pins *utility* packages
   that have no arm64 builds at all: `conda-forge::sed=4.7` (arm64 carries
   only 4.9 and 4.10) and `conda-forge::python=3.8.3` (CPython shipped no
   arm64 build before 3.9). The run fails at the first such environment with
   `PackagesNotFoundError`. Apple Silicon therefore *is* an obstacle here,
   just not in the bioinformatics tooling where it is usually expected.
   Resolved with `CONDA_SUBDIR=osx-64`, which takes Intel builds and runs
   them under Rosetta 2 -- a platform setting, not a change to the pipeline.

3. **The conda profile does not enable conda.** This one *is* a defect. The
   profile sets only `params.enable_conda = true`:

   ```
   conda {
       params.enable_conda    = true
       docker.enabled         = false
       ...
   }
   ```

   Nextflow 22.08 and later require `conda.enabled = true` for a process's
   `conda` directive to take effect. Without it every module's directive --
   including `conda (params.enable_conda ? "bioconda::mummer=3.23" : null)`
   in `modules/nf-core/modules/nucmer/main.nf` -- is silently ignored, and
   `.command.run` contains no environment activation at all. So `-profile
   conda` cannot work on any Nextflow from 22.08 onward, and the pipeline is
   effectively container-only unless the runtime is forced with
   `-with-conda`. The failure is silent: tools are simply absent from PATH.

4. **Nextflow 23.x versus modern conda.** Pinning back to 23.10.1 to satisfy
   (1) then fails because Nextflow 23.10.1 invokes `conda create --mkdir`,
   and conda 25.7.0 removed `--mkdir` (`error: unrecognized arguments`).
   Nextflow 24.10.5 parses the legacy config but **still passes `--mkdir`**
   -- this was written here as "no longer passes the flag" before it had been
   tested, and that was wrong. The flag is emitted by 23.10.1 and 24.10.5
   alike, so no Nextflow version that can parse this config works with conda
   25.7.0 unmodified. Resolved instead with a `conda` wrapper early on PATH
   that drops `--mkdir` and forwards everything else unchanged; the flag only
   asked conda to create the prefix directory, which `--prefix` already does,
   so dropping it is semantically inert. The wrapper sits in the environment,
   not in Nextflow or the pipeline.

**Working invocation:** Nextflow 24.10.5, `-profile conda -with-conda true`,
conda-forge and bioconda configured with strict priority. The pipeline itself
was not modified; patching a tool while benchmarking it would invalidate the
comparison.

None of this bears on the ploidy finding above, which was read from source
and confirmed three times independently. It is recorded as a reproducibility
observation only, and point 3 is the only one that is the project's own.

## The execution attempt: how far it got, and where it stopped

Seven attempts on macOS arm64. The pipeline was never modified.

**Reached:** reference indexing and masking completed, five conda environments
built (1.6 GB), and the run entered read preprocessing (FAQCS on
SRR1544621) -- so the reference-side half of the workflow does execute.

**Stopped at:** `bad CPU type in executable` from
`conda_cache/env-.../bin/FaQCs`. Forcing `CONDA_SUBDIR=osx-64` to obtain the
Intel builds of `sed=4.7` and `python=3.8.3` means every binary in the
environment is Intel, and **Rosetta 2 is not installed on this machine**
(`oahd` not running, no `libRosettaRuntime`), so no Intel binary can run at
all. The failure is silent at the process level: `.command.err`,
`.command.out` and `.command.log` are all zero bytes, and only running the
binary by hand surfaces the reason.

**What would be needed:** installing Rosetta 2, which is Apple system
software and requires accepting Apple's licence; or a container runtime
(Docker or Singularity), which is how the pipeline is normally deployed and
which its own documentation assumes -- `-profile singularity,test` is the
example in its help output.

**What this does not change:** the ploidy finding above, which rests on three
independent readings of the pipeline's own configuration, schema and runtime
help, and on reading snippy's invocation in TheiaEuk's WDL. Table 1 is a
capability table, and capability is established by what the pipeline is
configured to emit. Execution would have demonstrated it; it does not
establish it.

**Stated plainly so it is not mistaken for more than it is:** mycoamr's
heterozygosity-retention claim is not evidenced by having run these
pipelines. It is evidenced by their defaults, read from source. No output
VCF from either tool was produced or compared.
