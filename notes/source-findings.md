# Source findings

What I learned from reading the primary sources, before writing code.
Everything here is verified against the actual data or paper text, not summaries.

---

## 1. FungAMR — the real schema

Cloned from `github.com/Landrylab/FungAMR`. Published as Bédard et al. 2025,
*Nature Microbiology*, DOI 10.1038/s41564-025-02084-7.

Files: `FungAMR_070425.{csv,tsv,xlsx}` (~14 MB), plus `drugs_class.csv`,
`genes_class.csv`, `species_class.csv`.

**35,792 data rows, 30 columns:**

```
first author name, journal, year, pubmedid, species, gene or protein name,
drug, mutation, confidence score, MIC, strain origin if available, notes,
clinical_outcome, species_synonyms, ortho_homolog, drug_usage, host,
Strongest resistance evidence reported, Strongest sensitivity evidence reported,
ortho_mut, ortho_res, mutation_type, mutation_composition,
accession number for protein name, source of accession number, strain_ID,
curator, ref_seq_uniprot_accession, Verification, ID
```

Note the column names are inconsistent: some spaced, some snake_case, one
with a trailing conditional phrase. The adapter must normalise these.

### 1.1 LICENSE — this constrains the design

**CC BY-NC-ND 4.0** (Attribution–NonCommercial–**NoDerivatives**).

NoDerivatives means we **cannot ship a transformed copy** of FungAMR inside the
package. Consequences:

- Fetch at runtime from the upstream repo, transform in memory
- Never vendor a normalised dump into the distribution
- Cache locally in the user's own directory, not in the wheel
- Document this clearly for users
- If redistribution ever becomes necessary, contact `fungamr.db@gmail.com`

This is a design constraint, not a detail. It shapes `mycoamr.databases`.

### 1.2 mutation_type distribution

| type | n |
|---|---|
| SNPs | 33,699 |
| CNVs | 638 |
| Tandem repeats | 550 |
| Loss of function | 437 |
| Indels | 417 |
| Others | 51 |

### 1.3 Confidence score

Signed scale. **Sign** = direction (positive → resistance, negative →
sensitivity). **Magnitude** = evidence strength, where 1 is strongest and 8
weakest.

| score | meaning |
|---|---|
| 1 | mutation created in same susceptible background, effect confirmed |
| 2 | expressed in another species, possibly non-endogenous expression |
| 3 | quantified by bulk competition assay (e.g. deep mutational scanning) |
| 4 | from experimental evolution, high frequency across replicates |
| 5 | gene deletion causes resistance |
| 6 | overexpression or duplication causes resistance |
| 7 | GWAS / QTL population association |
| 8 | found in a resistant natural isolate, no further validation |

**Observed distribution is lopsided:** `-3.0` accounts for 19,522 of 35,792
rows. The database is dominated by *negative* deep-mutational-scanning results.
The headline "35,792 entries" is therefore not 35,792 resistance observations —
most are evidence that a mutation does *not* confer resistance.

Anyone reporting coverage from this database without separating by sign and
magnitude will mislead themselves. `mycoamr` should surface sign and strength
on every call.

### 1.4 Mutation notation

**SNPs** use a simple one-letter amino acid format, not HGVS:

```
G1262A   E133D   A189V   H6N   H6Y
```

**Non-SNP entries are free text and inconsistent.** Real examples:

```
126 aa deletion
Aneuploidy
Chr(i(5R))
Chr1 right arm duplication
Chr1 segmental aneuploidy
Chr10x2|Chr4x2
Chr13x1|Chr6x2
A27T|Duplication|F635del|D367V|F191del
```

Pipe-delimited compound entries mixing substitutions, deletions and
duplications. There is no parser for this today. Writing one, with a typed
normalised representation, is a genuine contribution of this package.

### 1.5 Species coverage

| species | n |
|---|---|
| *Candida albicans* | 24,284 |
| *Saccharomyces cerevisiae* | 5,122 |
| *Nakaseomyces glabratus* | 2,050 |
| *Aspergillus fumigatus* | 1,508 |
| *Candidozyma auris* | 652 |
| *Pneumocystis jirovecii* | 396 |

*C. albicans* is 68% of the database — the diploid species whose zygosity the
existing tools handle worst. That alignment is favourable.

Note *Candidozyma auris* and *Nakaseomyces glabratus* are the renamed
*C. auris* and *C. glabrata*. Synonym handling is required; there is a
`species_synonyms` column to lean on.

### 1.6 ERG251 is absent

```
$ awk -F'\t' '$6 ~ /ERG251/' FungAMR_070425.tsv   # no rows
```

The variant shown in 2025 to drive azole tolerance is **not in FungAMR**. This
is the motivating example for the package: tolerance mechanisms are
under-captured, and a tool should make that visible rather than silently
report "no resistance mutations found".

---

## 2. Scott et al. 2025 — serial bloodstream isolates

Published as *Microbial Genomics* 2026;12(2):001659,
doi:10.1099/mgen.0.001659 (26 Feb 2026). Preprint: bioRxiv
10.1101/2025.10.27.684856, posted 27 Oct 2025. The values below were read from
the preprint; the published text has not yet been re-checked against them.

- **101 *C. albicans* bloodstream isolates from 55 patients**, serial isolates
  from 19 patients. WGS in NCBI SRA **PRJNA1068683**.
  Code: `github.com/selmeckilab/2024_Candida_albicans_MEC_analysis`

### 2.1 The ERG251 case

- Isolate **120**, euploid, highest fluconazole tolerance of any isolate
- **Heterozygous nonsense mutation in ERG251 (W145\*)**, genotype
  `ERG251/erg251W145*`
- Complementation with wild-type ERG251 significantly decreased multi-azole
  tolerance (p < 0.01); the allele accounted for ~60% of the phenotype
- **No fitness defect without drug** (p = 0.658)
- Heterozygous ERG251 mutations recurrently evolved during in vitro fluconazole
  adaptation

### 2.2 Tolerance is not resistance — this matters

**All 101 isolates were sensitive to all drugs by EUCAST MIC.** Tolerance is
defined as persistent growth above the MIC, measured as supra-MIC growth (SMG)
at 48 h.

So the phenotype driven by this heterozygous variant is **invisible to standard
susceptibility testing**. A tool that reports only "resistant / susceptible"
cannot express it. `mycoamr` must keep tolerance and resistance as distinct
categories rather than collapsing them.

### 2.3 Thresholds — and why they must be configurable

Scott et al. use, per the Methods:

- heterozygous call: VAF **0.15–0.85**
- homozygous call: VAF **> 0.98**
- heterozygous *counting* for genome-wide statistics: allelic ratio
  **0.25–0.75**, tallied in 5,000 bp windows

Two different heterozygosity thresholds in one paper, for calling versus
counting. Other groups use others. **Hard-coding a threshold would bake in one
lab's convention**, so these are parameters with documented defaults.

Genome-wide heterozygosity across isolates: **0.3–0.65%** (mean 0.45%).
Reference: SC5314 A21. The published Methods confirm an intra-paper
reference-version mismatch, so it is not a preprint typo: reads were aligned
to `A21-s02-m09-r08`, the repetitive-region GFF filter used r08, and the
SnpEff database was built manually from `A21-s02-m09-r09`. Both are superseded
by the current A21 release (`r12`). Resolution for this project: we do not
lift their coordinates. We use one reference consistently for alignment,
calling and annotation (the RefSeq SC5314 A22 assembly,
GCF_000182965.3 / `data/reference/calb.fa` + `calb.gff`), record it in
provenance, and compare only at gene/protein/HGVS level. No positional
concordance with Scott et al. is claimed.

### 2.4 LOH detection

Qualitative, via YMAP plots of heterozygous SNP density per 5 kb window. **No
discrete LOH call or segment-level threshold is given.** So there is no standard
method to reimplement — defining one is open work, and `mycoamr` should start
by reporting the underlying density signal rather than pretending to a
definitive call.

### 2.5 Aneuploidy

8 of 101 isolates aneuploid for a whole chromosome; 7 of those for multiple
chromosomes. Chr1, 5, 7 most often amplified. ChrR is homozygous from the rDNA
to the right telomere **in all isolates** — a known background LOH region that
must not be flagged as an event.

---

## 3. Design consequences

1. **Runtime fetch, never vendor** — CC BY-NC-ND forbids shipping derived data.
2. **Signed confidence on every call** — the database is mostly negative
   evidence; hiding that would mislead.
3. **A real parser for compound CNV notation** — nothing parses
   `Chr10x2|Chr4x2` or `A27T|Duplication|F635del` today.
4. **Tolerance ≠ resistance** — separate categories, not one flag.
5. **Zygosity thresholds are parameters**, with Scott et al. defaults cited.
6. **Known-homozygous regions are background**, not findings (ChrR right arm).
7. **Absence is a result** — "ERG251 not in database" must be reportable, not
   silently equivalent to "nothing found".
8. **Record reference genome version in provenance** — version mismatches
   happen even in good papers.

---

## 4. Notation structure — worked out from the data

The `mutation` field has no published format, but it is fully recoverable.
Verified against all 35,792 rows.

`mutation_composition` declares the shape:

| value | n | meaning |
|---|---|---|
| `single` | 33,365 | one mutation, one gene |
| `multi_single_gene` | 1,713 | several mutations, same gene |
| `multi_multi_gene` | 714 | several mutations, different genes |

**The separators are hierarchical:**

- `|` separates **gene groups**; the gene column is a comma-separated list
  positionally aligned with them
- `,` separates **mutations within one gene**

So `Bsc5,Cbp1,Erg3,Erg4,Fks1` with `F447L|A531K,K536A|Q308X|S412X|S638P`
means Cbp1 carries two substitutions and the others one each.

This holds exactly: all 714 pipe-containing rows have a multi-gene name field;
none of the 1,713 comma-only rows does.

### 4.1 Parser coverage achieved

| | count |
|---|---|
| rows parsed | 35,792 / 35,792 |
| substitutions extracted | 38,562 |
| structural changes typed | 1,832 |
| unparsed | **5** (2 distinct) |

99.99% of tokens. The two remaining are genuine one-offs
(`−672_−43:7x126bp`, `3Lfs`) and not worth over-fitting to.

### 4.2 Things that would have been missed

- **TR34 / TR46** are the single commonest structural tokens (445 and 79 rows).
  These are the *Aspergillus fumigatus* CYP51A promoter tandem repeats —
  TR34/L98H and TR46/Y121F are the dominant azole resistance mechanisms in that
  species. A parser that skipped unrecognised tokens would drop the most
  clinically important structural class in the database.
- **Stop codons use two notations**: `W145*` and `Y325X`.
- **Synonymous changes are recorded** (`G89G`) and must not be silently dropped.
- **A Unicode minus sign (U+2212)** appears in `−672_−43:7x126bp`. Patterns
  anchored on an ASCII hyphen miss it silently.
- **`Multiple` and `Unknown`** are honest dead ends, not parse failures. They
  get `kind="uninformative"` to distinguish "nothing to parse" from
  "failed to parse".

### 4.3 Load results on the real file

- 35,791 of 35,792 rows load; the single skip is a `nan` confidence score
- 40,398 normalised records (multi-gene rows expand)
- **22,532 sensitivity vs 17,866 resistance** — confirming the database is
  majority negative evidence
- Strongest-evidence *C. albicans* resistance records are `Erg11 Y132F` and
  `Cyp51 Y132F` for the azoles, which is the expected canonical answer

### 4.4 Gene synonyms are a real problem

`Erg11` and `Cyp51` appear as separate gene names for the same gene, and
carry the same Y132F records. Any coverage or matching logic that treats gene
names as literals will double-count or miss. A synonym layer is needed before
annotation; `species_synonyms` exists for species but there is no equivalent
column for genes.

---

## 5. Gene identity — why string matching fails

Gene names in FungAMR are labels, not identifiers. The same gene appears under
several names, and — critically — **the same name means different things in
different species**.

### 5.1 The trap

FungAMR has an `ortho_homolog` column that groups gene names. It is useful but
it is *not* a synonym map, because it groups synonyms and paralogs together:

| species | names under `ortho_homolog = Cyp51` | relationship |
|---|---|---|
| *C. albicans* | Erg11, Erg16, Cyp51, Cyp51A | **synonyms** — one gene |
| *A. flavus* | Cyp51A, Cyp51B, Cyp51C | **paralogs** — three genes |
| *A. fumigatus* | Cyp51A, Cyp51B | **paralogs** — two genes |
| *F. graminearum* | Cyp51A, Cyp51B | **paralogs** — two genes |

Same surface pattern, opposite meaning. Using `ortho_homolog` as a synonym map
would merge *A. fumigatus* Cyp51A and Cyp51B, which have distinct azole
resistance profiles — a serious error.

**Co-occurrence within a species does not separate the cases either**, because
*C. albicans* carries both `Cyp51A` and `Erg11` as synonyms while *A. flavus*
carries `Cyp51A` and `Cyp51B` as paralogs. Nor does string similarity.

The distinction is biological: budding yeasts carry a single *ERG11*/*CYP51*,
while many filamentous fungi carry a *CYP51* family. So synonymy must be
**curated and species-scoped**. `src/mycoamr/panels/genes.py` does this, and
defaults to merging nothing — an uncurated name keeps its own identity.

### 5.2 Measured effect

26,492 of 40,398 records resolve to a different label:

| from | to | n |
|---|---|---|
| Erg11 | ERG11 | 24,999 |
| Fks1 | FKS1 | 1,316 |
| Cyp51 | ERG11 | 110 |
| Cyp51A | ERG11 | 39 |
| Gsc1 | FKS1 | 19 |
| Fcy1 | FCY1 | 8 |
| Erg16 | ERG11 | 1 |

### 5.3 The case that shows why it matters

*C. albicans*, Y132F, fluconazole — the commonest azole resistance
substitution there is:

- **by raw gene string**: 19 records split into **2 buckets** (Erg11: 14, Cyp51: 5)
- **by resolved gene**: 19 records in **1 bucket** (ERG11: 19)

Anyone filtering this database on `gene == "ERG11"` silently loses 5 of 19
records — 26% of the evidence for the single best-known resistance mutation in
the species. Anyone counting buckets sees two genes where there is one.

Paralog safety was verified on the full file: *A. fumigatus*, *A. flavus* and
*F. graminearum* all keep their Cyp51 paralogs distinct after resolution.

### 5.4 Still open

- `Fks` groups `Fks1`, `Fks2`, `Fks3`, `Gsc1`, `Fks1 or Fks2`. Only Fks1/Gsc1
  is curated; *S. cerevisiae* FKS1/FKS2 are genuine paralogs and `Fks1 or Fks2`
  is an explicit curator ambiguity that must not be resolved to either.
- `Sdh` groups `SdhB`, `SdhC`, `SdhD` — subunits of one complex but distinct
  genes. Correctly left unmerged.
- `Pdr1`/`Pdr3`, `Hap1`/`Hap1A`/`Hap1B`, `Fcy2`/`Fcy2J`/`Fcy2L` need a
  species-by-species check before any rule is added.

---

## 6. What the first end-to-end run found

Running a VCF through `read_vcf` → `ResistanceIndex` → `annotate` surfaced a
design flaw that unit tests had not.

### 6.1 A database-driven annotator discards the motivating case

The first version reported novel variants only for genes the database already
described. Annotating an isolate carrying heterozygous *ERG251* `W145*`
against FungAMR produced **nothing for it**: FungAMR has zero *ERG251* rows,
so the gene looked irrelevant and the variant was dropped.

That is exactly the blindness this package exists to fix. The variant shown in
2025 to drive azole tolerance was invisible, and the run still reported
success.

**Fix:** genes of interest now come from a curated panel
(`panels/panel.py`) unioned with the database's genes, so a panel may contain
genes no database covers. *ERG251* is in the panel with `in_fungamr=False`.
A variant in a panel gene with no database match is reported as novel — a
finding — rather than skipped, which is silence. Irrelevant genes are still
filtered, so the net is widened deliberately, not indiscriminately.

### 6.2 Allele fraction has no fixed home in a VCF

| caller | where the alt fraction lives |
|---|---|
| GATK HaplotypeCaller | `FORMAT/AD` (derive it) |
| FreeBayes | `FORMAT/AO` + `FORMAT/RO`, or `FORMAT/AF` |
| bcftools / samtools | `FORMAT/AD`, older files `INFO/DP4` |
| DeepVariant | `FORMAT/VAF` |
| Mutect2 | `FORMAT/AF` |

**`INFO/AF` is a trap.** In many VCFs it is the *population* allele frequency,
not this sample's alt fraction — different quantities sharing a name and a 0–1
range. Reading it as a sample fraction gives zygosity calls that look
plausible and mean nothing. It is refused unless explicitly allowed, and even
then `AFSource.is_measured` returns `False` for it.

Every variant records which field its number came from, so a zygosity can
always be traced back to the measurement behind it.

### 6.3 A haploid genotype is a signal about the whole file

A `GT` of `1` on a diploid organism means the caller collapsed the genotype.
Where read depths are present the zygosity is recovered from them — depths are
a measurement, `GT` is the caller's conclusion — but the haploid field is kept
as a caveat, because it suggests the entire VCF was produced in haploid mode
and other variants in it may also have been collapsed.

### 6.4 Notation mismatch that would have failed silently

SnpEff and VEP emit three-letter HGVS (`p.Tyr132Phe`, `p.Trp145Ter`); FungAMR
uses bare one-letter (`Y132F`, `W145*`). Compared as strings these never
match, on any variant — a tool would report zero hits and look like it had
worked. `variants/consequence.py` translates, including `Ter` → `*`, and
refuses to produce a substitution for a frameshift rather than inventing one.

---

## 7. The gene-naming failure that would have broken it on real data

Checked before any publishing: do the panel's gene names match what an
annotator actually emits for *C. albicans*?

**No, and the mismatch is silent.** BioGRID's alias list for *C. albicans*
ERG11 includes:

```
ERG11, CYP51, ERG16, C5_00660C, C5_00660C_A, C5_00660C_B,
orf19.922, orf19.8538, CaO19.922, CaO19.8538, CaO6.1245,
orf6.98, orf6.2866, CAWG_04460, IPF8427.2, P45014DM, L1A1, CA1387
```

Three naming schemes are in play:

| scheme | example | where it comes from |
|---|---|---|
| gene name | `ERG11` | literature, FungAMR, this package's panels |
| Assembly 22 systematic | `C5_00660C_A` | **CGD's default reference since 2014** |
| legacy ORF | `orf19.922`, `CaO19.8538` | pre-2014 assemblies, still widespread |
| WGS locus tag | `CAWG_04460` | NCBI WGS submissions |

A VCF annotated against the CGD reference carries `C5_00660C_A` where the
panel says `ERG11`. Matching on gene names then fails on **every variant**,
and the tool reports a clean empty result — the exact silent-failure mode this
package exists to prevent, reproduced inside it.

### 7.1 Assembly 22 is phased and diploid, so names carry a haplotype

Assembly 22 is the first chromosome-level **phased diploid** assembly of
*C. albicans* and CGD's default since 2014; NCBI's reference is haplotype A of
it, and the A and B copies have separate accessions. So systematic features
carry a `_A` / `_B` suffix naming the haplotype. For a zygosity-aware tool
that is not cosmetic: `C5_00660C_A` and `C5_00660C_B` are two haplotypes of
**one locus**, not two genes, and a tool that treats them as separate genes
splits every heterozygous variant in two.

`parse_systematic_name()` separates locus from haplotype for exactly this
reason.

### 7.2 What was done, and what deliberately was not

Done: detect all three systematic schemes, separate the Assembly 22 haplotype
suffix from the locus, count such variants during annotation, and **warn
loudly** in the report, the JSON summary and on stderr that those variants
cannot match and the result understates the sample.

Not done, deliberately: **no systematic-ID-to-gene-name lookup table.** The
one mapping seen here (`ERG11` = `C5_00660C` = `orf19.922`) comes from a
third-party aggregator, and the search that produced it said as much. Writing
a table of such mappings from memory would be fabricating exactly the kind of
authoritative-looking data this package refuses to invent. The table must come
from CGD's own identifier mapping file, fetched like FungAMR is. Until then
the honest behaviour is to detect and warn, not to guess.

### 7.3 Remaining doubt

The `_A` / `_B` haplotype convention is strongly corroborated — a phased
diploid assembly, separate A/B accessions, and `_A`/`_B` suffixed aliases in a
real alias list — but CGD's own documentation of the convention was not read
directly. Confirm against a CGD GFF before relying on it in anger.

---

## 8. CGD identifier mapping — the authoritative source, and its traps

The systematic-ID problem from §7 is now resolved properly, from CGD's own
chromosomal feature table rather than a hand-written table.

**Source:** `candidagenome.org/download/chromosomal_feature_files/C_albicans_SC5314/`,
genome version `A22-s09-m01-r01` (file dated 2026-12-06).
Cite Skrzypek et al. 2017, *Nucleic Acids Research* 45:D592.

Files available there, relevant to this project:

| file | use |
|---|---|
| `C_albicans_SC5314_version_A22-s09-m01-r01_chromosomal_feature.tab` | **used** — features, gene names, aliases |
| `ORF19_Assembly22_mapping.tab` | 11,923 rows, explicit orf19 → A22 → gene name |
| `C_albicans_SC5314_haplotype_variations.tab` | not yet used; likely relevant to LOH work |

Also notable: the current A21 release is `A21-s02-m09-r12`, so the
`A21-s02-m09-r08`/`r09` versions mentioned in Scott et al. are both superseded.

### 8.1 Format

No header; 18 tab-separated columns, read off the data:

```
1 feature_name    C5_00660C_A
2 gene_name       ERG11
3 aliases         orf19.8538|ERG16|CYP51|...|C5_00660C_B|C5_00660C|CAWG_04460
4 feature_type    ORF|Verified
5 chromosome      Ca22chr5A_C_albicans_SC5314
6 start  7 stop  8 strand  9 CGDID  11 description  12/13 dates  17 flag
```

Comment lines begin with `!`. 13,455 feature rows.

### 8.2 Aliases cannot be inverted naively

| | count |
|---|---|
| standard gene names | 3,425 |
| distinct aliases | 79,991 |
| **aliases colliding with a different gene's standard name** | **261** |
| **aliases naming more than one feature** | **409** |

**`ERG251` is one of the 261.** It is the standard name of `C4_01530C_A` *and*
an alias of `ERG25` (`CR_02370W_A`). A naive alias map resolves `ERG251` to
`ERG25` and silently attributes the 2025 azole-tolerance finding to the wrong
gene. This is the single best vindication of refusing to hand-write the table
in §7.2.

So resolution is ordered and refuses rather than guesses:

1. an exact **standard gene name** always wins
2. then a **systematic feature name**, which is unique
3. then an **unambiguous alias**
4. an **ambiguous alias does not resolve** — the ambiguity is returned

### 8.3 CGD names the A haplotype and leaves B blank

| | |
|---|---|
| `_B` features with no gene name | **6,694 of 6,699** |
| `_A` features with no gene name | 3,330 of 6,703 |

`C5_00660C_B` is its own row, type `ORF`, on `Ca22chr5B`, with an **empty gene
name**. So a variant called on haplotype B never reaches `ERG11` by gene name.

For a zygosity-aware tool that defeats the entire purpose: a heterozygous
variant may be called on either haplotype. `GeneResolver` therefore falls back
to the named sibling at the same locus, and reports the haplotype separately —
`C5_00660C_B` → `ERG11`, haplotype `B`.

### 8.4 CYP51 is genuinely ambiguous, and the panel overrides it deliberately

CGD lists `CYP51` as an alias of **both**:

- `ERG11` (`C5_00660C_A`) — lanosterol 14-alpha-demethylase, the azole target
- `CYP5` (`C3_06360C_A`) — a putative peptidyl-prolyl cis-trans isomerase

Unrelated genes: `CYP` means cytochrome P450 in the first and cyclophilin in
the second. `GeneResolver` reports this as ambiguous and resolves nothing.

The curated rule in `panels/genes.py` still maps `cyp51 → ERG11`, as a
**deliberate domain override**: in a resistance database a `Cyp51` row is an
azole-target row, confirmed against FungAMR where `Erg11` and `Cyp51` rows
carry the same Y132F fluconazole evidence (§5.3). The override is documented
in the rule's own note so it cannot be mistaken for an oversight.

### 8.5 Licence position

CGD publishes no formal licence; sources describe it as freely available, and
`license.shtml` is an empty frameset. Rather than assume, the same
conservative pattern as FungAMR is used: pinned version, fetched at runtime
into the user's own cache, never vendored into the distribution. That is safe
whatever the terms turn out to be.

### 8.6 Measured effect

On a VCF annotated with systematic identifiers:

| | without `--cgd` | with `--cgd` |
|---|---|---|
| `C5_00660C_A` Y132F | `[NOVEL] C5_00660C_A` | `[MATCH] ERG11` |
| `orf19.922` A134P | `[NOVEL] orf19.922` | `[NOVEL] ERG11` |

Y132F is the commonest azole resistance substitution in *C. albicans*. Without
the mapping it is missed entirely.

---

## 9. Second species: two real bugs, found by generalising

*Aspergillus fumigatus* was chosen as the second panel deliberately, not for
convenience. It stresses three assumptions the design had made:

- it is **haploid**, where the design assumed diploid
- it has **genuine Cyp51A/Cyp51B paralogues**, exercising the paralogue guard
- its canonical mechanisms are **promoter tandem repeats in combination with
  substitutions**, exercising structural notation and combination logic

Two of the three broke.

### 9.1 Structural mutations were unfindable

`StructuralChange` had no `__str__`, and records are indexed by
`str(mutation)`. So every structural mutation was keyed under its dataclass
repr. A lookup for `TR34` — the commonest structural token in FungAMR, 445
rows, and the dominant azole resistance mechanism in this species — returned
**zero records**.

Silent, total failure for an entire mutation class. Fixed by giving
`StructuralChange.__str__` the original notation; `TR34` now returns 445.

### 9.2 Combinations were flattened, overstating evidence ~100×

FungAMR records combinations as `multi_single_gene` with comma-separated
tokens:

| mutation field | rows |
|---|---|
| `L98H,TR34` | 226 |
| `L98H,S297T,F495I,TR34` | 152 |
| `Y121F,T289A,TR46` | 73 |
| `L98H,TR` | 21 |
| `L98H` **alone** | **4, all at confidence 8** |

The literature is explicit that **neither TR34 nor L98H confers resistance
alone**, and FungAMR agrees: standalone `L98H` carries only 4 records, all at
confidence 8, its weakest level ("found in a resistant natural isolate, no
further validation").

The index keyed on `(gene, mutation)`, so `L98H,TR34` became two independent
entries. A lookup for `L98H` alone returned **463 records, 74 of them at
strength ≤3** — strong evidence, for a mutation that needs a partner.

**Fix:** `ResistanceRecord.co_mutations` keeps the other mutations its source
row required. 5,502 of 40,398 records require a combination. Matching now
computes, per gene, the full set of mutations the sample carries, and splits
hits into those whose combination is **satisfied** and those **requiring
partners the sample lacks**. Only satisfied records drive phenotype and
`best_evidence`.

After the fix, a sample with `L98H` and no `TR34` gets **4 applicable records,
strongest confidence 8** — exactly reproducing FungAMR's own judgment, with
459 records flagged as requiring absent partners.

`known_only_in_combination` is a third state, distinct from novel: the
mutation *is* catalogued, just not on its own. Reporting it as novel would
hide that; reporting it as a plain match would lend it evidence it has not
earned.

### 9.3 Ploidy belongs to the panel, because it changes interpretation

In an obligate diploid an intermediate allele fraction is a heterozygous
genotype. **In a haploid it is not a genotype at all** — it means a mixed
infection, a subpopulation, or a diploid/aneuploid sector. Same number,
clinically different question.

So `Panel.ploidy` exists, and the diploid `heterozygous_evidence_gap` caveat
is replaced by `intermediate_af_in_haploid` for haploid species. Emitting the
diploid caveat for *A. fumigatus* would have been a true-looking but wrong
statement.

### 9.4 Citations derive from FungAMR's own PubMed ids

Panel sources are written as `FungAMR PMID:xxxxxxxx (n records)`, taken from
the most frequent `pubmedid` FungAMR records for that gene. That is
verifiable and checkable, unlike a recalled citation. Genes and counts:

| gene | records | PMID | classes |
|---|---|---|---|
| Cyp51A | 2,712 | 32186508 | azole |
| Hmg1 | 143 | 38684680 | azole |
| Cyp51B | 45 | 37367544 | azole |
| Hmg2 | 29 | 34641518 | azole, polyene |
| Fks1 | 11 | 28923871 | echinocandin |
| Beta-tubulin | 10 | 34152819 | benzimidazole |
| Cytochrome b | 10 | 34152819 | QoI |
| SdhB | 9 | 34152819 | SDHI |
| HapE | 5 | 37140376 | azole |
| Cox10 | 3 | 27799210 | azole |

Agricultural fungicide classes are included because azole-resistant
*A. fumigatus* is understood to spread environmentally under agricultural
azole selection, and FungAMR records benzimidazole, QoI and SDHI evidence for
these same genes.

`Hmg1` matters disproportionately: **20–50% of azole-resistant clinical
isolates carry no Cyp51A mutation**, so a Cyp51A-only panel would miss a large
share of resistance.

---

## 10. Two more panels, and LOH

### 10.1 All four species, and why the diploid case is the gap

| species | ploidy | genes | note |
|---|---|---|---|
| *Candida albicans* | **2** | 14 | obligate heterozygous diploid |
| *Aspergillus fumigatus* | 1 | 10 | Cyp51A/B paralogues, TR34/TR46 |
| *Candidozyma auris* | 1 | 11 | plastic karyotype, aneuploidy route |
| *Nakaseomyces glabratus* | 1 | 12 | Fks1/2/3 paralogues, Msh2 hypermutator |

*C. albicans* is the **only diploid of the four**, which is the clearest
statement yet of why the diploid case is underserved: most well-studied
fungal pathogens are haploid, so tooling built for them does not need
zygosity, and tooling built for them is what exists.

The literature states the mechanism directly: *C. auris* is haploid, so SNVs
act faster on adaptation, because **in diploid *C. albicans* recessive
mutations are initially buffered by the other homologue**. That buffering is
exactly what this package tracks, and exactly what LOH removes.

### 10.2 Species-specific findings worth encoding

- ***N. glabratus* Erg11 is minor**: 41 records against Pdr1's 1,232. An
  ERG11-centric panel would miss most azole resistance in this species.
  Resistance here is dominated by the Pdr1 transcription factor and efflux.
- ***N. glabratus* Fks2 outweighs Fks1**: 862 records to 396. They are
  genuine paralogues, so merging them would misattribute the *commoner*
  mechanism to the wrong gene. Fks1/Fks2/Fks3 are now in `KNOWN_PARALOGS`,
  as are *S. cerevisiae* Fks1/Fks2.
- ***N. glabratus* Msh2** (204 records) is mismatch repair: loss causes
  hypermutation, raising the *rate* of resistance acquisition rather than
  conferring resistance. A hit there is a risk signal, not a resistance call,
  and the panel says so.
- ***C. auris* Tac1B** is not *C. albicans* TAC1. The names must not merge.

### 10.3 A latent bug the panel tests caught

Panel gene names must survive `canonical_gene()`, or a lookup canonicalises
the query and never matches the panel entry. Three names failed:

```
Candidozyma auris        Erg11 -> ERG11
Nakaseomyces glabratus   Erg11 -> ERG11
Nakaseomyces glabratus   Fcy1  -> FCY1
```

Both species are in the single-copy ERG11 scope, and *N. glabratus* is in the
FCY1 rule's scope, so those genes canonicalise to upper case while the panel
spelled them in title case. Silent non-matching. Fixed, and a test now
asserts the invariant for every panel.

### 10.4 LOH: why CGD's haplotype file was rejected

`C_albicans_SC5314_haplotype_variations.tab` was the obvious source and was
checked first. It is **not fit for the purpose**:

| property | finding |
|---|---|
| rows | 5,156, but **every variation is listed twice** → 2,578 distinct |
| change types | 5,148 substitutions, 6 deletions, 2 insertions |
| `Hap A Seq` / `Hap B Seq` | **empty throughout** |
| `Affected Features` | **empty throughout** |
| density | one marker per ~5,702 bp |

Against a real heterozygous SNP roughly every 267 bp in *C. albicans*, that is
**under 5% coverage**, with no alleles and no gene attribution. A reference
marker panel that sparse cannot support window-level LOH calling.

### 10.5 LOH from the sample's own heterozygosity

So LOH is computed from the sample instead: heterozygous fraction per 10 kb
window, compared against the genome-wide median, flagging windows at or below
20% of it. That is also how Scott et al. approached it, and it is the reason
`SCOTT_2025_COUNTING` exists as a separate narrower window from the
variant-calling one — it is now used for exactly the statistic it was
published for, rather than sitting unused.

**The scan refuses rather than guessing**, and `usable=False` is kept distinct
from "no LOH found":

- **haploid species** — "there is no heterozygosity to lose"
- **too few markers** — "LOH needs genome-wide variants; a VCF restricted to
  resistance genes cannot support it"
- **median heterozygous fraction of zero** — "either this is not a
  heterozygous diploid, or the VCF was produced in haploid mode"

Verified on a synthetic genome-wide VCF with a seeded tract at
`chr3:100000-200000`: recovered exactly, with no false positives on the same
genome without a tract. Adjacent candidate windows merge into tracts, since
LOH occurs as tracts rather than isolated windows.

### 10.6 LOH wired through to calls

`LOHMap` lets an individual call be tested against the tracts. This is the
point of computing LOH at all: a **homozygous** resistance variant inside an
LOH tract most likely became homozygous by losing the other haplotype, not by
mutating twice independently. In *C. albicans* that is a documented route to
azole resistance, and it is mechanistically different from two independent
hits — it is the event that removes the buffering the heterozygous state had.

Caveats: `homozygous_by_loh` for a homozygous call in a tract,
`in_loh_tract` otherwise. `LOHMap.unassessed()` keeps "LOH was not assessed"
distinct from "no LOH found", so an un-scanned run cannot imply absence.

Demonstrated end to end: a genome-wide VCF with a seeded tract at
`chr3:100000-200000` and a homozygous ERG11 Y132F at `chr3:150000` yields

```
  [MATCH] ERG11 Y132F  hom_alt  AF=0.99 (FORMAT/AD)
         evidence 1: engineered in same susceptible background, effect confirmed
         ! homozygous_by_loh
```

with the tract listed and the mechanism stated in the limitations section.

### 10.7 Still synthetic

Every VCF used to develop and test this has been written by hand or
generated. **The tool has never seen real sequencing data.** That is now the
largest single risk to the design, larger than any remaining feature gap, and
the next thing that should happen.

---

## 11. First contact with real sequencing data

Until now every VCF the package had seen was one I wrote. This section records
what happened when it met real data, including a design bug that only real
data could expose.

### 11.1 The pipeline

Public SRA run `SRR1635038` (*C. albicans* SC5314 derivative YJB12893), 0.41
Gbase, aligned to the NCBI SC5314 reference `GCF_000182965.3` (14,282,666 bp,
8 chromosomes, 6,245 genes).

```
bwa mem -> samtools sort -> bcftools mpileup/call -> bcftools filter -> bcftools csq
```

91.29% of reads mapped, **25.8x mean depth**, 85,217 raw variant lines →
79,677 PASS → 37,756 carrying consequences. Reproducible with
`examples/make_real_vcf.sh`.

### 11.2 What worked first time

| check | result |
|---|---|
| allele fraction measured | **85,326 / 85,326 (100%)**, all `FORMAT/AD` |
| multi-allelic handling | 109 lines split to 109 extra alleles, one variant per ALT |
| heterozygous SNP density | **1 per 171 bp** (literature: ~1 per 267 bp) |
| median het per 10 kb | **53** — the `DEFAULT_WINDOW` docstring estimated 37 |
| contig lengths | parsed from `##contig`, summing to exactly 14,282,666 bp |

### 11.3 Gene naming, vindicated on real data

The NCBI reference — the one most people align to — **does not use the name
FKS1**. It calls the echinocandin target `GSC1`, and it calls FCY1 `FCA1`.
FungAMR uses FKS1 and FCY1. Both resolved:

```
  GSC1    16 variants  -> FKS1
  FCA1     6 variants  -> FCY1
```

Without species-scoped synonym resolution, a VCF annotated against the
standard reference would have matched **zero** echinocandin or flucytosine
records. This was built from reasoning about FungAMR's gene column; real data
confirms it was not a hypothetical.

`ERG251` carried 3 variants and surfaced as novel, which is the behaviour the
curated panel exists for.

### 11.4 The bug: the LOH statistic was wrong

`scan()` compared the **fraction** of variant sites in a window that were
heterozygous. On real data:

```
  het       83,507  (97.9%)
  hom_alt      814  ( 1.0%)
```

A VCF contains **only variant sites**. Homozygous-reference positions are not
written to it at all. So het/(het+hom) sits at 1.0 in nearly every window,
the genome-wide median came out at **1.000**, and **no window could ever be
flagged**. The scan reported "0 LOH candidates" on a genome that has LOH.

Worse, the implementation built its windows *from the variants present*, so
the 116 windows holding no variants were never constructed — and those are
exactly what an LOH tract produces.

**An LOH tract is not homozygous calls. It is the absence of heterozygous
calls.**

The fix: count heterozygous sites per window of genome, enumerate every
window from the contig lengths, and compare against the genome-wide median.
On the same sample that gives a median of 53 het per 10 kb and finds
**2,708,120 bp (19.0% of the genome)** in depleted tracts, the largest
530 kb on chromosome 3 with a further 330 kb adjacent.

Also added: `min_consecutive` (default 3), because LOH comes as tracts and an
isolated depleted window is noise — this took 317 depleted windows down to 14
tracts of 50 kb or more.

### 11.5 Why the tests did not catch it

The synthetic fixture seeded its "LOH" region with **homozygous variants**,
which is not what a VCF contains. The fixture encoded the same misconception
as the code, so the test suite passed — 318 tests, including seven
specifically about LOH.

This is the clearest example in the project of a test that cannot be trusted
because it shares an assumption with the code it tests. The fixture now
models a tract as the absence of heterozygous calls, and
`TestTheStatisticRealDataCorrected` pins the behaviour.

### 11.6 A limit that cannot be fixed, only stated

From a VCF alone, a window with no heterozygous calls is indistinguishable
from a window with no read coverage. An unmappable region, a deletion and a
genuine LOH tract all look identical. On the real sample **98 of 272
candidate windows held no variants at all**.

The scan now flags `coverage_uncertain` per candidate and says so in its
summary, and accepts `covered_regions` to resolve it. The telomeric
candidates (chromosome 5 and 7 at coordinate 0) are the likely artefacts, and
they are flagged rather than silently reported as LOH.

### 11.7 ERG11 in a susceptible strain

SC5314 is the fluconazole-**susceptible** reference. Two ERG11 substitutions
matched FungAMR with a resistance direction:

```
  [MATCH] ERG11 K128T  het  AF=0.35   confidence 8 (resistance)
  [MATCH] ERG11 D116E   het  AF=0.50   confidence 3 (resistance)
```

Both are known SC5314 polymorphisms, not resistance drivers. Both were
flagged `conflicting_evidence` and `heterozygous_evidence_gap` — so the
signed-confidence model and the zygosity caveat did the work they exist for,
rather than the tool reporting a susceptible reference strain as resistant.
This is the single most useful real-data result in the project: it shows the
caveats are load-bearing, not decoration.

### 11.8 Still outstanding

- `bcftools csq` support (`BCSQ`) was added for this work. It is
  haplotype-aware, which is the right annotator for an obligate heterozygote.
- A **resistant** clinical isolate has not yet been run. SC5314 validates the
  zygosity, naming, LOH and caveat machinery, but not a true positive
  resistance call on a real resistant sample.
- The LOH tracts have not been checked against published SC5314 LOH maps.

---

## 12. Compound heterozygosity: does a wild-type copy remain?

### 12.1 The idea

Two heterozygous mutations in one gene are not one fact. They are two very
different facts, and which holds depends on phase:

- **cis** — both on the same haplotype. The other haplotype is intact, so one
  wild-type copy of the gene remains. Buffered.
- **trans** — one on each haplotype. **No haplotype is wild-type.** For a
  loss-of-function mechanism this is functionally equivalent to a homozygous
  genotype, while every individual call still reads "heterozygous".

No antifungal resistance tool found in this project's survey makes this
distinction. It only arises in a diploid, which is why it does not exist for
*A. fumigatus* or *C. auris* — the same reason the rest of this package has a
gap to fill.

### 12.2 It is not a hypothetical

On the real SC5314 VCF, six panel genes carry more than one heterozygous
coding variant:

| gene | heterozygous coding variants |
|---|---|
| TAC1 | **10** |
| FCY2 | 6 |
| ERG11 | 2 (K128T, D116E) |
| ERG251 | 2 |
| FCY1 | 2 |
| FKS1 | 2 |

Every one was unresolved, because `bcftools call` emitted **83,817 unphased
`0/1` genotypes and not a single phased one**.

### 12.3 bcftools csq assumes a phase it does not have

`bcftools csq -p a` builds haplotypes "regardless of phase". On unphased
input its compound (`*`-prefixed) consequences therefore rest on an arbitrary
haplotype assignment. `analyse()` flags that rather than trusting it.

### 12.4 Resolving phase from the reads

`examples/readbacked_phase.py` measures phase directly: for two heterozygous
positions, `samtools mpileup --output-QNAME` gives the base each read carries
at each position, and the reads say whether the two alternate alleles travel
together. 13 pairs resolved:

```
gene     pair             dist   cis  trans  reads  verdict
ERG11    149319/149354      35    13      0     13  cis
FCY1     112282/112428     146    11      0     11  cis
FKS1     506006/506151     145     6      0      6  cis
TAC1     417020/417030      10    23      0     23  cis
TAC1     418726/418729       3    18      0     18  cis
...
```

Feeding the phased VCF back through the library turns "unknown" into an
answer for ERG11, FCY1 and FKS1:

```
UNPHASED:  6 genes compound, 6 unresolved
PHASED:    6 genes compound, 3 in cis (one wild-type copy remains),
                             3 unresolved
```

ERG251, FCY2 and TAC1 stay unresolved because at least one pair in each is
too far apart for a fragment to span, and a gene is only resolved when every
pair is. That conservatism is deliberate.

### 12.5 The caveat that limits this result

**In this sample, cis was the trivial expectation.** SC5314 reads were
aligned to the SC5314 reference, and that reference *is* haplotype A. Every
variant therefore sits on haplotype B by construction, so cis is what the
experimental design forces, not what biology chose.

So the all-cis result validates that the **method works** — it does not
demonstrate a biological finding. Detecting *trans* requires a strain
diverged from the reference, where variants arise on both haplotypes relative
to it. A clinical isolate from a different patient is the proper test, which
is what the Ford et al. patient-9 pair provides.

This is recorded because it would be easy, and wrong, to present 13/13 cis as
a result about *C. albicans* rather than about the alignment design.

### 12.6 The proper test: four clinical isolates

The same measurement was run on the four Ford isolates whose BAMs were
retained (`data/validation/phased/`). Unlike SC5314 these are clinical
isolates diverged from the reference, so cis is not forced by the alignment
design. All four phased cleanly:

| isolate | genotypes phased | compound genes | cis | unresolved |
|---|---|---:|---:|---:|
| 1002 (SRR1542425) | 18 | 7 | CDR1, FCY1, FKS1 | CDR2, FCY2, MRR1, TAC1 |
| 3731 (SRR1544598) | 14 | 4 | FCY1, FKS1 | FCY2, TAC1 |
| 3733 (SRR1544616) | 14 | 4 | FCY1, FKS1 | FCY2, TAC1 |
| 3795 (SRR1544621) | 10 | 2 | — | FCY2, TAC1 |

**No resolved pair was trans**, so read-backed phase removed no wild-type
copy in these genes. Every unresolved gene has at least one pair beyond the
~300 bp fragment reach, which is the honest ceiling rather than a failure.
`examples/phase_recovery.py` reproduces the before/after table.

### 12.7 Limits

- Range is bounded by the **fragment** length, not the read length: both
  mates of a fragment carry one read name, so a pair is linked across the
  whole insert. The cohort's 90th-percentile insert is 288-323 bp, and pairs
  319 bp apart returned 0-3 shared reads. Long reads or a dedicated phaser
  (WhatsHap, HapCUT2) would extend it.
- The library deliberately does not phase. It consumes phase and says plainly
  when there is none. Producing phase needs reads, which is an alignment-stage
  job, so it lives in `examples/`.

---

## 13. Reproducing a published finding from raw reads

### 13.1 The test, fixed before the data was run

Ford et al. 2015 (eLife, doi:10.7554/eLife.00662) reports for **patient 9**:

- recurrent LOH on the **right arm of chromosome 3**, a region it says
  contains CDR1, CDR2 and MRR1
- "the presence of a homozygous mutation in **MRR1** ... together with
  chromosome 3R LOH"
- chr5L LOH (containing ERG11 and TAC1) is recurrent in patients **1, 14, 15
  and 43** — explicitly *not* patient 9

Isolate `3795` (SRA `SRR1544621`) has fluconazole **MIC 128 µg/mL**. The
reference coordinates place the genes independently of the paper:

```
MRR1  NC_032091.1 (chr3, 1,799,298 bp)  1,329,263  -> right arm
CDR1  NC_032091.1                       1,146,045  -> right arm
CDR2  NC_032091.1                       1,047,887  -> right arm
ERG11 NC_032093.1 (chr5, 1,190,845 bp)    148,115  -> left arm
TAC1  NC_032093.1                         416,400
```

### 13.2 What mycoamr found, from reads alone

87× depth, 88,266 variants, 65,145 heterozygous, 19,433 homozygous.

```
chr3 right-arm LOH: 630,000 bp in 3 tracts
  1,040,000-1,400,000 (360,000 bp)   <- MRR1, CDR1, CDR2

[NOVEL] MRR1 Q350L   hom_alt  AF=1.00  IN-LOH
        ! homozygous_by_loh
[NOVEL] MRR1 S757P   het      AF=0.51  IN-LOH
        ! in_loh_tract

MRR1   IN LOH     CDR1  IN LOH     CDR2  IN LOH
ERG11  no         TAC1  no
```

Both positive predictions hold, and **the negative control holds too**:
ERG11 and TAC1 are outside any LOH tract, which is what the paper implies for
this patient. Present where the paper says present, absent where it says
absent.

The `homozygous_by_loh` caveat — built from reasoning, not from this data —
fired on exactly the gene the paper names.

### 13.3 What this is not

- The paper names **no specific amino-acid substitution** in its text, so
  `Q350L` cannot be claimed as "the same mutation". The claim that matches is
  the weaker and still meaningful one: *a homozygous MRR1 mutation inside a
  chr3R LOH tract*.
- The genome-wide LOH figure (4.52 Mb, 33 tracts) is **not** comparable to
  the paper's, which used a different method (500 bp windows, two-isolate
  heterozygosity contrast) and reported per-event tracts.
- **The susceptible control (isolate 1002, MIC 0.125) had not finished when
  this was written.** Until it has, strain background cannot be fully
  separated from acquired LOH: 1002 and 3795 are the same patient and clonal,
  which is why the pair was chosen, but the comparison is the part that makes
  the inference sound. The 3795 result stands on the paper's prediction; the
  control is what would make it stand on this data alone.

### 13.4 Compound heterozygosity dropped in the resistant isolate

| | compound-het panel genes |
|---|---|
| SC5314 (susceptible reference) | 6 — ERG11, ERG251, FCY1, FCY2, FKS1, TAC1 |
| 3795 (MIC 128) | 2 — FCY2, TAC1 |

Consistent with LOH removing heterozygosity, and the median heterozygous
density per 10 kb fell from 53 to 26. Suggestive, not established: these are
different strains, and the control is needed.

## 14. The gene tokens that name more than one gene, or none

ROADMAP originally deferred a decision on `Fks1`/`Fks2`, `Pdr1`/`Pdr3`,
`Hap1A`/`Hap1B` and `Fcy2J`/`Fcy2L`; the decisions below resolve them. The
tokens look alike, and the punctuation does not tell them apart. Reading the
rows shows they are four different things.

### 14.1 What the rows say

All 16 rows carrying a slash or " or " are *N. glabratus*, except one
*C. albicans* row.

| token | n | mutation | what it is |
|---|---|---|---|
| `Fks1 or Fks2` | 4 | S629P, conf 8 | the source could not say which paralogue |
| `Fcy2J`, `Fcy2L` | 5 | I384F, E342X, W291X, Q396X, E238_V277dup | distinct genes, distinct mutations |
| `Hxt4/6/7`, `Hxt6/7` | 4 | Deletion | several genes deleted together |
| `Hap1A`, `Hap1B` | 2 | Deletion | distinct genes, opposite phenotypes |
| `Chr3/Chr5/Chr7` | 1 | Trisomy | not a gene |

The decisions follow from the rows, not from the token shape:

- **`Fks1 or Fks2` is a disjunction.** FungAMR's own note reads "FKS may be
  FKS1 or FKS2." Echinocandin resistance is reported against "FKS" in much
  of the literature and the two are genuine paralogues, so the attribution
  cannot be recovered. Indexing under neither loses a confidence-8 record;
  indexing under one invents a fact. It is indexed under both, flagged.
- **`Hxt4/6/7` is a conjunction**, a combined knockout. Reading the slash as
  "or" would assert that deleting Hxt4 alone confers the phenotype, which
  the study does not show. The same punctuation, the opposite meaning.
- **`Hap1A` and `Hap1B` are distinct genes**, settled by their notes:
  deleting one "did not change sensitivity", the other "led to increased
  sensitivity". Two haplotypes of one gene could not carry separately
  reported opposite phenotypes. Not haplotype suffixes, as assumed.
- **`Fcy2J` and `Fcy2L` are distinct genes**, each with its own mutations.
  All negative-direction confidence.
- **`Chr3/Chr5/Chr7` is not a gene.** The note says "No candidate genes,
  whole genome sequencing done."

### 14.2 The chromosome rule had to be anchored, not a substring

Scoping the last case revealed it is not one row but **273**. FungAMR records
aneuploidy and segmental duplication against the chromosome: `Chr1`–`Chr9`,
`ChrR`, and `ChrV`/`ChrIV` in Roman numerals, singly and in comma- or
slash-separated lists, with mutations reading `Trisomy`, `Chr5x1`, `Chr1x2`,
`Segmental duplication`. A first rule required a *list*, so every
single-chromosome row would have been indexed as a gene.

A substring test for "chr" is worse, and this is the important part:
**`Cytochrome b` contains it.** That is a real gene, the QoI target, carrying
G143A (45 records) and F129L (13) — the best-attested resistance mutation in
the mould literature. A substring rule would have silently discarded it. The
rule is anchored to the whole token, and `Chs1` and `Cytochrome b` are
tested to survive it.

Excluded per species: *C. albicans* 92, *A. fumigatus* 12, *C. auris* 5,
*N. glabratus* 0, and **_C. neoformans_ 106 against 105 gene records** —
more than half that species' content is chromosome-level. That is not a
parsing artefact: aneuploidy, particularly Chr1 disomy carrying ERG11 and
AFR1, is a principal route to azole resistance in *C. neoformans*. The
library annotates point mutations and says so; it does not model aneuploidy,
and these rows are counted and reported rather than silently dropped.

### 14.3 Why the ambiguity flag is not simply "this token was vague"

`Fks1 S629P` holds 112 records, only 4 of them from the ambiguous token;
`Fks2 S629P` holds 4, all of them, and none at all before the expansion. A
flag that fired on membership alone would caveat a well-attested Fks1 match
because one further paper was vague about which paralogue it sequenced. It
fires only when **every** record for a gene and mutation came from an
ambiguous token.

Still open: `Pdr1`/`Pdr3` was listed in ROADMAP but no row in the release
carries that token, so there is nothing to decide. It is dropped from the
list rather than left standing.

## 15. The paired comparison, with the control

Both isolates of Ford patient 9 rebuilt from raw reads at matched depth
(7,000,000 read pairs each; 87.5x for 1002, 87.1x for 3795), so the
comparison measures biology rather than sequencing effort.

- **1002**, the progenitor, fluconazole MIC **0.125 µg/mL**
- **3795**, the resistant descendant, MIC **128 µg/mL** — a 1024-fold rise

### 15.1 All three pre-registered predictions hold

| prediction | result |
|---|---|
| chr3R LOH containing MRR1, CDR1, CDR2 | **acquired** — absent in 1002, present in 3795, all three |
| a homozygous MRR1 mutation inside it | **MRR1 Q350L, hom_alt, AF 1.00, in tract**, flagged `homozygous_by_loh` |
| chr5L (ERG11, TAC1) *not* in a tract for this patient | **holds** — absent in both isolates |

§13 could only say the 3795 result matched the paper's prediction. With the
progenitor it says more: those three loci were **not** in LOH before, so the
tracts were acquired across the interval in which the MIC rose. That is the
inference the control exists to license, and it now rests on this data rather
than on the paper's expectation.

### 15.2 Genome-wide, heterozygosity collapses

| | 1002 (MIC 0.125) | 3795 (MIC 128) |
|---|---|---|
| heterozygous variants | 100,243 | 65,145 |
| homozygous-alt variants | 6,054 | 19,433 |
| median het per 10 kb | 63 | 26 |
| LOH tracts | 12 | 33 |
| LOH total | 916,237 bp | 4,516,237 bp |
| homozygous by LOH | 0 | 8 |
| genes with compound heterozygosity | 7 | 2 |

Heterozygosity roughly halves, homozygous-alt calls more than triple, and LOH
grows 4.9-fold. The fall in compound-heterozygous genes from 7 to 2 is the
same event seen from the other side: LOH removes the second allele that a
compound heterozygote requires.

### 15.3 Resistance calls separate cleanly

The susceptible progenitor returns **zero** resistance matches; the resistant
descendant returns two, both in ERG11 and both gained:

- **ERG11 K143R**, `hom_alt`, AF 1.00 — 59 FungAMR records, 20 for
  fluconazole, best confidence **+8**
- **ERG11 F126L**, `het`, AF 0.50 — 14 records, 6 for fluconazole, best
  confidence **+8**

Neither attribution is ambiguous. This is a cleaner separation than the
SC5314 run in §11.7, where a susceptible reference strain matched two ERG11
substitutions and the caveats had to carry the weight.

### 15.4 What this does *not* show, and one result that complicates it

**ERG11 is not inside any detected LOH tract in either isolate, yet K143R is
homozygous at AF 1.00.** So homozygosity there did not arise by the mechanism
this package detects. Three explanations fit and the data cannot separate
them: a focal conversion event shorter than the 10 kb window; mitotic
recombination too small to register as a tract; or a genuine independent
second mutation. Reporting it as `homozygous_by_loh` would have been wrong,
and the tool does not — that flag appears on MRR1 Q350L and not on K143R,
which is the correct distinction.

It also means the buffering story for this isolate runs through **two**
routes at once: LOH-driven homozygosity at MRR1 and non-LOH homozygosity at
ERG11. Both remove a wild-type copy; only one is visible as a tract.

**This is one patient.** It is prediction 1 of §4a in STRATEGY.md confirmed
for a single clonal pair, which is a worked example and not a measured
effect. The test that matters is patient 42, whose MIC does not change at
all (256 → 256): if its zygosity transitions look like patient 9's, the
thesis is wrong.

Still unquantified: Q350L cannot be claimed as "the mutation Ford found",
because the paper names no specific substitution in its text (§13.3). The
claim remains the weaker and still-correct one — a homozygous MRR1 mutation
inside an acquired chr3R LOH tract, in the isolate whose MIC rose.

## 16. The negative control holds

Patient 42, both isolates at matched depth (97.9x and 88.5x, 7,000,000 read
pairs each), fluconazole MIC **256 µg/mL in both**. The pre-registered
prediction was that it should *not* show what patient 9 showed.

### 16.1 The contrast

| | patient 9 (0.125 → 128, 1024-fold) | patient 42 (256 → 256, no change) |
|---|---|---|
| chr3R tract over MRR1, CDR1, CDR2 | **acquired** — absent, then present | **shared background** — present in both |
| chr5L (ERG11, TAC1) | in no tract, either isolate | in no tract, either isolate |
| resistance matches | 0 → 2 | 2 → 2 |
| resistance calls gained | 2, both ERG11, one homozygous | **0** |
| `unbuffered_after` | **0 → 1** | **1 → 1** |

The patient whose MIC rose 1024-fold went from no unbuffered resistance
mutation to one, and acquired an LOH tract over three resistance genes. The
patient whose MIC did not move stayed at one and acquired nothing: its chr3R
tract is present in **both** isolates, so it is inherited background rather
than an event in the interval.

That is prediction 1 of STRATEGY.md §4a holding on a positive and a negative
case. It is also coherent as biology: patient 42 is a stably resistant
lineage, already unbuffered at both time points, which is what an MIC of 256
at both ends describes.

### 16.2 A mean depth of 97.9x hid a 22% hole

Isolate 3731 reported 281 coverage-uncertain LOH candidates against 3733's
14. Generating the coverage track explained it: **3731 has adequate depth
over only 11,180,000 of 14,282,666 bp — 78.3% of the genome** — while the
other three isolates are all above 99.5%.

Its *mean* depth is the highest of the four. The depth is simply very
unevenly distributed, so the mean is the wrong summary and would have been
believed without the coverage check.

Consequences, kept separate because they differ:

- **3731's genome-wide LOH total is not usable.** Of its 4,066,237 bp of
  called LOH, roughly 3 Mb lies in inadequately covered regions, where
  absence of heterozygous calls is uninformative. Supplying coverage moved
  its uncertain count from 281 to 276 rather than to 0, which is the correct
  behaviour: coverage did not resolve those candidates, it confirmed they
  are unresolvable.
- **The locus-level conclusions stand.** All five genes of interest — MRR1,
  CDR1, CDR2, ERG11, TAC1 — are in adequately covered windows in all four
  isolates, checked explicitly. So "shared background" for chr3R and "absent
  in both" for chr5L are not artefacts of missing reads.

This is the clearest case so far for why `--coverage` had to exist. Without
it, 3731 would have contributed a 4.07 Mb LOH figure to the cohort analysis
with nothing marking three quarters of it as unmeasured.

### 16.3 What this still is not

**Two patients.** A positive and a negative case, which is a great deal
better than one, and still not a measured effect. The cohort has ten serial
series with MIC fold-changes from 1x to 1024x; the rank correlation across
all ten is the test, and it needs the remaining 38 isolates.

Patient 42's 7 gained calls are all novel, all heterozygous, and all in
DAL81 — seven in one gene at once, which is more likely a divergent
haplotype or a mapping artefact in that region than seven independent
events, and none is a resistance match. Noted, not interpreted.

## 17. Prior-art search: the novelty claim narrows

The documented search is complete: 24 queries through Europe PMC, PubMed and
OpenAlex, 358 unique query records from top-25 results, plus citation chains
for Ford 2015 (359 citing works, top 200 retrieved), Scott 2026 (5),
Gador-Whyte 2026 (2) and Selmecki 2006 (820, top 200). Search date was
2026-12-13. Query q05 ("in trans") returned 13,769 Europe PMC hits and was
discarded as non-specific; q19-q24 are the refined replacements.

Ford et al. 2015 (`doi:10.7554/eLife.00662`) is the direct precursor: 43
isolates from 11 patients, MIC-linked serial sampling, and an explicit link
between LOH and acquired fluconazole resistance. It reports persistent chr3R
LOH in patients 1, 9, 14, 16, 42 and 59, chr5L LOH in patients 1, 14, 15 and
43, and a homozygous MRR1 mutation with persistent chr3R LOH in patient 9.
It used single-colony isolates and did not resolve per-variant allele
fraction or phase.

Scott et al. 2026 (`doi:10.1099/mgen.0.001659`) is the closest modern study:
101 bloodstream isolates from 55 patients, 19 serial sets, extensive LOH,
aneuploidy and CNV, and heterozygous ERG251 W145* as a driver of azole
tolerance. All isolates were fluconazole-susceptible by EUCAST MIC, so MIC
changes could not be tested; chromosome-level heterozygosity was compared
against supra-MIC tolerance (SMG), not MIC.

The defensible statement is therefore narrow: prior work established that
LOH can accompany acquired azole resistance and that heterozygosity can
modulate tolerance without changing MIC, but no direct prior test was found
for per-variant, read-backed zygosity and cis/trans phase transitions scored
against MIC changes. This is not proof that nobody has tested it, and no
priority claim is made.

## 18. Capability cases: states a mutation list cannot express

`data/validation/capability_cases.md` and `.json` make the distinguishing
states concrete on the two retained patient pairs. Patient 9 (1002, MIC
0.125 -> 3795, MIC 128) goes from zero unbuffered resistance mutations to one:
ERG11 F126L is absent and then heterozygous at AF 0.50 (buffered); ERG11
K143R is absent and then homozygous alternate (unbuffered). The MRR1/CDR1/CDR2
chr3R tract is absent and then present, while the ERG11/TAC1 chr5L tract is
absent in both.

Patient 42 (3731 -> 3733, MIC 256 both) shares the same ERG11 F126L/K143R
states and the same chr3R LOH background in both isolates. It gains no
resistance calls and remains at one unbuffered mutation. The contrast is
illustrative, not a causal test.

Read-backed phasing resolved 18, 14, 14 and 10 genotypes in 1002, 3731, 3733
and 3795. Every resolved pair was cis; no natural trans compound
heterozygote was found. The synthetic cis-to-trans control in
`tests/test_transitions.py::TestPhaseMakesTransVisible` is the only trans
demonstration and reports `buffer_losses=1` from identical variant lists.
Heterozygosity alone therefore does not settle buffering; phase can change
the interpretation while VCF, FUNGAR and ChroQueTas outputs remain unchanged.

## 19. FUNGAR expansion and the ChroQueTas scope-out

FUNGAR was extended from four to eight isolates from four patients, adding
patient 1 (SRR1548194 MIC 0.25 -> SRR1554083 MIC 96) and patient 14
(SRR1554184 MIC 1.5 -> SRR1554289 MIC 96). Selection was the first two
eligible patients in table order after excluding used isolates, blank MICs,
MIC 4 and patients without both VCF-linked extremes; no genotype information
was used. Settings remained v2.0.3, code 12, `--min-support 3`, effective
ORF 20 aa, 10% query cover, 95% identity and both mates, with 6 threads.

The runs took 100, 75, 67 and 81 seconds and produced 17, 38, 17 and 14
mutations. Across all eight isolates the shared loci include ERG11 K143R,
F126L, R467K and V437I; CAP1 M140I; MRR1 L248V, V341E, Q350L and E1020Q; MRR2
V451A; and UPC2 A643V/I142S. Patient 1 gains ERG11 R467K as a homozygous call
inside an acquired LOH tract; patient 14's ERG11 V437I goes from heterozygous
to homozygous as the locus enters LOH. FUNGAR reports the same substitutions
but not zygosity, allele fraction, LOH or phase.

The comparison is descriptive. There are no variant-level truth labels for
the four added isolates, and raw substitution counts are not comparable
because mycoamr covers all annotated genes while FUNGAR covers its database.
The MRR1 S171P/L171P difference is a reference/database discrepancy at one
codon; mycoamr-only MRR1 V27I/S757P/G947S and FUNGAR-only ERG11 L238F (3
reads) are review items.

FUNGAR can emit comma-separated gene fields such as
`Cdr1, Erg11_P10613`. The comparison now skips ambiguous multi-gene rows and
retains the resolved single-gene row when present, avoiding a double-counted
ERG11 V437I. The original four-isolate comparison was rerun after this change
and its truth scores were unchanged.

ChroQueTas was not run. v1.0.1 accepts a genome/proteome or GenBank input,
not FASTQ/BAM, and requires assemblies that this cohort does not have. It
screens 8,285 of 35,792 FungAMR mutations in 57 of 95 species, is coding-only,
and cannot represent CNV, aneuploidy, allele fraction, zygosity or phase.
`notes/chroqueta-scope.md` records this as an input incompatibility, not a
negative tool result. It also lists the minimum protocol a reviewer would
need to make the comparison fair.

## 20. FungAMR edge-case decisions

The edge-case audit is recorded in `notes/database-edge-cases.md`. The loader
reads 35,791 of 35,792 rows (one unparseable confidence) into 40,398 records
across 95 species. The decisions are:

- ERG251 has zero database records. Calls remain novel panel-only variants,
  with zygosity, but cannot be called resistant from FungAMR.
- Promoter records are 36 rows, all indels, and none are C. albicans:
  `PbCyp51 promoter` 15, `Mfs1 promoter` 8, `Cyp51 promoter` 7 and
  `Cyp51A promoter` 6. They stay separate from coding genes; the read-based
  path does not infer them and does not claim they were assessed.
- Structural records (898 CNVs, 1,548 tandem repeats, 642 indels, 478
  loss-of-function, 51 other) are retained with their raw notation but are
  not matched by the substitution path. No CNV/aneuploidy caller is run.
- Chromosome/aneuploidy rows total 244, of which 92 are C. albicans; they are
  excluded from the gene index via `is_aneuploidy_record`. LOH is computed
  separately: FungAMR has no LOH term, and LOH must not be relabelled as CNV.
- `Fks1 or Fks2` has 4 ambiguous records (S629P, anidulafungin,
  *Nakaseomyces glabratus*), while direct Fks1 S629P has 108. The disjunctive
  token stays indexed under both genes with `AMBIGUOUS_GENE_ATTRIBUTION`;
  direct evidence clears the caveat. Pdr1 (1,352 records) and Pdr3 (34) stay
  distinct; no rule merges them.
- Combination rows total 5,502. The matcher requires partners and otherwise
  retains `COMBINATION_INCOMPLETE`; it does not flatten a combination into
  independent evidence.
- Confidence directions are kept separate (22,532 sensitivity, 17,866
  resistance) and conflicts stay visible as `CONFLICTING_EVIDENCE`.
- Stop codons use `X` in 514 records and `*` in none; 151 records are
  synonymous. Current calls are unaffected, but a future stop-gained match
  must try both spellings without rewriting provenance.

## 21. Variant truth-set expansion (2026-12-15)

The scored variant truth set held six evaluable labels (2/0/0/4), so
every Wilson interval spanned 0.34–1.00 (n=2 per proportion).
`examples/build_variant_truth_expansion.py` now labels documented
locus–isolate cases already measured in this repository: ERG11
K143R/F126L in both patient-42 isolates (§16.1, §18), ERG11 R467K
absent/gained in patient 1 (§19), and ERG11 V437I buffered/gained in
patient 14 (§19). Ford et al. name no substitution (§13.3), so these
rows source the locus to the cohort-VCF measurement (FUNGAR-concordant)
and the MIC to Ford Table 1 — they do not claim the paper named the
alleles. §19's "no variant-level truth labels for the four added
isolates" is superseded for the two ERG11 loci only.

Expanded result (`data/validation/truth_report_expanded.*`, 63 rows,
56 evaluated): 14 evaluable variant labels score 7/0/1/6 —
precision 1.00 (CI 0.65–1.00, n=7), recall 0.875 (CI 0.53–0.98, n=8).
The FN is V437I in SRR1554289: expected=1 follows the MIC 1.5→96 and
het→hom_alt trajectory, but FungAMR carries a fluconazole sensitivity
record, so the drug-scoped rule abstains. Labelling only loci the
rule already passes would have cherry-picked the set.

Six Coste et al. 2007 ERG11 labels (S405F/Y132H,
`data/coste2007_cohort.tsv`) were added as PENDING: no VCF exists yet,
the evaluator skips them, and they enter no interval — the same
treatment Scott's ERG251 W145* row already had. Group-C S405F labels
are TAC1-confounded (DSY2321 carries S405F susceptible) and flagged
for revisit when scored. TAC1 alleles stay unlabelled until the
dM677 deletion spelling is verified against a real call.
Orthogonal concordance remains caller agreement on shared sites,
not accuracy, and is not used as a substitute for these labels.
