# Searching for more serial cohorts

The primary endpoint has ten series and needs about thirty-five for 80%
power at the effect actually observed (rho = 0.464). At n = 10 the
permutation test needs |rho| >= 0.636 to clear alpha = 0.05, so the measured
effect sits *below the detection threshold of the test that was run*: the
null was close to predetermined by the design, not by the biology. This
records what public data could close that gap.

## Found: McTaggart et al. 2020 (PRJNA610214)

`data/mctaggart2020_cohort.tsv`. AAC 64(9):e00402-20, PMC7449159.

A Canadian reference laboratory found 24 sets of sequential isolates
(susceptible first isolate, non-susceptible isolate within six months) and
sequenced twelve pairs. Eleven were confirmed same-strain by sequence type.

**Five *C. albicans* same-strain serial pairs**, each exactly two isolates,
intervals 34-83 days, with per-isolate numeric fluconazole MICs in Table 4.
Two pairs are azole cases with unambiguous MICs (PA0188, 0.5 -> >=256;
PA2062, 2 -> 256); three are echinocandin cases that still carry rising
fluconazole MICs.

**Two *C. tropicalis* same-strain pairs**, one azole (PA3762, FLU 1 -> 32).

The paper does not map isolates to run accessions, but ENA's `sample_alias`
carries the SP specimen IDs verbatim, so the mapping is unambiguous. That
also settles a discrepancy in the paper itself: the Results text calls the
PA3104 endpoint SP5012 while Table 4 calls it SP5052. ENA has **SP5052**,
agreeing with Table 4.

### Verification cut five series to two

The first pass recorded five *C. albicans* series. Checking the MICs
removed three of them, and the correction matters more than the addition.

Table 4 has now been read directly in a browser, after the APIs refused it
(the article is `isOpenAccess: N`, so the Europe PMC full-text endpoint
500s and the NCBI OA package 404s, and scripted fetches of the PMC page get
a bot check). The header row is:

    Organism and patient ID | Specimen ID | Specimen source |
    Interval (no. of days) | FLU | VORI | CASP | MICA | ANI | ST |
    Molecular mechanism of resistance

each drug column carrying an MIC and a Resistance subcolumn.

**For the three echinocandin *C. albicans* cases the FLU and VORI cells are
empty.** Their three values sit in CASP, MICA and ANI:

| isolate | CASP | MICA | ANI | FLU |
|---|---|---|---|---|
| SP1153 -> SP1274 | 0.06 S -> >8 R | 0.015 S -> 2 R | <=0.015 S -> 0.25 S | empty |
| SP1261 -> SP1350 | 0.5 I -> 4 R | 0.06 S -> 2 R | 0.06 S -> 0.5 I | empty |
| SP4920 -> SP5052 | 0.12 S -> 8 R | 0.015 S -> 4 R | <=0.015 S -> 1 R | empty |

The azole cases are the mirror image -- FLU and VORI populated, the three
echinocandin columns empty:

| isolate | FLU | VORI |
|---|---|---|
| SP0206 -> SP0369 | 0.5 S -> >=256 R | <=0.008 S -> 8 R |
| SP2512 -> SP2683 | 2 S -> 256 R | 0.015 S -> 8 R |

So the table reports only the drug class each case was investigated for.
The echinocandin cases have **no fluconazole MIC at all**, and the
fluconazole values first recorded for them were an artefact of reading
three values as FLU/VORI/CASP. Those three series are excluded, as is the
*C. tropicalis* echinocandin pair PA3550 (CASP 0.06 S -> 8 R, FLU empty).

This was first worked out by inference, before the table could be read:
SP1274 is labelled echinocandin resistant with mechanism GSC1 S645P, the
canonical FKS1 hotspot mutation, and caspofungin's *C. albicans* breakpoint
is S <= 0.25, so a FLU/VORI/CASP reading made it caspofungin-susceptible and
contradicted its own label. The direct read confirms that inference cell for
cell. Recorded because the inference was load-bearing for a while, and
because the same reasoning will be needed for any other table that cannot
be fetched.

The read also confirms two details: the PA3104 endpoint is **SP5052**, as
Table 4 and ENA both have it against the Results text's SP5012; and
PA0188's endpoint is genuinely censored, printed as **>=256**.

### What this does and does not buy

**Two** *C. albicans* series, not five: PA0188 (FLU 0.5 -> >=256) and
PA2062 (FLU 2 -> 256). That takes the primary endpoint from 10 series to
12, and power from about 26% to about 32%. The earlier figure of 41% for
15 series was wrong because it counted the three unverified pairs.

It remains the only public addition found, and 32% is not a well-powered
test by any framing.

### Before using it

- **PA0188's endpoint MIC is censored** (reported as >=256), and it is now
  one of only two usable series, so the censoring rule matters more. The primary
  endpoint takes a log ratio, so a censored endpoint needs a stated rule;
  Ford had no censored values.
- **Metadata bug in the submission.** `SRR11235430` is typed
  *Candida albicans* in ENA but its sample title reads
  "Candida glabrata SP1533". SP1533 is not among the paper's five albicans
  pairs. Treated as *N. glabratus* and excluded; do not let a species
  filter on `scientific_name` alone pull it in.
- ***C. tropicalis* is not a drop-in.** The library has panels for
  *C. albicans*, *C. auris*, *N. glabratus* and *A. fumigatus* only. Those
  two series need a panel and a reference genome first.

## Ruled out

- **Scott et al. 2026** (already in the repo). Fluconazole MIC50 is
  effectively constant: 100 of 101 isolates at 0.5 mg/L, one at 1. Zero
  usable series for a MIC endpoint. It does carry `mean_flc_smg`, a
  continuous tolerance phenotype with 74 distinct values over 88 isolates,
  which is a different endpoint rather than more of this one.
- **Haploid species.** *N. glabratus* (9 runs in PRJNA610214) and
  *C. auris* cannot test a buffering hypothesis at all: there is no second
  copy to lose. Excluded on biology, not on data quality.
- **Keyword sweep of all 646 ENA *C. albicans* studies** for
  serial/sequential/longitudinal/within-host/consecutive returned
  transcriptomics and in vitro evolution, no further clinical serial
  cohorts.
- ***C. parapsilosis***: 1,520 WGS runs in ENA, but the serial sets in
  Table 4 (PA1947, PA2106) were not sequenced, and they carry a
  voriconazole MIC rather than a fluconazole one (0.12 -> 0.25 and
  0.06 -> 0.25). The same is true of *C. tropicalis* PA3063.
- **In vitro evolution** (PRJNA1427196, PRJNA1088846): not mirrored to ENA.
  These are laboratory-evolved SC5314, not patient series, so they would
  answer a different question -- though with known ground truth they may
  suit validation rather than the cohort.

## Conclusion

Public serial *C. albicans* cohorts with per-isolate fluconazole MICs appear
close to exhausted at Ford (10 series) plus McTaggart (2). Reaching 35 series is
probably not achievable from public data, which makes this a data
availability ceiling rather than an analysis problem. The realistic options
are to report the primary as the underpowered test it is and lean on the
better-powered analyses of the same isolates, or to move to a phenotype
that varies continuously, such as Scott's tolerance measure.
