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

### What this does and does not buy

Five *C. albicans* series takes the primary endpoint from 10 to 15, which
moves power from about 26% to about 41%. **It does not reach 80%.** It is
worth having -- it is the only public addition found -- but no honest
framing makes 15 series a well-powered test of this effect.

### Before using it

- **Three of the five series have unverified MICs.** The fluconazole column
  for the echinocandin cases was read from flattened HTML where the
  FLU/VORI/CASP assignment is not certain. Those rows are marked
  `NEEDS_VERIFICATION_column_order` and must be checked against the typeset
  Table 4 before they enter any analysis.
- **PA0188's endpoint MIC is censored** (reported as >=256). The primary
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
- ***C. parapsilosis***: 1,520 WGS runs in ENA, but the serial sets found
  in the literature (McTaggart PA1947, PA2106) were not sequenced.
- **In vitro evolution** (PRJNA1427196, PRJNA1088846): not mirrored to ENA.
  These are laboratory-evolved SC5314, not patient series, so they would
  answer a different question -- though with known ground truth they may
  suit validation rather than the cohort.

## Conclusion

Public serial *C. albicans* cohorts with per-isolate MICs appear close to
exhausted at Ford (10 series) plus McTaggart (5). Reaching 35 series is
probably not achievable from public data, which makes this a data
availability ceiling rather than an analysis problem. The realistic options
are to report the primary as the underpowered test it is and lean on the
better-powered analyses of the same isolates, or to move to a phenotype
that varies continuously, such as Scott's tolerance measure.
