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

Table 4's drug columns could not be read directly: PMC serves a bot check,
the journal returns 403, and the article is `isOpenAccess: N`, so the
Europe PMC full-text API and the NCBI OA package both refuse it. The
assignment was therefore settled from the values themselves.

For the azole cases the table reports **two** values per isolate; for the
echinocandin cases, **three**. The three were first read as
FLU/VORI/CASP. That reading cannot be right. Take SP1274, labelled
echinocandin resistant with mechanism GSC1 S645P -- the canonical FKS1
hotspot echinocandin mutation -- whose values are ">8 R, 2 R, 0.25 S".
Caspofungin's *C. albicans* breakpoint is S <= 0.25, so under FLU/VORI/CASP
the isolate reads caspofungin-**susceptible**, contradicting both its own
label and its mechanism. Read as CASP/MICA/ANI it is coherent: >8 R, 2 R,
0.25 S, echinocandin resistant, S645P explaining it. The same holds for
SP1350 ("4 R, 2 R, 0.5 I") and SP5052 ("8 R, 4 R, 1 R").

So the echinocandin cases report the three echinocandins and **no
fluconazole MIC at all**. Their earlier fluconazole values were an artefact
of the column guess. Those three series are excluded, and the same applies
to the *C. tropicalis* echinocandin pair PA3550.

Breakpoints used: fluconazole *C. albicans* S <= 2, SDD 4, R >= 8;
caspofungin S <= 0.25, R > 0.5 (CLSI M60).

**This is inference from breakpoints, sample labels and reported
mechanisms, not a direct read of the typeset table.** It is strong -- three
independent lines agree and the alternative is self-contradictory -- but
the table should still be checked against a copy that a browser can reach.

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
- ***C. parapsilosis***: 1,520 WGS runs in ENA, but the serial sets found
  in the literature (McTaggart PA1947, PA2106) were not sequenced.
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
