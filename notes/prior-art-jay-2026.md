# Jay et al. 2026: the nearest prior art, and the cohort that would fix our power

Found 2026-12-22 by search, not by the FungAMR/ENA join, which could not have
found it: our survey matches FungAMR records to ENA runs by strain label,
and this is a paper with its own per-isolate table.

**"Population genomics of Candida albicans reveals genetic footprints that
allow the prediction of antifungal resistance"**, Jay et al., bioRxiv
10.64898/2026.10.28.762049, posted 28 October 2026. Landry lab
(github.com/Landrylab/Jay_et_al_2026) -- the group behind FungAMR, which
this project uses as its reference database.

## Why it must be cited, and what it narrows

It reports, descriptively, the observation this project treats as its
motivation. From the Results: common Erg11 and Fks1 substitutions were
"predominantly homozygous, and their genes frequently overlapped LOH
tracts", while Upc2 A643V and G648D were "exclusively heterozygous and
showed no gene-overlapping LOH". Extended Data Fig. 5b/5c give per-carrier
heterozygous/homozygous proportions and LOH overlap for 49 high-confidence
substitutions, across 1,153 isolates.

Our Motivation currently rests on FungAMR having no zygosity column, which
is still true of the database. It is no longer true that nobody has looked.
**The claim has to narrow from "zygosity is not recorded or examined" to
"zygosity is not recorded in the database, and where it has been examined it
has been described rather than used."**

## What is still open, quoted

Their predictive models drop zygosity on purpose: "an isolate was a carrier
if it carried any qualifying variant, regardless of zygosity or the number
of variants present." Variant GWAS and random forests use additive dosage.
Zygosity is a two-level code -- "One and two copies of the specified
alternate allele in diploid genotype calls defined heterozygous" -- not a
posterior, and LOH overlap is scored at gene level: the rule "did not
require the entire gene or the substitution itself to lie within the tract."

Wild-type allele retention at a resistance locus is **not addressed**: no
per-carrier allele-fraction test, no phase-resolved compound heterozygosity,
no probability that no wild-type copy remains. That is precisely what this
library computes, so the contribution survives -- but as a measurement and
calibration contribution against a described-but-unused signal, not as the
discovery that zygosity matters.

Note also that they call variants with "ploidy set to two" while reporting
8 triploid, 11 tetraploid and 7 hexaploid isolates. Our extended dosage
states are built for exactly that case. Whether it affects their calls is
not something they discuss and not something to assert for them.

## The cohort, and why it is not usable yet

1,153 isolates, six antifungals, **numeric per-isolate MIC** used as a
quantitative phenotype -- 871 with fluconazole, 659 voriconazole, 611
posaconazole, 766 caspofungin, 667 micafungin, 589 anidulafungin. Resistant
counts: 264/871 fluconazole. 97.7% diploid. Supplementary Table 1 carries
"Isolate identifiers, genome accessions, MIC measurements and associated
metadata".

That is the cohort whose absence caps this project. The v1.18 head-to-head
ran at n=25 and its design sensitivity says it can only detect an increment
3.5 times the observed; at several hundred isolates that constraint is gone.

**But the reads are not public.** Checked directly on 2026-12-22, not taken
from the paper:

| accession | ENA | NCBI SRA | note |
|---|---|---|---|
| PRJNA592373 | 436 runs | 436 runs | mixed species: only **139** are *C. albicans*; also glabratus, parapsilosis, auris |
| PRJNA1496987 | 0 runs | 0 runs | **no BioProject record found at all** |

So the 527 newly sequenced genomes -- about half the cohort -- cannot be
obtained today, and the accession given for them is unreleased. About 626
isolates come from seven prior public studies and are reachable in
principle, by taking Supplementary Table 1's genome accessions rather than
by strain-label matching.

## What this does and does not license

It does not license re-running the v1.18 endpoint on a cohort assembled this
way without a fresh registration written before any association is read. The
temptation is obvious and is the reason to write this down now: the result
we want is a larger-n version of a test that already came back null.

Nothing here changes any reported result. What it requires immediately is
the citation and the narrowed claim.
