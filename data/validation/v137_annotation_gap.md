# v1.37 was scored twice, and only the second attempt is a result

Written 2026-12-28, at the time of scoring.

## The first attempt was void

The first run returned NEGATIVE with permutation P = 1.0000 and a difference
in means of exactly 0.0000. Those are not null-result numbers; they are the
signature of a degenerate input, so it was investigated rather than reported.

Every one of the 50 runs had **zero variants at all ten azole loci and zero
at all four control loci**. A cohort of 50 sequenced genomes cannot have zero
variants at fourteen genes. The VCFs themselves were fine: 86,249 records on
the correct *C. albicans* contigs, none corrupt.

The cause was missing annotation. The v1.37 kernels emitted raw DeepVariant
VCFs and never ran `bcftools csq`. mycoamr matches variants to FungAMR by
protein substitution, so a VCF with no BCSQ field yields zero resistance
calls, and every downstream count is zero by construction.

That first output was discarded, not kept as a result. It never measured
anything.

## The fix

`examples/annotate_v137_calls.py` runs the annotator the rest of the project
uses, with the project's own flags: `--force -p a`. The `-p a` is required
because DeepVariant emits unphased heterozygous genotypes and csq refuses
them otherwise -- the first local attempt without it produced no BCSQ at all
and would have looked like a second failure.

Annotation changes no call. It adds the consequence field the calls lacked.
On the first isolate it took 31,568 records from 0 resistance calls to 43.
All 50 annotated, 0 failures.

## The result that counts

    permutation P = 0.8055, difference in means = -0.000451
    mean evolved 0.000965, mean parents 0.001416, 46 vs 4
    NEGATIVE: neither pre-committed threshold met

The inputs are not degenerate: azole loci carrying a variant range 0 to 1 per
isolate, and 25 distinct values of P(no wild-type copy) appear across the
cohort. The test had something to measure and found no shift. The difference
is very slightly negative -- the parents sit marginally higher than the
evolved lineages -- which is noise at this size, not a reversed effect.

One run, SRR36652868, failed its download at ENA with a CRC error and is
reported, not replaced, as the registration requires. All four parents
survived; the loss is one evolved lineage of 47.

## What this does and does not say

v1.37 asked whether fluconazole selection drives loss of the wild-type copy
at azole loci in these laboratory lineages. The answer is no, at this cohort
size and in this design. Both thresholds stand where they were registered on
2026-12-26 and neither was touched.

The control loci carry no variants at all, so the control comparison the
registration describes could not discriminate anything either way. That is a
limit of the cohort, and it is reported rather than quietly dropped.

## Addendum, same day: one of the two criteria could never have been met

Checking the result rather than filing it turned up a design flaw worth
stating plainly, since it changes how v1.37 should be written up.

The registration required a difference in means above **0.10**. Across all 50
isolates the largest single value of P(no wild-type copy) anywhere is
**0.005666**, and the cohort mean is 0.001001. A difference of means cannot
exceed the largest value present, so the 0.10 bar was **unreachable in this
cohort before a single read was fetched**. Nothing could have passed it.

That does not rescue the result, and the threshold is not being moved -- it
stands exactly where it was registered. But it changes what the NEGATIVE
means:

* the **permutation test is informative**. P = 0.8055 says there is no
  detectable shift between arms, and that is a real null on a real
  comparison;
* the **effect-size criterion is uninformative**. It was dead on arrival and
  contributes nothing either way.

The deeper finding is in the raw values. P(no wild-type copy) is near zero in
every lineage, evolved and parent alike: nothing in this cohort is losing its
wild-type copy at azole loci. These lineages are buffered essentially
throughout. So v1.37 did not fail to find a difference between two populations
that both show the phenomenon; it found a cohort in which the phenomenon
barely occurs at all.

How this should be written up: as no detectable shift under laboratory
selection, in a cohort where the quantity sits near its floor, with the
effect-size bar acknowledged as unattainable. Not as a refutation of
selection-driven wild-type loss, which this design could not have detected at
the scale it set for itself.

Writing an attainable effect-size bar requires knowing the quantity's scale in
the cohort, which was not known when v1.37 was registered. That is an argument
for a pilot before setting absolute thresholds, not an argument for setting
them afterwards.
