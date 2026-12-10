"""Compare two isolates from one patient: a progenitor and a resistant descendant.

    python compare_isolate_pair.py EARLY.vcf LATE.vcf [EARLY_LABEL] [LATE_LABEL]

Why a pair and not one isolate. LOH, heterozygosity and compound
heterozygosity all vary between strains for reasons that have nothing to do
with drug exposure. A tract seen in both isolates of a clonal series is
shared background; one seen only in the later, resistant isolate was acquired
alongside resistance. Without the progenitor, the two cannot be told apart.

The worked example in notes/source-findings.md section 13 uses Ford et al.
2015 (eLife, doi:10.7554/eLife.00662) patient 9:

    SRR1542425  isolate 1002  fluconazole MIC   0.125 ug/mL  (progenitor)
    SRR1544621  isolate 3795  fluconazole MIC 128     ug/mL  (resistant)

That paper reports, for this patient, LOH on the right arm of chromosome 3 --
a region containing CDR1, CDR2 and MRR1 -- together with a homozygous
mutation in MRR1. It reports chr5L LOH (ERG11, TAC1) for other patients but
not this one, so ERG11 and TAC1 act as a negative control.

Both VCFs should be built at the same read depth; heterozygous-site density
depends on depth, so otherwise the comparison partly measures sequencing
effort. examples/make_real_vcf.sh takes a read cap for this reason.
"""

import sys

from mycoamr.annotate import Caveat, ResistanceIndex, annotate
from mycoamr.databases import fungamr
from mycoamr.model import Zygosity
from mycoamr.panels import canonical_gene, get_panel
from mycoamr.variants import read_vcf
from mycoamr.zygosity import LOHMap, merge_adjacent
from mycoamr.zygosity import analyse as phase_analyse
from mycoamr.zygosity import scan as loh_scan

SPECIES = "Candida albicans"

#: Reference coordinates in GCF_000182965.3, which place the genes
#: independently of the paper's chromosome-arm language.
LOCI = {
    "MRR1": ("NC_032091.1", 1_329_263),
    "CDR1": ("NC_032091.1", 1_146_045),
    "CDR2": ("NC_032091.1", 1_047_887),
    "ERG11": ("NC_032093.1", 148_115),
    "TAC1": ("NC_032093.1", 416_400),
}
CONTIG_LEN = {"NC_032091.1": 1_799_298, "NC_032093.1": 1_190_845}


def analyse_one(path, index, panel):
    variants, rr = read_vcf(path)
    loh = loh_scan(
        variants, SPECIES,
        contig_lengths=rr.contig_lengths or None,
        ploidy=panel.ploidy,
    )
    lm = LOHMap.from_report(loh)
    calls, ar = annotate(variants, index, loh=lm)
    ph = phase_analyse(
        variants,
        {g.name for g in panel.genes},
        lambda n: canonical_gene(n, SPECIES),
    )
    return variants, loh, lm, calls, ar, ph


def main():
    if len(sys.argv) < 3:
        print(__doc__, file=sys.stderr)
        raise SystemExit(2)
    early_path, late_path = sys.argv[1], sys.argv[2]
    early_label = sys.argv[3] if len(sys.argv) > 3 else "early"
    late_label = sys.argv[4] if len(sys.argv) > 4 else "late"

    records, _ = fungamr.load()
    index = ResistanceIndex(records, SPECIES)
    panel = get_panel(SPECIES)

    res = {
        early_label: analyse_one(early_path, index, panel),
        late_label: analyse_one(late_path, index, panel),
    }
    labels = [early_label, late_label]

    print("=" * 78)
    print("PAIRED ISOLATE COMPARISON")
    print("=" * 78)
    print(f"\n{'':26}{labels[0]:>25}{labels[1]:>25}")
    print("-" * 78)

    def row(name, fn):
        vals = [fn(*res[k]) for k in labels]
        print(f"  {name:24}{vals[0]:>25}{vals[1]:>25}")

    row("variants", lambda v, loh, lm, cl, ar, ph: f"{len(v):,}")
    row("heterozygous", lambda v, loh, lm, cl, ar, ph: f"{sum(1 for x in v if x.zygosity is Zygosity.HETEROZYGOUS):,}")
    row("homozygous alt", lambda v, loh, lm, cl, ar, ph: f"{sum(1 for x in v if x.zygosity is Zygosity.HOMOZYGOUS_ALT):,}")
    row("median het / 10 kb", lambda v, loh, lm, cl, ar, ph: f"{loh.genome_median_het:.0f}" if loh.usable else "n/a")
    row("LOH tracts", lambda v, loh, lm, cl, ar, ph: f"{len(merge_adjacent(loh.candidates, loh.window_size))}" if loh.usable else "n/a")
    row("LOH bp", lambda v, loh, lm, cl, ar, ph: f"{sum(e-s for _, s, e in merge_adjacent(loh.candidates, loh.window_size)):,}" if loh.usable else "n/a")
    row("coverage-uncertain", lambda v, loh, lm, cl, ar, ph: f"{loh.uncertain_candidates}" if loh.usable else "n/a")
    row("resistance matches", lambda v, loh, lm, cl, ar, ph: f"{sum(1 for x in cl if x.call.matched)}")
    row("homozygous by LOH", lambda v, loh, lm, cl, ar, ph: f"{ar.homozygous_by_loh}")
    row("compound-het genes", lambda v, loh, lm, cl, ar, ph: f"{len(ph.compound_genes)}")

    print("\n" + "=" * 78)
    print("IS EACH LOCUS INSIDE AN LOH TRACT?")
    print("=" * 78)
    print(f"  {'gene':7}{'contig':14}{'position':>11}  "
          f"{labels[0]:>14}{labels[1]:>14}   acquired?")
    for gene, (contig, pos) in LOCI.items():
        arm = "R" if pos >= CONTIG_LEN[contig] / 2 else "L"
        states = []
        for k in labels:
            _, loh, lm, _, _, _ = res[k]
            states.append(lm.contains(contig, pos) if loh.usable else None)
        verdict = (
            "ACQUIRED" if states == [False, True]
            else "shared background" if states == [True, True]
            else "lost" if states == [True, False]
            else "absent in both"
        )
        print(f"  {gene:7}{contig:14}{pos:>11}  "
              f"{states[0]!s:>14}{states[1]!s:>14}   {verdict}"
              f"   (arm {arm})")

    print("\n" + "=" * 78)
    print("CALLS GAINED IN THE LATER ISOLATE")
    print("=" * 78)
    def keyset(calls):
        return {
            ((c.canonical_gene or c.call.gene), str(c.call.mutation)): c
            for c in calls
        }
    early_calls = keyset(res[labels[0]][3])
    late_calls = keyset(res[labels[1]][3])
    gained = sorted(set(late_calls) - set(early_calls))
    if not gained:
        print("  none")
    for key in gained:
        c = late_calls[key]
        af = f"AF={c.call.allele_fraction:.2f}" if c.call.allele_fraction is not None else "AF=?"
        tag = "MATCH" if c.call.matched else "NOVEL"
        print(f"  [{tag}] {key[0]:8} {key[1]:10} {c.call.zygosity.value:8} {af}"
              f"{'  IN-LOH' if c.call.in_known_loh_region else ''}")
        for cv in sorted(c.caveats, key=lambda x: x.value):
            if cv in (Caveat.HOMOZYGOUS_BY_LOH, Caveat.NO_WILD_TYPE_COPY):
                print(f"          ! {cv.value}")
    print("=" * 78)


if __name__ == "__main__":
    main()
