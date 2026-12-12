"""Show what read-backed phasing resolved, gene by gene.

    python phase_recovery.py ORIGINAL.vcf[.gz] PHASED.vcf [SPECIES]

`examples/readbacked_phase.py` measures phase from reads and writes a phased
VCF. This scores that rewrite: it runs the library's compound-heterozygosity
analysis on both files and prints how each gene's verdict changed, plus how
many genotypes were actually phased.

The denominator matters. A gene is only called cis when every pair of its
heterozygous variants is phased cis, so a gene with one pair beyond the
fragment reach stays unresolved even if every other pair resolved. That
conservatism is deliberate; the table shows why a resolved fraction is a
lower bound, not a failure.
"""

from __future__ import annotations

import sys
from functools import partial

from mycoamr.model import Zygosity
from mycoamr.panels import canonical_gene, get_panel
from mycoamr.variants import read_vcf
from mycoamr.zygosity import analyse
from mycoamr.zygosity.phase import PhaseReport, is_phased

STATES = ("cis", "trans", "unresolved", "different_phase_sets")


def counts(report: PhaseReport) -> dict[str, int]:
    out = dict.fromkeys(STATES, 0)
    for compound in report.compound_genes:
        out[compound.phase.value] += 1
    return out


def phased_genotypes(before, after) -> int:
    """Variants that were heterozygous and unphased, then became phased."""
    phased_before = {
        (v.chrom, v.pos, v.alt)
        for v in before
        if v.zygosity is Zygosity.HETEROZYGOUS and is_phased(v.genotype)
    }
    return sum(
        1
        for v in after
        if v.zygosity is Zygosity.HETEROZYGOUS
        and is_phased(v.genotype)
        and (v.chrom, v.pos, v.alt) not in phased_before
    )


def main() -> int:
    if len(sys.argv) < 3:
        print(__doc__, file=sys.stderr)
        return 2
    original_path, phased_path = sys.argv[1], sys.argv[2]
    species = sys.argv[3] if len(sys.argv) > 3 else "Candida albicans"

    panel = get_panel(species)
    if panel is None:
        print(f"no curated panel for {species!r}", file=sys.stderr)
        return 2
    genes = {gene.name for gene in panel.genes}
    resolver = partial(canonical_gene, species=species)
    before_variants, _ = read_vcf(original_path)
    after_variants, _ = read_vcf(phased_path)
    before = analyse(before_variants, genes, resolver)
    after = analyse(after_variants, genes, resolver)
    after_by_gene = {c.gene: c.phase.value for c in after.compound_genes}

    print(f"{'gene':8} {'before':12} {'after':12} {'variants':>8}")
    print("-" * 44)
    for compound in before.compound_genes:
        resolved = after_by_gene.get(compound.gene, compound.phase.value)
        print(
            f"{compound.gene:8} {compound.phase.value:12} {resolved:12} "
            f"{compound.n_variants:>8}"
        )

    n_before, n_after = counts(before), counts(after)
    print("-" * 44)

    def line(label: str, tally: dict[str, int]) -> str:
        parts = ", ".join(f"{tally[state]} {state}" for state in STATES if tally[state])
        return f"{label}: {sum(tally.values())} compound gene(s) — {parts or 'none'}"

    print(line("before", n_before))
    print(line("after", n_after))
    print(f"genotypes phased: {phased_genotypes(before_variants, after_variants)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
