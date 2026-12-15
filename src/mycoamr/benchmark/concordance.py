"""Compare two callers at the same sites.

Orthogonal validation is not "did FreeBayes produce a VCF". It is: at the
sites both callers saw, do they agree on the genotype, and what did each see
that the other missed? These functions compare extracted call tables, so the
toolchain (bcftools query) and the statistics stay separate and testable.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from mycoamr.cohort.stats import spearman

#: Query format the script asks bcftools for. AF is optional.
QUERY = "%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t[%AD]\n"


@dataclass(frozen=True)
class Site:
    chrom: str
    pos: int
    ref: str
    alt: str

    def __str__(self) -> str:
        return f"{self.chrom}:{self.pos}:{self.ref}>{self.alt}"


@dataclass(frozen=True)
class Call:
    genotype: str
    allele_fraction: float | None = None


def normalise_gt(raw: str) -> str:
    """Sort alleles and standardise the separator, keeping missingness.

    FreeBayes and GATK both emit phased-looking genotypes even when the data
    is unphased. Treating ``0|1`` and ``0/1`` as different would report a
    phasing disagreement that neither caller claimed, so the separator is
    reduced to ``/`` and alleles are sorted.
    """
    text = raw.strip()
    if not text or text == ".":
        return "./."
    alleles = text.replace("|", "/").split("/")
    alleles = ["." if a == "." else a for a in alleles]
    if any(a == "." for a in alleles):
        return "./."
    return "/".join(sorted(alleles))


def _af_from_ad(raw: str | None) -> float | None:
    if not raw:
        return None
    parts = raw.split(",")
    try:
        depths = [int(p) for p in parts]
    except ValueError:
        return None
    total = sum(depths)
    if not total or len(depths) < 2:
        return None
    return depths[1] / total


def parse_query(lines: list[str]) -> dict[Site, Call]:
    """Parse ``bcftools query`` output with CHROM, POS, REF, ALT, GT, AD."""
    out: dict[Site, Call] = {}
    for line in lines:
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 5 or line.startswith("#"):
            continue
        chrom, pos, ref, alt = fields[:4]
        try:
            site = Site(chrom, int(pos), ref, alt)
        except ValueError:
            continue
        genotype = normalise_gt(fields[4])
        af = _af_from_ad(fields[5]) if len(fields) > 5 else None
        out[site] = Call(genotype=genotype, allele_fraction=af)
    return out


def _alleles(gt: str) -> tuple[str, ...]:
    if gt == "./.":
        return ()
    return tuple(sorted(gt.replace("|", "/").split("/")))


def concordance(
    first: dict[Site, Call], second: dict[Site, Call]
) -> dict[str, object]:
    """Site and genotype agreement between two call sets.

    Agreement is computed on shared sites only; sites seen by one
    caller alone are reported (``only_first`` / ``only_second``),
    never scored as agreement or as errors. This is caller
    concordance, not accuracy against ground truth: neither caller
    is the truth, so no precision/recall is defined here.
    """
    shared = sorted(set(first) & set(second), key=lambda s: (s.chrom, s.pos))
    exact = 0
    alleles_match = 0
    af_pairs: list[tuple[float, float]] = []
    for site in shared:
        a, b = first[site], second[site]
        if a.genotype == b.genotype:
            exact += 1
        if _alleles(a.genotype) == _alleles(b.genotype):
            alleles_match += 1
        if a.allele_fraction is not None and b.allele_fraction is not None:
            af_pairs.append((a.allele_fraction, b.allele_fraction))

    def rate(numerator: int, denominator: int) -> float | None:
        return numerator / denominator if denominator else None

    het_a = sum(1 for c in first.values() if len(set(_alleles(c.genotype))) > 1)
    het_b = sum(1 for c in second.values() if len(set(_alleles(c.genotype))) > 1)
    af_rho = (
        spearman([p[0] for p in af_pairs], [p[1] for p in af_pairs])
        if len(af_pairs) >= 3
        else math.nan
    )
    return {
        "sites_first": len(first),
        "sites_second": len(second),
        "shared": len(shared),
        "only_first": len(set(first) - set(second)),
        "only_second": len(set(second) - set(first)),
        "exact_genotype_shared": exact,
        "exact_genotype_rate": rate(exact, len(shared)),
        "allele_level_shared": alleles_match,
        "allele_level_rate": rate(alleles_match, len(shared)),
        "heterozygous_first": het_a,
        "heterozygous_second": het_b,
        "af_pairs": len(af_pairs),
        "af_spearman": None if math.isnan(af_rho) else af_rho,
    }


__all__ = [
    "QUERY",
    "Call",
    "Site",
    "concordance",
    "normalise_gt",
    "parse_query",
]
