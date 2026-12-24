"""Compound heterozygosity: whether a diploid retains a wild-type copy.

Two heterozygous mutations in one gene are not one fact, they are two very
different facts, and which one holds depends on phase:

- **cis** — both mutations on the same haplotype. The other haplotype is
  intact, so the gene still has one wild-type copy. The mutations are
  buffered.
- **trans** — one mutation on each haplotype. **No haplotype is wild-type.**
  For a loss-of-function mechanism this is functionally equivalent to being
  homozygous, even though every individual call reads "heterozygous".

Every antifungal resistance tool the author is aware of treats heterozygous
variants independently, so it cannot distinguish these. The distinction only
arises in a diploid, which is why it does not exist for *A. fumigatus* or
*C. auris*, and is a plausible reason nobody built it.

**This module does not phase.** Phasing needs reads or a phasing tool
(WhatsHap, HapCUT2, GATK, or long reads). What it does is use phase when the
VCF carries it, and say plainly when it does not, rather than reporting one
of the two possibilities as though it were known. On a real *C. albicans* VCF
produced by `bcftools call` every genotype was unphased, so the honest answer
there is "unresolved, and here is what each case would mean".

A warning about ``bcftools csq``: its ``-p a`` mode builds haplotypes
"regardless of phase", so on unphased input its compound consequences rest on
an arbitrary assignment. :func:`analyse` flags that rather than trusting it.
"""

from __future__ import annotations

import re
from collections import defaultdict
from collections.abc import Callable
from dataclasses import dataclass, field
from enum import Enum
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from mycoamr.variants.vcf import Variant

from mycoamr.model import Zygosity

_SEP = re.compile(r"([/|])")


class Phase(str, Enum):
    """Relationship between two heterozygous variants in the same gene."""

    #: Both mutations on the same haplotype; one wild-type copy remains.
    CIS = "cis"
    #: One mutation on each haplotype; no wild-type copy remains.
    TRANS = "trans"
    #: The variants are heterozygous but phase is not in the data.
    UNRESOLVED = "unresolved"
    #: Variants are phased, but into different phase sets, so not comparable.
    DIFFERENT_PHASE_SETS = "different_phase_sets"

    @property
    def wild_type_copy_remains(self) -> bool | None:
        """Whether an intact copy of the gene remains.

        ``None`` where the data cannot say — which is not the same as "yes",
        and is the distinction this module exists to preserve.
        """
        if self is Phase.CIS:
            return True
        if self is Phase.TRANS:
            return False
        return None

    @property
    def meaning(self) -> str:
        return {
            Phase.CIS: (
                "both mutations lie on the same haplotype, so the other "
                "haplotype is intact and one wild-type copy of the gene "
                "remains"
            ),
            Phase.TRANS: (
                "one mutation lies on each haplotype, so no wild-type copy "
                "of the gene remains. For a loss-of-function mechanism this "
                "is functionally equivalent to a homozygous genotype, even "
                "though every individual call reads heterozygous"
            ),
            Phase.UNRESOLVED: (
                "phase is not in the data, so it cannot be said whether a "
                "wild-type copy remains. In cis one intact copy remains; in "
                "trans none does. Read-backed or long-read phasing would "
                "settle it"
            ),
            Phase.DIFFERENT_PHASE_SETS: (
                "the variants are phased but into different phase sets, so "
                "their haplotypes cannot be compared with each other"
            ),
        }[self]


def is_phased(genotype: str | None) -> bool:
    """Whether a ``GT`` uses ``|`` rather than ``/``."""
    if not genotype:
        return False
    return "|" in genotype


def alt_haplotypes(genotype: str | None) -> frozenset[int] | None:
    """Which haplotype indices carry a non-reference allele.

    ``0|1`` gives ``{1}`` (second haplotype), ``1|0`` gives ``{0}``. Returns
    ``None`` for an unphased or uninformative genotype, so callers cannot
    accidentally treat an unphased call as phased.

    >>> sorted(alt_haplotypes("0|1"))
    [1]
    >>> sorted(alt_haplotypes("1|0"))
    [0]
    >>> alt_haplotypes("0/1") is None
    True
    """
    if not is_phased(genotype):
        return None
    alleles = re.split(r"[/|]", genotype or "")
    if any(a == "." for a in alleles) or len(alleles) < 2:
        return None
    return frozenset(i for i, a in enumerate(alleles) if a not in ("0", "."))


def phase_of(
    gt_a: str | None,
    gt_b: str | None,
    ps_a: str | None = None,
    ps_b: str | None = None,
) -> Phase:
    """Classify two heterozygous genotypes as cis, trans, or unresolved."""
    hap_a = alt_haplotypes(gt_a)
    hap_b = alt_haplotypes(gt_b)
    if hap_a is None or hap_b is None:
        return Phase.UNRESOLVED
    if ps_a is not None and ps_b is not None and ps_a != ps_b:
        return Phase.DIFFERENT_PHASE_SETS
    return Phase.CIS if hap_a == hap_b else Phase.TRANS


@dataclass(frozen=True)
class CompoundHet:
    """Two or more heterozygous coding variants in one gene."""

    gene: str
    variants: tuple[Variant, ...] = ()
    phase: Phase = Phase.UNRESOLVED
    #: True when the consequence annotator assumed a phase it did not have.
    annotator_assumed_phase: bool = False

    @property
    def n_variants(self) -> int:
        return len(self.variants)

    @property
    def wild_type_copy_remains(self) -> bool | None:
        return self.phase.wild_type_copy_remains

    @property
    def functionally_homozygous(self) -> bool:
        """No wild-type copy, despite every call reading heterozygous.

        The reason this module exists.
        """
        return self.phase is Phase.TRANS

    def explain(self) -> str:
        subs = ", ".join(
            str(c.substitution)
            for v in self.variants
            for c in v.consequences
            if c.substitution is not None and c.gene
        )
        out = [
            (
                f"{self.gene}: {self.n_variants} heterozygous coding "
                f"variants ({subs}) — {self.phase.value}"
            ),
            f"  {self.phase.meaning}",
        ]
        if self.annotator_assumed_phase:
            out.append(
                "  note: the consequence annotator reported a compound "
                "effect, but the genotypes are unphased, so that effect "
                "rests on an assumed haplotype assignment"
            )
        return "\n".join(out)


@dataclass
class PhaseReport:
    """What compound heterozygosity analysis found."""

    genes_examined: int = 0
    compound_genes: list[CompoundHet] = field(default_factory=list)
    phased_input: bool = False

    @property
    def trans(self) -> list[CompoundHet]:
        return [c for c in self.compound_genes if c.phase is Phase.TRANS]

    @property
    def cis(self) -> list[CompoundHet]:
        return [c for c in self.compound_genes if c.phase is Phase.CIS]

    @property
    def unresolved(self) -> list[CompoundHet]:
        return [
            c for c in self.compound_genes if c.phase is Phase.UNRESOLVED
        ]

    @property
    def summary(self) -> str:
        if not self.compound_genes:
            return "no gene carried more than one heterozygous coding variant"
        parts = [f"{len(self.compound_genes)} gene(s) with compound heterozygosity"]
        if self.trans:
            parts.append(
                f"{len(self.trans)} in trans (no wild-type copy remains)"
            )
        if self.cis:
            parts.append(f"{len(self.cis)} in cis (one wild-type copy remains)")
        if self.unresolved:
            # Do not assert the whole input is unphased: a partially phased
            # VCF leaves some genes unresolved and others settled, and
            # saying otherwise would be false.
            why = (
                "no phase in the input"
                if not self.phased_input
                else "phase not resolved for every pair in the gene"
            )
            parts.append(
                f"{len(self.unresolved)} unresolved ({why}), so whether a "
                f"wild-type copy remains is unknown"
            )
        return "; ".join(parts)


def analyse(
    variants: list[Variant],
    genes_of_interest: set[str] | None = None,
    resolve_gene: Callable[[str], str] | None = None,
) -> PhaseReport:
    """Group heterozygous coding variants by gene and classify their phase.

    Args:
        variants: :class:`mycoamr.variants.vcf.Variant` objects.
        genes_of_interest: restrict to these canonical gene names.
        resolve_gene: optional ``(raw_name) -> canonical_name`` callable, so
            the same gene under two names is not split into two groups.

    Returns:
        A :class:`PhaseReport`.
    """
    by_gene: dict[str, list[Variant]] = defaultdict(list)
    for variant in variants:
        if variant.zygosity is not Zygosity.HETEROZYGOUS:
            continue
        seen: set[str] = set()
        for cons in variant.consequences:
            if cons.substitution is None or not cons.gene:
                continue
            name = resolve_gene(cons.gene) if resolve_gene else cons.gene
            if genes_of_interest is not None and name not in genes_of_interest:
                continue
            if name in seen:
                continue
            seen.add(name)
            by_gene[name].append(variant)

    report = PhaseReport(genes_examined=len(by_gene))
    report.phased_input = any(is_phased(v.genotype) for v in variants)

    for gene, group in sorted(by_gene.items()):
        if len(group) < 2:
            continue
        # Classify pairwise and take the strongest statement. One pair in
        # trans is enough to remove the last wild-type copy.
        phases = {
            phase_of(a.genotype, b.genotype)
            for i, a in enumerate(group)
            for b in group[i + 1 :]
        }
        if Phase.TRANS in phases:
            phase = Phase.TRANS
        elif phases == {Phase.CIS}:
            phase = Phase.CIS
        elif Phase.UNRESOLVED in phases:
            phase = Phase.UNRESOLVED
        else:
            phase = Phase.DIFFERENT_PHASE_SETS
        assumed = phase is Phase.UNRESOLVED and any(
            c.impact == "COMPOUND"
            for v in group
            for c in v.consequences
        )
        report.compound_genes.append(
            CompoundHet(
                gene=gene,
                variants=tuple(group),
                phase=phase,
                annotator_assumed_phase=assumed,
            )
        )
    return report
