"""Core data model.

The types here encode decisions taken from reading the primary sources; see
``notes/source-findings.md``. Three are load-bearing:

1. Zygosity is explicit and never silently collapsed to a haploid call.
2. Phenotype distinguishes resistance from tolerance. Scott et al. (2025)
   found a heterozygous ERG251 nonsense variant driving azole *tolerance* in
   isolates that were *sensitive* by EUCAST MIC. A boolean resistant flag
   cannot express that.
3. Evidence carries FungAMR's signed confidence score, because most of that
   database is negative evidence and a call that hides the sign misleads.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import ClassVar, Literal


class Zygosity(str, Enum):
    """Zygosity of a called variant.

    ``UNKNOWN`` is a real and common state, not a failure: it is what a
    haploid-called VCF from a diploid organism gives you. Representing it
    honestly is the point of this package.
    """

    HOMOZYGOUS_REF = "hom_ref"
    HETEROZYGOUS = "het"
    HOMOZYGOUS_ALT = "hom_alt"
    UNKNOWN = "unknown"


class Phenotype(str, Enum):
    """Phenotypic consequence, kept distinct.

    RESISTANCE and TOLERANCE are different: an isolate can be sensitive by MIC
    yet grow above it (supra-MIC growth). Collapsing them loses the ERG251
    class of finding entirely.
    """

    RESISTANCE = "resistance"
    TOLERANCE = "tolerance"
    SENSITIVITY = "sensitivity"
    UNKNOWN = "unknown"


class MutationType(str, Enum):
    """FungAMR ``mutation_type`` values, verbatim from the distributed file."""

    SNP = "SNPs"
    CNV = "CNVs"
    TANDEM_REPEAT = "Tandem repeats"
    LOSS_OF_FUNCTION = "Loss of function"
    INDEL = "Indels"
    OTHER = "Others"


@dataclass(frozen=True)
class Confidence:
    """A FungAMR confidence score.

    Signed scale. The sign gives direction, the magnitude gives evidence
    strength where 1 is strongest and 8 weakest. Both matter and neither
    should be dropped: ``-3`` (deep mutational scanning showed *no* resistance)
    accounts for 19,522 of FungAMR's 35,792 rows.
    """

    score: int

    _MEANINGS: ClassVar[dict[int, str]] = {
        1: "engineered in same susceptible background, effect confirmed",
        2: "expressed in another species, possibly non-endogenous expression",
        3: "quantified by bulk competition assay (e.g. DMS)",
        4: "experimental evolution, high frequency across replicates",
        5: "gene deletion causes resistance",
        6: "overexpression or duplication causes resistance",
        7: "GWAS / QTL population association",
        8: "found in a resistant natural isolate, no further validation",
    }

    def __post_init__(self) -> None:
        if self.score == 0 or abs(self.score) > 8:
            raise ValueError(
                f"confidence score must be in -8..-1 or 1..8, got {self.score}"
            )

    @property
    def direction(self) -> Literal["resistance", "sensitivity"]:
        return "resistance" if self.score > 0 else "sensitivity"

    @property
    def strength(self) -> int:
        """1 (strongest) to 8 (weakest)."""
        return abs(self.score)

    @property
    def meaning(self) -> str:
        return self._MEANINGS[self.strength]


@dataclass(frozen=True)
class Substitution:
    """An amino acid substitution.

    FungAMR writes these in a bare one-letter form (``G1262A``, ``E133D``),
    not HGVS. We parse into components and can emit either.
    """

    ref_aa: str
    position: int
    alt_aa: str

    def __str__(self) -> str:
        return f"{self.ref_aa}{self.position}{self.alt_aa}"

    def to_hgvs(self) -> str:
        return f"p.{self.ref_aa}{self.position}{self.alt_aa}"


@dataclass(frozen=True)
class StructuralChange:
    """A non-substitution change.

    FungAMR records these as free text, inconsistently: ``Aneuploidy``,
    ``Chr1 right arm duplication``, ``Chr10x2|Chr4x2``, ``Chr(i(5R))``,
    ``126 aa deletion``. Nothing parses these today. ``raw`` always keeps the
    original string so that an imperfect parse never destroys information.
    """

    kind: str
    raw: str
    chromosome: str | None = None
    copy_number: int | None = None

    def __str__(self) -> str:
        """The original notation.

        Needed, not cosmetic: records are indexed and compared by
        ``str(mutation)``, so without this a structural change would be keyed
        under its dataclass repr and ``TR34`` — the commonest structural token
        in FungAMR — could never be looked up by name.
        """
        return self.raw


@dataclass(frozen=True)
class ResistanceRecord:
    """One row of a resistance database, normalised across sources.

    ``co_mutations`` is load-bearing. Many resistance phenotypes require a
    *combination*, and a record describing one must not lend its evidence to
    any single member. The canonical case is *Aspergillus fumigatus*
    ``Cyp51A``: the literature is explicit that neither the TR34 promoter
    tandem repeat nor the L98H substitution confers resistance alone, and
    FungAMR agrees — ``L98H`` on its own appears 4 times, all at confidence 8,
    its weakest level, while ``L98H,TR34`` appears 226 times with far stronger
    evidence.

    Flattening such a row into independent per-mutation records overstates the
    evidence for each member by orders of magnitude. So each record keeps the
    other mutations its source row required, and matching checks they are
    present.
    """

    species: str
    gene: str
    drug: str
    mutation: Substitution | StructuralChange | str
    mutation_type: MutationType
    confidence: Confidence
    source_db: str
    pubmed_id: str | None = None
    mic: str | None = None
    clinical_outcome: str | None = None
    record_id: str | None = None
    co_mutations: tuple[str, ...] = ()

    @property
    def requires_combination(self) -> bool:
        """True when this record's evidence depends on other mutations."""
        return bool(self.co_mutations)

    def satisfied_by(self, mutations_present: set[str]) -> bool:
        """Whether a sample's mutations in this gene satisfy the record.

        Args:
            mutations_present: string forms of every mutation called in this
                gene for the sample.
        """
        return all(m in mutations_present for m in self.co_mutations)

    def missing_from(self, mutations_present: set[str]) -> tuple[str, ...]:
        """Co-required mutations the sample does not have."""
        return tuple(m for m in self.co_mutations if m not in mutations_present)


@dataclass(frozen=True)
class Call:
    """An annotated variant from a sample, matched against a database.

    ``zygosity`` and ``allele_fraction`` are carried through to the report
    rather than consumed during matching. ``matched`` being empty is a
    meaningful result, not an absence of one: ERG251 — shown in 2025 to drive
    azole tolerance — has no rows in FungAMR at all.
    """

    gene: str
    mutation: Substitution | StructuralChange | str
    zygosity: Zygosity
    allele_fraction: float | None
    matched: tuple[ResistanceRecord, ...] = ()
    in_known_loh_region: bool = False

    @property
    def is_novel(self) -> bool:
        """True when nothing in the database describes this variant."""
        return not self.matched

    @property
    def phenotypes(self) -> set[Phenotype]:
        """Phenotypes implied by matching records.

        Empty for a novel variant. May contain both RESISTANCE and
        SENSITIVITY when sources disagree — that disagreement is reported,
        not resolved.
        """
        out: set[Phenotype] = set()
        for rec in self.matched:
            if rec.confidence.direction == "resistance":
                out.add(Phenotype.RESISTANCE)
            else:
                out.add(Phenotype.SENSITIVITY)
        return out


@dataclass
class Sample:
    """A set of calls from one isolate, with the provenance to reproduce them."""

    isolate_id: str
    species: str
    declared_ploidy: int
    calls: list[Call] = field(default_factory=list)
    reference_genome: str | None = None
    provenance: dict[str, str] = field(default_factory=dict)

    def heterozygous(self) -> list[Call]:
        """The calls other tools collapse, drop, or never see."""
        return [c for c in self.calls if c.zygosity is Zygosity.HETEROZYGOUS]

    def novel(self) -> list[Call]:
        return [c for c in self.calls if c.is_novel]
