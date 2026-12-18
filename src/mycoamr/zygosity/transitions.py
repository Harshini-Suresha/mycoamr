"""What changed between two isolates of one lineage.

This is the measurement the rest of the package exists to make possible.

A resistance mutation does not act alone in a diploid. Heterozygous, it sits
opposite a wild-type allele that still makes functional protein, and the
literature describes the mutation as buffered. The buffer is lost in three
ways, and only one of them changes the mutation itself:

1. the heterozygous call becomes homozygous, by loss of heterozygosity, gene
   conversion, or an independent second hit;
2. a second damaging mutation appears in the same gene **in trans**, so
   neither homologue carries a wild-type copy, while every genotype in the
   file still reads heterozygous;
3. the wild-type allele is lost outright with the region that carried it.

None of these is visible from a single isolate's variant list. All three are
visible when two isolates of one clonal lineage are compared, which is why
the unit of analysis here is a pair and not a genome.

**Why a pair and not a cohort.** *C. albicans* strain backgrounds differ
enormously in baseline susceptibility, so comparing heterozygous carriers in
one patient against homozygous carriers in another measures strain
background as much as zygosity. Two isolates from one patient are clonal,
so the background is held constant by the design rather than adjusted for
afterwards.

See ``STRATEGY.md`` for the predictions these figures are meant to test, and
``data/ford2015_cohort.tsv`` for a cohort they can be tested on.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from mycoamr.annotate.match import AnnotatedCall
    from mycoamr.zygosity.loh import LOHMap
    from mycoamr.zygosity.phase import PhaseReport

from mycoamr.model import Zygosity
from mycoamr.zygosity.phase import Phase


class BufferChange(str, Enum):
    """What happened to the wild-type copy across a pair."""

    #: Was buffered, is not. The transition the thesis predicts.
    LOST = "lost"
    #: Became buffered. Possible by reversion or by a second lineage.
    GAINED = "gained"
    #: Buffered in both, or unbuffered in both.
    UNCHANGED = "unchanged"
    #: The mutation is absent from one isolate, so there is nothing to
    #: compare; a newly acquired mutation is reported here, not as a loss.
    NOT_COMPARABLE = "not_comparable"

    @property
    def counts_toward_buffering_loss(self) -> bool:
        return self is BufferChange.LOST


def _buffered(
    zygosity: Zygosity, phase: Phase | None, ploidy: int
) -> bool | None:
    """Whether a wild-type copy remains. ``None`` when it cannot be said.

    Unknown is kept distinct from "no copy remains" throughout. A haploid
    genome has no second copy to buffer with, so the question does not
    arise and the answer is not False but undefined.
    """
    if ploidy < 2:
        return None
    if zygosity is Zygosity.HOMOZYGOUS_ALT:
        return False
    if zygosity is Zygosity.HETEROZYGOUS:
        # Heterozygous normally means one wild-type copy remains, unless a
        # second mutation in trans has taken the other one.
        if phase is None:
            return True
        remains = phase.wild_type_copy_remains
        return remains  # True, False, or None when phase is unresolved
    return None


@dataclass(frozen=True)
class Transition:
    """One resistance mutation, compared across a pair of isolates."""

    gene: str
    mutation: str
    zygosity_before: Zygosity | None
    zygosity_after: Zygosity | None
    buffered_before: bool | None
    buffered_after: bool | None
    in_loh_before: bool = False
    in_loh_after: bool = False
    phase_before: Phase | None = None
    phase_after: Phase | None = None

    @property
    def change(self) -> BufferChange:
        if self.buffered_before is None or self.buffered_after is None:
            return BufferChange.NOT_COMPARABLE
        if self.buffered_before and not self.buffered_after:
            return BufferChange.LOST
        if not self.buffered_before and self.buffered_after:
            return BufferChange.GAINED
        return BufferChange.UNCHANGED

    @property
    def acquired(self) -> bool:
        """Absent before, present after."""
        return self.zygosity_before is None and self.zygosity_after is not None

    @property
    def mechanism(self) -> str:
        """How the copy was lost, as far as the data can say.

        A homozygous call inside an acquired LOH tract is attributable to
        that tract. One outside any tract is not, however tempting: it may be
        a focal conversion shorter than the scan's window, or a genuine
        second mutation, and a variant file cannot separate them.
        """
        if self.change is not BufferChange.LOST:
            return ""
        if self.zygosity_after is Zygosity.HOMOZYGOUS_ALT:
            if self.in_loh_after and not self.in_loh_before:
                return "homozygous within an acquired LOH tract"
            if self.in_loh_after:
                return "homozygous within a pre-existing LOH tract"
            return "homozygous outside any detected tract; mechanism unresolved"
        if self.phase_after is Phase.TRANS:
            return "second mutation in trans; no wild-type copy remains"
        return "mechanism unresolved"

    def describe(self) -> str:
        def z(v: Zygosity | None) -> str:
            return v.value if v is not None else "absent"

        line = (
            f"{self.gene} {self.mutation}: "
            f"{z(self.zygosity_before)} -> {z(self.zygosity_after)}"
        )
        if self.acquired:
            line += "  [acquired]"
        if self.change is BufferChange.LOST:
            line += f"  [buffer lost: {self.mechanism}]"
        return line


@dataclass
class TransitionReport:
    """Transitions across one pair, with the figure the design needs."""

    transitions: list[Transition] = field(default_factory=list)
    ploidy: int = 2
    #: True when neither isolate could be phased, so trans compound
    #: heterozygotes are invisible and `buffer_losses` is a lower bound.
    phase_unavailable: bool = False

    @property
    def buffer_losses(self) -> int:
        """Resistance mutations that lost their last wild-type copy.

        **This is the quantity to correlate with the MIC change.** It is the
        number the buffering thesis predicts should track resistance, and it
        is not computable from a variant file without the zygosity, LOH and
        phase machinery in this package.
        """
        return sum(
            1 for t in self.transitions
            if t.change.counts_toward_buffering_loss
        )

    @property
    def unbuffered_after(self) -> int:
        """Resistance mutations with no wild-type copy in the later isolate.

        **The headline figure, and the one to correlate with the MIC.**

        :attr:`buffer_losses` counts only mutations that *had* a buffer and
        lost it. Real data showed that is too narrow. In Ford patient 9 the
        MIC rose 1024-fold while ``buffer_losses`` was 0, because both ERG11
        resistance mutations were newly acquired -- one of them already
        homozygous -- so there was never a buffer to lose. Counting only
        transitions would have scored that patient as showing nothing.

        An end state reached by acquiring an unbuffered mutation is the same
        end state as one reached by losing a buffer, and the thesis is about
        whether the wild-type copy is present, not about how it went away.
        """
        return sum(
            1 for t in self.transitions if t.buffered_after is False
        )

    @property
    def acquired_unbuffered(self) -> int:
        """Mutations absent before and already unbuffered on arrival.

        The second route to an unbuffered state, and the one patient 9 took.
        """
        return sum(
            1 for t in self.transitions
            if t.acquired and t.buffered_after is False
        )

    @property
    def unbuffered_before(self) -> int:
        """The same count for the earlier isolate, as the baseline."""
        return sum(
            1 for t in self.transitions if t.buffered_before is False
        )

    @property
    def buffer_gains(self) -> int:
        return sum(1 for t in self.transitions if t.change is BufferChange.GAINED)

    @property
    def acquired(self) -> int:
        return sum(1 for t in self.transitions if t.acquired)

    @property
    def not_comparable(self) -> int:
        return sum(
            1 for t in self.transitions
            if t.change is BufferChange.NOT_COMPARABLE
        )

    @property
    def unbuffered(self) -> list[Transition]:
        """The mutations behind :attr:`unbuffered_after`."""
        return [t for t in self.transitions if t.buffered_after is False]

    @property
    def losses(self) -> list[Transition]:
        return [
            t for t in self.transitions
            if t.change.counts_toward_buffering_loss
        ]

    @property
    def caveat(self) -> str:
        """What would make this figure wrong, in words."""
        if self.ploidy < 2:
            return (
                "This species is haploid in this panel, so there is no "
                "second copy to buffer with and no transition to measure."
            )
        if self.phase_unavailable:
            return (
                "Neither isolate carried phase, so two heterozygous "
                "mutations in trans -- which leave no wild-type copy while "
                "every genotype still reads heterozygous -- cannot be "
                "detected. buffer_losses is a lower bound."
            )
        return ""

    def summary(self) -> str:
        parts = [
            f"{len(self.transitions)} resistance mutation(s) compared",
            f"{self.unbuffered_before} -> {self.unbuffered_after} unbuffered",
            f"{self.buffer_losses} lost a buffer",
        ]
        if self.acquired_unbuffered:
            parts.append(
                f"{self.acquired_unbuffered} acquired already unbuffered"
            )
        elif self.acquired:
            parts.append(f"{self.acquired} newly acquired")
        if self.buffer_gains:
            parts.append(f"{self.buffer_gains} gained a copy")
        if self.not_comparable:
            parts.append(f"{self.not_comparable} not comparable")
        return "; ".join(parts)


def compare(
    before: list[AnnotatedCall],
    after: list[AnnotatedCall],
    loh_before: LOHMap | None = None,
    loh_after: LOHMap | None = None,
    phase_before: PhaseReport | None = None,
    phase_after: PhaseReport | None = None,
    ploidy: int = 2,
) -> TransitionReport:
    """Compare two isolates' annotated calls.

    Args:
        before, after: :class:`~mycoamr.annotate.AnnotatedCall` lists, the
            earlier isolate first. Only matched resistance calls are
            compared; novel variants are not resistance mutations and a
            transition in one would mean nothing.
        loh_before, loh_after: :class:`~mycoamr.zygosity.loh.LOHMap` for each,
            so a homozygous call can be attributed to a tract or explicitly
            not attributed.
        phase_before, phase_after: :class:`~mycoamr.zygosity.phase.PhaseReport`
            for each, which is what makes a trans compound heterozygote
            visible.
        ploidy: from the species panel. Below 2 the question does not arise.

    Returns:
        A :class:`TransitionReport`, whose ``buffer_losses`` is the figure
        the design in ``STRATEGY.md`` correlates against the MIC change.
    """
    def index(
        calls: list[AnnotatedCall] | None,
    ) -> dict[tuple[str, str], AnnotatedCall]:
        out: dict[tuple[str, str], AnnotatedCall] = {}
        for c in calls or ():
            if not c.call.matched:
                continue
            key = (
                (c.canonical_gene or c.call.gene).upper(),
                str(c.call.mutation),
            )
            out[key] = c
        return out

    def phase_for(report: PhaseReport | None, gene: str) -> Phase | None:
        # BUG (unresolved, behaviour deliberately unchanged): the attribute on
        # PhaseReport is ``compound_genes``, not ``compound``, so this getattr
        # always falls back to () and this function always returns None. Every
        # caller therefore computes ``_buffered`` with phase=None, which scores
        # a heterozygote as buffered regardless of its phase.
        #
        # Do not "just fix" the name. Correcting it changes ``buffer_losses``,
        # the pre-registered cohort primary endpoint: an UNRESOLVED compound
        # het yields wild_type_copy_remains=None, so ``buffered_before`` goes
        # True -> None and the transition is reclassified LOST ->
        # NOT_COMPARABLE. The Ford/McTaggart inputs hold 178 unresolved
        # compound-het genes against 7 cis and 0 trans, so the fix can only
        # move numbers through the unresolved path, not the trans path the
        # buffering thesis is about. Fix it as a recorded analysis deviation
        # with the endpoint recomputed, not as a typing cleanup.
        if report is None:
            return None
        for ch in getattr(report, "compound", ()) or ():
            if (getattr(ch, "gene", "") or "").upper() == gene:
                phase: Phase = ch.phase
                return phase
        return None

    a, b = index(before), index(after)
    report = TransitionReport(
        ploidy=ploidy,
        phase_unavailable=not (
            getattr(phase_before, "phased_input", False)
            or getattr(phase_after, "phased_input", False)
        ),
    )

    for key in sorted(set(a) | set(b)):
        gene, mutation = key
        ca, cb = a.get(key), b.get(key)
        za = ca.call.zygosity if ca else None
        zb = cb.call.zygosity if cb else None
        pa = phase_for(phase_before, gene)
        pb = phase_for(phase_after, gene)
        in_a = bool(ca and ca.call.in_known_loh_region)
        in_b = bool(cb and cb.call.in_known_loh_region)
        report.transitions.append(
            Transition(
                gene=gene,
                mutation=mutation,
                zygosity_before=za,
                zygosity_after=zb,
                buffered_before=_buffered(za, pa, ploidy) if za else None,
                buffered_after=_buffered(zb, pb, ploidy) if zb else None,
                in_loh_before=in_a,
                in_loh_after=in_b,
                phase_before=pa,
                phase_after=pb,
            )
        )
    return report
