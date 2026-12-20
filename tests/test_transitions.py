"""Transitions across a pair of isolates from one lineage.

buffer_losses is the figure the design in STRATEGY.md correlates against
the MIC change, so its edge cases matter more than most.
"""

from dataclasses import dataclass

from mycoamr.model import Zygosity
from mycoamr.zygosity import BufferChange, compare
from mycoamr.zygosity.phase import CompoundHet, Phase, PhaseReport


@dataclass
class FakeCall:
    gene: str
    mutation: str
    zygosity: Zygosity
    matched: tuple = ("record",)
    in_known_loh_region: bool = False


@dataclass
class FakeAnnotated:
    call: FakeCall
    canonical_gene: str = ""


def call(gene, mut, zyg, matched=True, loh=False):
    return FakeAnnotated(
        call=FakeCall(
            gene=gene, mutation=mut, zygosity=zyg,
            matched=("rec",) if matched else (),
            in_known_loh_region=loh,
        ),
        canonical_gene=gene,
    )


class TestTheCoreTransition:
    def test_het_to_hom_is_a_buffer_loss(self):
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HOMOZYGOUS_ALT)],
        )
        assert r.buffer_losses == 1
        assert r.transitions[0].change is BufferChange.LOST

    def test_het_to_het_is_not(self):
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
        )
        assert r.buffer_losses == 0
        assert r.transitions[0].change is BufferChange.UNCHANGED

    def test_hom_to_hom_is_not_a_loss(self):
        """It was already unbuffered; nothing changed."""
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HOMOZYGOUS_ALT)],
            [call("ERG11", "Y132F", Zygosity.HOMOZYGOUS_ALT)],
        )
        assert r.buffer_losses == 0
        assert r.transitions[0].change is BufferChange.UNCHANGED

    def test_hom_to_het_is_a_gain(self):
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HOMOZYGOUS_ALT)],
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
        )
        assert r.buffer_gains == 1
        assert r.buffer_losses == 0


class TestAcquiredMutations:
    def test_a_new_mutation_is_acquired_not_a_loss(self):
        """Absent before means there was no buffer to lose."""
        r = compare([], [call("MRR1", "Q350L", Zygosity.HOMOZYGOUS_ALT)])
        t = r.transitions[0]
        assert t.acquired
        assert t.change is BufferChange.NOT_COMPARABLE
        assert r.buffer_losses == 0
        assert r.acquired == 1

    def test_a_lost_mutation_is_also_not_comparable(self):
        r = compare([call("MRR1", "Q350L", Zygosity.HETEROZYGOUS)], [])
        assert r.transitions[0].change is BufferChange.NOT_COMPARABLE
        assert r.buffer_losses == 0


class TestHaploid:
    def test_haploid_has_no_transition_to_measure(self):
        r = compare(
            [call("Pdr1", "P822L", Zygosity.HOMOZYGOUS_ALT)],
            [call("Pdr1", "P822L", Zygosity.HOMOZYGOUS_ALT)],
            ploidy=1,
        )
        assert r.buffer_losses == 0
        assert "haploid" in r.caveat
        assert r.transitions[0].change is BufferChange.NOT_COMPARABLE


class TestOnlyMatchedCallsCount:
    def test_novel_variants_are_ignored(self):
        """A transition in a variant with no resistance evidence means
        nothing, so it must not inflate the figure."""
        r = compare(
            [call("ERG11", "X1Y", Zygosity.HETEROZYGOUS, matched=False)],
            [call("ERG11", "X1Y", Zygosity.HOMOZYGOUS_ALT, matched=False)],
        )
        assert r.transitions == []
        assert r.buffer_losses == 0


class TestMechanism:
    def test_homozygous_in_an_acquired_tract_is_attributed(self):
        r = compare(
            [call("MRR1", "Q350L", Zygosity.HETEROZYGOUS, loh=False)],
            [call("MRR1", "Q350L", Zygosity.HOMOZYGOUS_ALT, loh=True)],
        )
        assert "acquired LOH tract" in r.transitions[0].mechanism

    def test_homozygous_outside_a_tract_is_not_attributed(self):
        """The ERG11 K143R case: homozygous, but in no detected tract.

        A focal conversion, mitotic recombination below the window size and
        a genuine second mutation all fit, and a variant file cannot
        separate them. Claiming LOH here would be wrong.
        """
        r = compare(
            [call("ERG11", "K143R", Zygosity.HETEROZYGOUS, loh=False)],
            [call("ERG11", "K143R", Zygosity.HOMOZYGOUS_ALT, loh=False)],
        )
        m = r.transitions[0].mechanism
        assert "unresolved" in m
        assert "LOH" not in m

    def test_a_pre_existing_tract_is_distinguished(self):
        r = compare(
            [call("MRR1", "Q350L", Zygosity.HETEROZYGOUS, loh=True)],
            [call("MRR1", "Q350L", Zygosity.HOMOZYGOUS_ALT, loh=True)],
        )
        assert "pre-existing" in r.transitions[0].mechanism


def phase_report(*genes_and_phases, phased=True):
    """A real :class:`PhaseReport`, not a stand-in.

    These tests used to build a fake whose attribute was ``compound``,
    which is the name ``compare`` wrongly read for months. The fake and the
    bug agreed, so four passing tests asserted the opposite of what the
    library did on a real report. Construct the real type here: if the
    attribute is renamed again, these fail instead of silently agreeing.
    """
    return PhaseReport(
        genes_examined=len(genes_and_phases),
        compound_genes=[
            CompoundHet(gene=gene, phase=phase)
            for gene, phase in genes_and_phases
        ],
        phased_input=phased,
    )


class TestPhaseMakesTransVisible:
    def test_trans_in_the_later_isolate_removes_the_buffer(self):
        """Both isolates read heterozygous; only phase shows the loss.

        This is the transition no other fungal AMR tool can see.
        """
        before = phase_report(("ERG11", Phase.CIS))
        after = phase_report(("ERG11", Phase.TRANS))
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            phase_before=before, phase_after=after,
        )
        assert r.buffer_losses == 1
        assert "trans" in r.transitions[0].mechanism

    def test_the_phase_actually_reaches_the_transition(self):
        """The regression test for the ``compound_genes`` lookup.

        ``phase_for`` read a non-existent attribute, so the phase never
        arrived and every heterozygote was scored buffered. Assert the phase
        lands on the transition and that it resolves the buffer to False,
        not merely that a count happens to come out right.
        """
        after = phase_report(("ERG11", Phase.TRANS))
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            phase_before=phase_report(("ERG11", Phase.CIS)),
            phase_after=after,
        )
        t = r.transitions[0]
        assert t.phase_after is Phase.TRANS
        assert t.phase_before is Phase.CIS
        # The point of the library: het + trans means no wild-type copy.
        assert t.buffered_after is False
        assert t.buffered_before is True
        assert r.unbuffered_after == 1

    def test_cis_in_both_is_no_change(self):
        rep = phase_report(("ERG11", Phase.CIS))
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            phase_before=rep, phase_after=rep,
        )
        assert r.buffer_losses == 0
        assert r.transitions[0].phase_after is Phase.CIS
        assert r.transitions[0].buffered_after is True

    def test_a_gene_with_no_compound_het_gets_no_phase(self):
        """Only the gene named in the report is affected."""
        rep = phase_report(("MRR1", Phase.TRANS))
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            phase_before=rep, phase_after=rep,
        )
        assert r.transitions[0].phase_after is None
        assert r.transitions[0].buffered_after is True

    def test_without_phase_the_figure_is_a_lower_bound(self):
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
        )
        assert r.phase_unavailable
        assert "lower bound" in r.caveat

    def test_unresolved_phase_is_not_counted_as_a_loss(self):
        """Unknown must not be read as 'no copy remains'."""
        after = phase_report(("ERG11", Phase.UNRESOLVED))
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            phase_before=after, phase_after=after,
        )
        assert r.buffer_losses == 0
        assert r.transitions[0].change is BufferChange.NOT_COMPARABLE
        # Unknown is None, never False: it must not be counted as unbuffered.
        assert r.transitions[0].buffered_after is None
        assert r.unbuffered_after == 0

    def test_unresolved_before_downgrades_a_loss_to_not_comparable(self):
        """The path that moves ``buffer_losses`` once phase is honoured.

        Het -> hom reads as LOST while the baseline is assumed buffered. If
        the baseline's phase is unresolved, the baseline buffer state is
        unknown, so the pair is NOT_COMPARABLE and must not be counted.
        """
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HOMOZYGOUS_ALT)],
            phase_before=phase_report(("ERG11", Phase.UNRESOLVED)),
            phase_after=phase_report(("ERG11", Phase.UNRESOLVED)),
        )
        t = r.transitions[0]
        assert t.buffered_before is None
        assert t.buffered_after is False
        assert t.change is BufferChange.NOT_COMPARABLE
        assert r.buffer_losses == 0
        # The end state is still known, so the headline count still sees it.
        assert r.unbuffered_after == 1


class TestSummary:
    def test_summary_mentions_the_headline(self):
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HOMOZYGOUS_ALT)],
        )
        assert "1 lost a buffer" in r.summary()
        assert "0 -> 1 unbuffered" in r.summary()

    def test_describe_is_readable(self):
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HOMOZYGOUS_ALT)],
        )
        d = r.transitions[0].describe()
        assert "ERG11 Y132F" in d and "buffer lost" in d


class TestTheHeadlineFigure:
    """unbuffered_after, and why buffer_losses alone was too narrow.

    Ford patient 9's MIC rose 1024-fold with buffer_losses == 0, because
    both ERG11 mutations were newly acquired and one arrived homozygous.
    Counting only transitions scored that patient as showing nothing.
    """

    def test_acquired_homozygous_counts_as_unbuffered(self):
        r = compare([], [call("ERG11", "K143R", Zygosity.HOMOZYGOUS_ALT)])
        assert r.buffer_losses == 0          # nothing was lost
        assert r.acquired_unbuffered == 1    # but it arrived unbuffered
        assert r.unbuffered_after == 1       # and the end state is the same

    def test_acquired_heterozygous_does_not(self):
        r = compare([], [call("ERG11", "F126L", Zygosity.HETEROZYGOUS)])
        assert r.unbuffered_after == 0
        assert r.acquired_unbuffered == 0

    def test_a_transition_also_counts_toward_it(self):
        """Both routes reach the same end state and both must count."""
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HETEROZYGOUS)],
            [call("ERG11", "Y132F", Zygosity.HOMOZYGOUS_ALT)],
        )
        assert r.buffer_losses == 1
        assert r.unbuffered_after == 1
        assert r.acquired_unbuffered == 0

    def test_baseline_is_available(self):
        r = compare(
            [call("ERG11", "Y132F", Zygosity.HOMOZYGOUS_ALT)],
            [call("ERG11", "Y132F", Zygosity.HOMOZYGOUS_ALT)],
        )
        assert r.unbuffered_before == 1
        assert r.unbuffered_after == 1
        assert r.buffer_losses == 0

    def test_summary_reports_the_change(self):
        r = compare([], [call("ERG11", "K143R", Zygosity.HOMOZYGOUS_ALT)])
        assert "0 -> 1 unbuffered" in r.summary()


class TestMechanismAndReportRendering:
    """Direct-construction coverage for the describe/summary branches."""

    def _transition(self, **overrides):
        from mycoamr.zygosity.transitions import Transition

        fields = {
            "gene": "ERG11",
            "mutation": "Y132F",
            "zygosity_before": Zygosity.HETEROZYGOUS,
            "zygosity_after": Zygosity.HETEROZYGOUS,
            "buffered_before": True,
            "buffered_after": False,
            "phase_after": Phase.TRANS,
        }
        fields.update(overrides)
        return Transition(**fields)

    def test_trans_second_mutation_mechanism(self):
        t = self._transition()
        assert "second mutation in trans" in t.mechanism
        assert "buffer lost" in t.describe()

    def test_unchanged_transition_has_no_mechanism(self):
        t = self._transition(buffered_after=True, phase_after=None)
        assert t.mechanism == ""
        assert "ERG11 Y132F" in t.describe()

    def test_report_lists_and_summary_branches(self):
        from mycoamr.zygosity.transitions import TransitionReport

        lost = self._transition()
        acquired = self._transition(
            zygosity_before=None,
            zygosity_after=Zygosity.HOMOZYGOUS_ALT,
            buffered_before=None,
            phase_after=None,
        )
        report = TransitionReport(transitions=[lost, acquired])
        assert report.unbuffered == [lost, acquired]
        assert report.losses == [lost]
        assert "acquired already unbuffered" in report.summary()
        assert report.caveat == ""
        assert "[acquired]" in acquired.describe()
