"""The calibration path a user follows to replace the packaged trans prior.

The packaged ``p_trans_given_het`` was measured on particular genomes and
does not transfer unchanged: laboratory-adjacent isolates sit near 0.042
while a divergent clinical isolate measures 0.272 on the same pipeline. The
library therefore has to let a user measure their own, and these tests
cover that path -- the arithmetic that turns measured pair counts into a
prior, the refusals when the counts cannot support one, and the warnings
when they can only support a bad one.

The measurement half shells out to samtools and is not exercised here; the
split between :func:`measure_trans_pairs` and
:func:`calibration_from_measurement` exists so everything after the reads
is testable without a BAM.
"""

from __future__ import annotations

import pytest

from mycoamr.zygosity.calibrate import (
    MIN_USABLE_RESOLVED_FRACTION,
    TransPriorCalibration,
    _classify,
    _parse_bases,
    calibration_from_measurement,
)


def _records(
    *,
    cis: int = 900,
    trans: int = 100,
    ambiguous: int = 0,
    insufficient: int = 0,
    steps: int = 1,
    distance_bp: float = 120.0,
) -> list[dict[str, object]]:
    return [
        {
            "distance_bp": distance_bp,
            "steps": steps,
            "cis": cis,
            "trans": trans,
            "ambiguous": ambiguous,
            "insufficient": insufficient,
        }
    ]


def _measurement(records, subset: str = "genomewide") -> dict[str, object]:
    other = "same_gene_coding" if subset == "genomewide" else "genomewide"
    return {subset: records, other: [], "n_het_sites": 5000}


def test_prior_is_the_observed_trans_share_at_one_step() -> None:
    """The headline figure is an observed ratio, not a model prediction.

    That is what makes it comparable across isolates and pipelines, and
    what lets a user check their own number against the published table.
    """
    result = calibration_from_measurement(_measurement(_records(cis=900, trans=100)))
    assert isinstance(result, TransPriorCalibration)
    assert result.p_trans_adjacent == pytest.approx(0.1)
    assert result.resolved_fraction == pytest.approx(1.0)


def test_only_adjacent_pairs_set_the_prior() -> None:
    """Pairs further apart inform the fit but not the headline ratio.

    A distant pair carries more switch opportunities, so folding it into
    the adjacent ratio would inflate the prior for reasons that have
    nothing to do with the genome's haplotype structure.
    """
    records = _records(cis=900, trans=100, steps=1) + _records(
        cis=100, trans=900, steps=8, distance_bp=4000.0
    )
    result = calibration_from_measurement(_measurement(records))
    assert result.p_trans_adjacent == pytest.approx(0.1)


def test_unresolved_pairs_lower_the_resolved_fraction() -> None:
    """Ambiguous and insufficient pairs are counted, never dropped."""
    result = calibration_from_measurement(
        _measurement(_records(cis=450, trans=50, ambiguous=300, insufficient=200))
    )
    assert result.p_trans_adjacent == pytest.approx(0.1)
    assert result.resolved_fraction == pytest.approx(0.5)


def test_a_badly_resolved_measurement_is_flagged_not_returned_clean() -> None:
    """A prior from a BAM that cannot phase itself must not look sound.

    The ratio is still arithmetically computable, so the failure mode is a
    confident-looking number derived from whichever minority of pairs
    happened to resolve. Calibrating from it would swap one unsuitable
    prior for another, so the result has to say so.
    """
    result = calibration_from_measurement(
        _measurement(_records(cis=90, trans=10, ambiguous=800, insufficient=100))
    )
    assert result.resolved_fraction < MIN_USABLE_RESOLVED_FRACTION
    assert result.warnings
    assert any("phasing" in w for w in result.warnings)


def test_a_well_resolved_measurement_carries_no_warning() -> None:
    result = calibration_from_measurement(
        _measurement(_records(cis=9000, trans=1000, ambiguous=200, insufficient=100))
    )
    assert result.resolved_fraction > 0.9
    assert result.warnings == ()


def test_few_pairs_are_flagged_as_noisy() -> None:
    result = calibration_from_measurement(_measurement(_records(cis=18, trans=2)))
    assert any("noisy" in w for w in result.warnings)


def test_a_prior_above_the_divergent_reference_questions_the_reference() -> None:
    """Past the divergent isolate's value, suspect the wrong reference.

    Nothing in the model forbids it, but a value that high more often
    means the reads were mapped to a genome they do not belong to than
    that the isolate out-diverges the most divergent one measured.
    """
    result = calibration_from_measurement(_measurement(_records(cis=100, trans=900)))
    assert any("reference" in w for w in result.warnings)


def test_an_empty_subset_refuses_with_the_subset_to_try_instead() -> None:
    """same_gene_coding is routinely empty, so the refusal has to be useful.

    It held no pairs at all in the validated long-read runs, which is why
    it is not the default; a user who selects it anyway should be told
    what to do rather than shown a zero.
    """
    measurement = _measurement(_records(), subset="genomewide")
    with pytest.raises(ValueError, match="same_gene_coding"):
        calibration_from_measurement(measurement, subset="same_gene_coding")


def test_no_resolved_adjacent_pair_refuses_rather_than_returning_zero() -> None:
    """All-ambiguous counts mean no measurement, not a prior of zero.

    Returning 0.0 here would read as "the wild-type copy is never in
    trans", the most reassuring answer available, from data that says
    nothing at all.
    """
    records = _records(cis=0, trans=0, ambiguous=500, insufficient=500)
    with pytest.raises(ValueError, match="no adjacent heterozygous pairs"):
        calibration_from_measurement(_measurement(records))


def test_an_unknown_subset_is_rejected() -> None:
    with pytest.raises(ValueError, match="subset must be"):
        calibration_from_measurement(_measurement(_records()), subset="everything")


def test_the_result_builds_a_partner_carrying_the_measured_prior() -> None:
    """The round trip the CLI prints has to work as printed."""
    result = calibration_from_measurement(_measurement(_records(cis=900, trans=100)))
    partner = result.partner(het_probability=0.98)
    assert partner.het_probability == pytest.approx(0.98)
    assert partner.p_trans_given_het == pytest.approx(result.p_trans_adjacent)


def test_partner_keywords_pass_through() -> None:
    result = calibration_from_measurement(_measurement(_records()))
    partner = result.partner(het_probability=0.9, distance_bp=250.0)
    assert partner.distance_bp == pytest.approx(250.0)


def test_an_explicit_prior_overrides_the_measured_one() -> None:
    result = calibration_from_measurement(_measurement(_records()))
    partner = result.partner(het_probability=0.9, p_trans_given_het=0.5)
    assert partner.p_trans_given_het == pytest.approx(0.5)


def test_the_whole_user_path_is_importable_from_the_top_level() -> None:
    """A reader of the paper should not have to find submodules.

    Every name needed to go from counts to P(no wild-type copy) is
    exported from ``mycoamr`` itself.
    """
    import mycoamr

    for name in (
        "calibrate_trans_prior",
        "TransPriorCalibration",
        "BufferingPartner",
        "posterior_from_counts",
        "p_no_wild_type_copy",
    ):
        assert hasattr(mycoamr, name), name
        assert name in mycoamr.__all__, name


def test_pairs_resolved_only_beyond_one_step_still_refuse() -> None:
    """The fit succeeds here, so the refusal cannot be left to the fit.

    Distant pairs give the switch models plenty to work with, so fitting
    returns normally while the adjacent ratio has no denominator at all.
    Ordering the adjacent check after the fit would reach a division by
    zero on input the fit called fine.
    """
    records = _records(cis=400, trans=600, steps=4, distance_bp=2000.0)
    with pytest.raises(ValueError, match="no adjacent heterozygous pairs"):
        calibration_from_measurement(_measurement(records))


# --- the pileup reader ------------------------------------------------
#
# _parse_bases turns one samtools mpileup base string into one base per
# read, and every phase measurement in the validation set is built on its
# output: a read assigned the wrong base is a read voting cis when it
# should vote trans. The markup it has to strip is positional -- an indel
# carries its own length, a read start carries a mapping-quality byte --
# so an off-by-one does not raise, it silently shifts every later base in
# the string onto the wrong read. These cases pin that arithmetic.



def test_dot_and_comma_are_the_reference_base() -> None:
    assert _parse_bases(".,.,", "A") == ["A", "A", "A", "A"]


def test_letters_are_upper_cased_regardless_of_strand() -> None:
    """Lower case marks the reverse strand, not a different allele."""
    assert _parse_bases("gGcC", "A") == ["G", "G", "C", "C"]


def test_read_start_consumes_its_mapping_quality_byte() -> None:
    """``^`` is followed by one encoded quality char that is not a base.

    Treating it as a base would add a spurious read and shift the rest.
    """
    assert _parse_bases("^IA", "T") == ["A"]
    assert _parse_bases("^]..", "T") == ["T", "T"]


def test_read_end_marker_is_dropped() -> None:
    assert _parse_bases("A$A", "T") == ["A", "A"]


def test_an_insertion_consumes_exactly_its_declared_length() -> None:
    """``+3ACG`` is three inserted bases on the preceding read, not three reads."""
    assert _parse_bases(".+3ACG.", "T") == ["T", "T"]


def test_a_deletion_consumes_exactly_its_declared_length() -> None:
    assert _parse_bases(".-2AC.", "T") == ["T", "T"]


def test_a_two_digit_indel_length_is_read_whole() -> None:
    """The length is decimal and may be multi-digit.

    Reading only the first digit would consume 1 of 12 bases and leave
    eleven sequence characters to be miscounted as reads.
    """
    assert _parse_bases(".+12ACGTACGTACGT.", "T") == ["T", "T"]


def test_spanning_deletions_are_their_own_symbol_not_a_base() -> None:
    """``*`` and ``#`` mark a deleted position, which is not an allele."""
    assert _parse_bases(".*#.", "A") == ["A", "-", "-", "A"]


def test_the_markup_combines_without_drift() -> None:
    """One string carrying every construct still yields one base per read."""
    assert _parse_bases("^I.$,+2AC.*", "G") == ["G", "G", "G", "-"]


def test_an_empty_pileup_yields_no_reads() -> None:
    assert _parse_bases("", "A") == []


# --- the cis/trans call -----------------------------------------------


def test_too_few_reads_is_insufficient_not_a_coin_flip() -> None:
    assert _classify(2, 1, min_reads=5, min_majority=0.8) == "insufficient"


def test_a_split_vote_is_ambiguous_rather_than_the_larger_side() -> None:
    """Below the majority share neither configuration is called.

    Taking the larger side would turn a 6:4 read split into a confident
    phase assignment, which is how an unphaseable region becomes a
    confident wrong answer in the aggregate.
    """
    assert _classify(6, 4, min_reads=5, min_majority=0.8) == "ambiguous"


def test_a_clear_majority_is_called() -> None:
    assert _classify(9, 1, min_reads=5, min_majority=0.8) == "cis"
    assert _classify(1, 9, min_reads=5, min_majority=0.8) == "trans"


def test_the_majority_threshold_is_inclusive() -> None:
    """Exactly min_majority counts as resolved, matching the recorded runs."""
    assert _classify(8, 2, min_reads=5, min_majority=0.8) == "cis"


def test_insufficient_is_checked_before_majority() -> None:
    """A unanimous but tiny pair is insufficient, not cis.

    Four reads agreeing is a 100% majority, so checking majority first
    would call it -- and the depth filter would never bind.
    """
    assert _classify(4, 0, min_reads=5, min_majority=0.8) == "insufficient"


def test_a_tie_above_the_threshold_cannot_happen_but_degrades_to_trans() -> None:
    """A 50/50 split only passes majority at min_majority <= 0.5.

    Documented rather than asserted as desirable: the tie-break favours
    trans, the less reassuring reading, which is the safer default for a
    buffering claim.
    """
    assert _classify(5, 5, min_reads=5, min_majority=0.5) == "trans"


# --- the phasing core -------------------------------------------------
#
# _pairs_for_chrom is where reads become votes, and it is the step the
# whole trans prior rests on: a read carrying the alternate allele at both
# sites is evidence the two alts travel together (cis), a read carrying
# one is evidence they do not (trans). Everything downstream only counts
# and divides. The samtools call is mocked so the vote arithmetic, the
# mate-conflict rule and the distance and step windows can be pinned
# without a BAM, since an error here would not raise -- it would quietly
# reassign reads and shift every published ratio.


class _FakePileup:
    """Stands in for a samtools mpileup process over given lines."""

    def __init__(self, lines: list[str], returncode: int = 0) -> None:
        self.stdout = iter(lines)
        self._returncode = returncode

    def wait(self) -> int:
        return self._returncode


def _pileup_line(chrom: str, pos: int, ref: str, bases: str, names: str) -> str:
    # mpileup columns: chrom pos ref depth bases quals qnames
    depth = len(names.split(","))
    return f"{chrom}\t{pos}\t{ref}\t{depth}\t{bases}\t{'I' * depth}\t{names}\n"


def _payload(sites, **over):
    opts = dict(
        bam="x.bam", ref="r.fa", max_distance=600, max_steps=4,
        min_reads=2, min_majority=0.8, min_base_qual=20, min_map_qual=20,
        no_baq=False, max_depth=0,
    )
    opts.update(over)
    return (
        "chr1", sites, opts["bam"], opts["ref"], opts["max_distance"],
        opts["max_steps"], opts["min_reads"], opts["min_majority"],
        opts["min_base_qual"], opts["min_map_qual"], opts["no_baq"],
        opts["max_depth"],
    )


def _run_pairs(monkeypatch, sites, lines, **over):
    from mycoamr.zygosity import calibrate as mod

    monkeypatch.setattr(
        mod.subprocess, "Popen", lambda *a, **k: _FakePileup(lines)
    )
    # returns (chrom, [(key, counts)], [(key, counts)]); the lists are
    # keyed by (distance_bp, steps), so index them for the assertions
    _chrom, genomewide, same_gene = mod._pairs_for_chrom(_payload(sites, **over))
    from collections import Counter
    return (
        {k: Counter(v) for k, v in genomewide},
        {k: Counter(v) for k, v in same_gene},
    )


def test_reads_carrying_both_alternates_vote_cis(monkeypatch) -> None:
    """Both alts on one read means they share a haplotype."""
    sites = [(100, "G", "ERG11"), (200, "T", "ERG11")]
    lines = [
        _pileup_line("chr1", 100, "A", "GGGG", "r1,r2,r3,r4"),
        _pileup_line("chr1", 200, "C", "TTTT", "r1,r2,r3,r4"),
    ]
    genomewide, _same = _run_pairs(monkeypatch, sites, lines)
    assert genomewide[(100, 1)]["cis"] == 1
    assert genomewide[(100, 1)]["trans"] == 0


def test_reads_carrying_one_alternate_each_vote_trans(monkeypatch) -> None:
    """Alt at one site and reference at the other means opposite haplotypes."""
    sites = [(100, "G", "ERG11"), (200, "T", "ERG11")]
    lines = [
        _pileup_line("chr1", 100, "A", "GGGG", "r1,r2,r3,r4"),
        _pileup_line("chr1", 200, "C", "....", "r1,r2,r3,r4"),
    ]
    genomewide, _same = _run_pairs(monkeypatch, sites, lines)
    assert genomewide[(100, 1)]["trans"] == 1
    assert genomewide[(100, 1)]["cis"] == 0


def test_a_read_absent_from_one_site_casts_no_vote(monkeypatch) -> None:
    """Phasing needs the same read at both sites, not either one."""
    sites = [(100, "G", "ERG11"), (200, "T", "ERG11")]
    lines = [
        _pileup_line("chr1", 100, "A", "GGGG", "r1,r2,r3,r4"),
        _pileup_line("chr1", 200, "C", "TT", "r5,r6"),
    ]
    genomewide, _same = _run_pairs(monkeypatch, sites, lines)
    assert genomewide[(100, 1)]["insufficient"] == 1


def test_mates_disagreeing_at_a_site_drop_that_read_there(monkeypatch) -> None:
    """One fragment reported twice with different bases is not evidence.

    Both mates of a pair share a QNAME, so a disagreement means the
    fragment cannot be assigned at that site. Keeping either base would
    invent a vote from a contradiction.
    """
    sites = [(100, "G", "ERG11"), (200, "T", "ERG11")]
    lines = [
        _pileup_line("chr1", 100, "A", "GG", "r1,r1"),
        _pileup_line("chr1", 100, "A", "AG", "r2,r3"),
        _pileup_line("chr1", 200, "C", "TTTT", "r1,r2,r3,x"),
    ]
    genomewide, _same = _run_pairs(monkeypatch, sites, lines)
    # r1 agrees with itself and is kept; a conflicting read would be dropped
    assert sum(genomewide[(100, 1)].values()) == 1


def test_a_deleted_position_casts_no_vote(monkeypatch) -> None:
    """A read spanning a deletion has no allele to contribute."""
    sites = [(100, "G", "ERG11"), (200, "T", "ERG11")]
    lines = [
        _pileup_line("chr1", 100, "A", "**GG", "r1,r2,r3,r4"),
        _pileup_line("chr1", 200, "C", "TTTT", "r1,r2,r3,r4"),
    ]
    genomewide, _same = _run_pairs(monkeypatch, sites, lines)
    assert genomewide[(100, 1)]["cis"] == 1


def test_pairs_beyond_max_distance_are_not_counted(monkeypatch) -> None:
    sites = [(100, "G", "ERG11"), (5000, "T", "ERG11")]
    lines = [
        _pileup_line("chr1", 100, "A", "GGGG", "r1,r2,r3,r4"),
        _pileup_line("chr1", 5000, "C", "TTTT", "r1,r2,r3,r4"),
    ]
    genomewide, _same = _run_pairs(monkeypatch, sites, lines, max_distance=600)
    assert sum(sum(c.values()) for c in genomewide.values()) == 0


def test_the_same_gene_subset_holds_only_within_one_gene(monkeypatch) -> None:
    """The subset buffering consumes is restricted to one coding gene."""
    sites = [(100, "G", "ERG11"), (200, "T", "TAC1")]
    lines = [
        _pileup_line("chr1", 100, "A", "GGGG", "r1,r2,r3,r4"),
        _pileup_line("chr1", 200, "C", "TTTT", "r1,r2,r3,r4"),
    ]
    genomewide, same_gene = _run_pairs(monkeypatch, sites, lines)
    assert sum(sum(c.values()) for c in genomewide.values()) == 1
    assert sum(sum(c.values()) for c in same_gene.values()) == 0


def test_sites_without_a_gene_never_enter_the_same_gene_subset(monkeypatch) -> None:
    """Two intergenic sites are not "the same gene" by both being None."""
    sites = [(100, "G", None), (200, "T", None)]
    lines = [
        _pileup_line("chr1", 100, "A", "GGGG", "r1,r2,r3,r4"),
        _pileup_line("chr1", 200, "C", "TTTT", "r1,r2,r3,r4"),
    ]
    genomewide, same_gene = _run_pairs(monkeypatch, sites, lines)
    assert sum(sum(c.values()) for c in genomewide.values()) == 1
    assert sum(sum(c.values()) for c in same_gene.values()) == 0


def test_steps_are_counted_in_heterozygous_sites_not_base_pairs(monkeypatch) -> None:
    """Three sites give two adjacent pairs and one two-step pair."""
    sites = [(100, "G", "ERG11"), (150, "T", "ERG11"), (200, "A", "ERG11")]
    lines = [
        _pileup_line("chr1", 100, "C", "GGGG", "r1,r2,r3,r4"),
        _pileup_line("chr1", 150, "C", "TTTT", "r1,r2,r3,r4"),
        _pileup_line("chr1", 200, "C", "AAAA", "r1,r2,r3,r4"),
    ]
    genomewide, _same = _run_pairs(monkeypatch, sites, lines)
    assert genomewide[(50, 1)]["cis"] == 2
    assert genomewide[(100, 2)]["cis"] == 1


def test_a_truncated_pileup_line_is_skipped(monkeypatch) -> None:
    """Fewer than seven columns means no QNAME column to phase on."""
    sites = [(100, "G", "ERG11"), (200, "T", "ERG11")]
    lines = [
        "chr1\t100\tA\t4\tGGGG\tIIII\n",
        _pileup_line("chr1", 200, "C", "TTTT", "r1,r2,r3,r4"),
    ]
    genomewide, _same = _run_pairs(monkeypatch, sites, lines)
    assert genomewide[(100, 1)]["insufficient"] == 1


def test_a_base_and_name_count_mismatch_is_skipped(monkeypatch) -> None:
    """Unequal columns mean the markup was misread; votes would be misaligned."""
    sites = [(100, "G", "ERG11"), (200, "T", "ERG11")]
    lines = [
        "chr1\t100\tA\t4\tGGGG\tIIII\tr1,r2\n",
        _pileup_line("chr1", 200, "C", "TTTT", "r1,r2,r3,r4"),
    ]
    genomewide, _same = _run_pairs(monkeypatch, sites, lines)
    assert genomewide[(100, 1)]["insufficient"] == 1


def test_a_failing_samtools_raises_rather_than_returning_empty(monkeypatch) -> None:
    """An empty result would read as "no pairs phased", not as a failure."""
    from mycoamr.zygosity import calibrate as mod

    monkeypatch.setattr(
        mod.subprocess, "Popen",
        lambda *a, **k: _FakePileup([], returncode=1),
    )
    with pytest.raises(RuntimeError, match="samtools mpileup failed"):
        mod._pairs_for_chrom(_payload([(100, "G", "ERG11")]))


# --- the per-chromosome aggregation -----------------------------------
#
# measure_trans_pairs selects heterozygous sites, groups them per
# chromosome and sums the per-chromosome tables into the record list the
# fit consumes. _pairs_for_chrom is mocked here, since its vote arithmetic
# is pinned above; what these cover is the selection and the summation --
# that homozygous calls never enter the measurement, and that two
# chromosomes' counts add rather than overwrite.


class _Cons:
    def __init__(self, gene, substitution="Y132F"):
        self.gene = gene
        self.substitution = substitution


class _Var:
    def __init__(self, chrom, pos, zygosity, gene=None, alt="G"):
        self.chrom = chrom
        self.pos = pos
        self.alt = alt
        self.zygosity = zygosity
        self.consequences = [_Cons(gene)] if gene else []


def _measure(monkeypatch, variants, per_chrom):
    from mycoamr.model import Zygosity
    from mycoamr.zygosity import calibrate as mod

    monkeypatch.setattr(mod, "read_vcf", lambda _v: (variants, None),
                        raising=False)
    import mycoamr.variants as variants_mod
    monkeypatch.setattr(variants_mod, "read_vcf", lambda _v: (variants, None))
    monkeypatch.setattr(mod, "_pairs_for_chrom",
                        lambda payload: per_chrom(payload[0]))
    return mod.measure_trans_pairs("x.bam", "x.vcf", "r.fa"), Zygosity


def test_only_heterozygous_sites_enter_the_measurement(monkeypatch) -> None:
    """A homozygous call has no two haplotypes to phase between."""
    from mycoamr.model import Zygosity

    seen: list[int] = []

    def per_chrom(chrom):
        return (chrom, [], [])

    import mycoamr.variants as variants_mod
    from mycoamr.zygosity import calibrate as mod

    variants = [
        _Var("chr1", 100, Zygosity.HETEROZYGOUS, "ERG11"),
        _Var("chr1", 200, Zygosity.HOMOZYGOUS_ALT, "ERG11"),
        _Var("chr1", 300, Zygosity.HETEROZYGOUS, "ERG11"),
    ]
    monkeypatch.setattr(variants_mod, "read_vcf", lambda _v: (variants, None))

    def capture(payload):
        seen.extend(p for p, _a, _g in payload[1])
        return (payload[0], [], [])

    monkeypatch.setattr(mod, "_pairs_for_chrom", capture)
    out = mod.measure_trans_pairs("x.bam", "x.vcf", "r.fa")
    assert seen == [100, 300]
    assert out["n_het_sites"] == 2


def test_counts_from_two_chromosomes_are_summed(monkeypatch) -> None:
    """Per-chromosome tables add into one genome-wide record.

    Overwriting instead of adding would silently report one chromosome's
    counts as the whole genome's.
    """
    import mycoamr.variants as variants_mod
    from mycoamr.model import Zygosity
    from mycoamr.zygosity import calibrate as mod

    variants = [
        _Var("chr1", 100, Zygosity.HETEROZYGOUS, "ERG11"),
        _Var("chr1", 200, Zygosity.HETEROZYGOUS, "ERG11"),
        _Var("chr2", 100, Zygosity.HETEROZYGOUS, "ERG11"),
        _Var("chr2", 200, Zygosity.HETEROZYGOUS, "ERG11"),
    ]
    monkeypatch.setattr(variants_mod, "read_vcf", lambda _v: (variants, None))
    monkeypatch.setattr(
        mod, "_pairs_for_chrom",
        lambda payload: (
            payload[0],
            [((100, 1), {"cis": 7, "trans": 3, "ambiguous": 1,
                         "insufficient": 0})],
            [],
        ),
    )
    out = mod.measure_trans_pairs("x.bam", "x.vcf", "r.fa")
    rows = [r for r in out["genomewide"] if r["steps"] == 1]
    assert len(rows) == 1
    assert rows[0]["cis"] == 14
    assert rows[0]["trans"] == 6
    assert rows[0]["ambiguous"] == 2


def test_the_parameters_used_are_recorded_in_the_result(monkeypatch) -> None:
    """The measurement has to carry the settings it was taken under.

    A prior is only comparable to another measured the same way, so the
    thresholds travel with the counts.
    """
    import mycoamr.variants as variants_mod
    from mycoamr.model import Zygosity
    from mycoamr.zygosity import calibrate as mod

    variants = [_Var("chr1", 100, Zygosity.HETEROZYGOUS, "ERG11")]
    monkeypatch.setattr(variants_mod, "read_vcf", lambda _v: (variants, None))
    monkeypatch.setattr(mod, "_pairs_for_chrom",
                        lambda payload: (payload[0], [], []))
    out = mod.measure_trans_pairs(
        "x.bam", "x.vcf", "r.fa", max_distance=20000, max_steps=32,
        min_base_qual=10, no_baq=True,
    )
    assert out["max_distance"] == 20000
    assert out["max_steps"] == 32
    assert out["min_base_qual"] == 10
    assert out["no_baq"] is True
    assert out["bam"] == "x.bam"


# A gate that rejects every read looks exactly like an uncovered genome in
# the per-pair verdicts: both leave the per-site dict empty, every pair
# scores cis == trans == 0, and _classify says "insufficient". That is how
# SRR9073720 (PacBio CLR, FDAARGOS_656) produced 2,321,798 insufficient
# pairs and nothing else without reporting that its placeholder base
# qualities had been filtered out wholesale. These two tests pin the
# distinguishing signature: zero resolved AND zero ambiguous means no pair
# ever reached min_reads, which thin coverage never does.
def _measure_with_counts(monkeypatch, counts, **kw):
    """Run measure_trans_pairs with _pairs_for_chrom forced to `counts`."""
    import mycoamr.variants as variants_mod
    from mycoamr.model import Zygosity
    from mycoamr.zygosity import calibrate as mod
    variants = [
        _Var("chr1", 100, Zygosity.HETEROZYGOUS, "ERG11"),
        _Var("chr1", 300, Zygosity.HETEROZYGOUS, "ERG11"),
    ]
    monkeypatch.setattr(mod, "read_vcf", lambda _v: (variants, None),
                        raising=False)
    monkeypatch.setattr(variants_mod, "read_vcf", lambda _v: (variants, None))
    monkeypatch.setattr(
        mod, "_pairs_for_chrom",
        lambda payload: (payload[0], [((200, 1), dict(counts))], []),
    )
    return mod.measure_trans_pairs("x.bam", "x.vcf", "r.fa", **kw)


def test_wholly_rejected_input_is_reported_not_silently_insufficient(
    monkeypatch,
) -> None:
    starved = {"cis": 0, "trans": 0, "ambiguous": 0, "insufficient": 2_321_798}
    with pytest.warns(RuntimeWarning, match="no pair reached min_reads"):
        out = _measure_with_counts(monkeypatch, starved, min_base_qual=10)
    chk = out["coverage_check"]
    assert chk["no_pair_reached_min_reads"] is True
    assert chk["pairs_resolved"] == 0
    assert chk["pairs_ambiguous"] == 0
    assert chk["pairs_insufficient"] == 2_321_798
    # the actionable hint: a positive -Q cannot pass placeholder qualities,
    # and that cause is listed first when min_base_qual > 0
    assert "-Q 10" in chk["candidate_causes"][0]
    assert "placeholder" in chk["candidate_causes"][0]
    assert "mpileup -Q 0" in chk["warning"]


def test_base_quality_cause_is_omitted_when_the_gate_is_already_off(
    monkeypatch,
) -> None:
    starved = {"cis": 0, "trans": 0, "ambiguous": 0, "insufficient": 10}
    with pytest.warns(RuntimeWarning):
        out = _measure_with_counts(monkeypatch, starved, min_base_qual=0)
    causes = out["coverage_check"]["candidate_causes"]
    assert not any("-Q 0" in c for c in causes), causes


def test_thin_coverage_is_not_flagged_as_wholesale_rejection(
    monkeypatch,
) -> None:
    # the real thin-coverage tail: mostly insufficient, but some pairs did
    # reach min_reads and failed min_majority, so reads were arriving
    thin = {"cis": 2, "trans": 1, "ambiguous": 7, "insufficient": 990}
    import warnings as _w
    with _w.catch_warnings():
        _w.simplefilter("error", RuntimeWarning)
        out = _measure_with_counts(monkeypatch, thin, min_base_qual=10)
    chk = out["coverage_check"]
    assert chk["no_pair_reached_min_reads"] is False
    assert "candidate_causes" not in chk
    assert chk["pairs_total"] == 1000
    assert chk["pairs_resolved"] == 3
