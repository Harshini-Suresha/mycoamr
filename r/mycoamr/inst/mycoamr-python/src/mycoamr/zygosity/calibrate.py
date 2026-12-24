"""Calibrate the trans prior from a user's own reads.

``p_trans_given_het`` is the probability that a heterozygous partner's
wild-type allele sits on the opposite haplotype from a focal resistance
call, and it is the input that decides whether a buffered call is read as
protected or exposed. The packaged default is a measured value, but it was
measured on particular genomes, and the measurement does not transfer
unchanged: across eight laboratory-adjacent isolates the adjacent-site
value lands near 0.042, while a divergent clinical isolate measures 0.272
on the same pipeline, a 6.5-fold difference that moves P(no wild-type
copy) by the same factor for an otherwise identical call.

A single species-level prior is therefore unsafe for a genome whose
divergence from the reference is unknown, which is the normal case
clinically. This module is how a user replaces it with a value measured on
their own isolate:

    from mycoamr.zygosity import calibrate_trans_prior

    fit = calibrate_trans_prior(bam="sample.bam", vcf="sample.vcf.gz",
                                ref="calb.fa")
    partner = BufferingPartner(het_probability=0.98,
                               p_trans_given_het=fit.p_trans_adjacent)

or equivalently ``mycoamr calibrate --bam ... --vcf ... --ref ...``.

Pairs of heterozygous sites are phased by co-occurrence on individual
reads or fragments, via one ``samtools mpileup`` pass per chromosome, and
each pair within ``max_distance`` votes cis (alt alleles travel together)
or trans. Pairs need ``min_reads`` shared reads and a ``min_majority``
share for one configuration to win; the rest are counted as insufficient
or ambiguous and never silently dropped, so a low-confidence BAM shows up
as a low resolved fraction rather than as a confident wrong answer.

Short-read BAMs reach about one fragment length. A long-read BAM reaches
kilobases with ``max_distance=20000``; this code does not care which, but
ONT bases run at lower qualities than Illumina, so long-read runs should
relax ``min_base_qual`` and pass ``no_baq=True``. Chromosomes are
independent, so ``jobs=N`` measures them concurrently with identical
counts -- but each worker holds one chromosome's phasing dict in RAM, so
on a 16 GB machine keep ``jobs`` at 1 or 2 for deep long-read BAMs.

Requires ``samtools`` on PATH; the measurement is a read-level operation
and there is no pure-Python fallback.
"""

from __future__ import annotations

import re
import subprocess
import sys
import tempfile
import warnings
from collections import Counter, defaultdict
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

MAX_DISTANCE_DEFAULT = 600
MAX_STEPS_DEFAULT = 8


#: One chromosome's work item for :func:`_pairs_for_chrom`: the chromosome,
#: its heterozygous sites as (position, alt allele, gene or None), then the
#: alignment, reference and every measurement threshold.
ChromPayload = tuple[
    str,
    list[tuple[int, str, str | None]],
    str, str, int, int, int, float, int, int, bool, int,
]

#: Counts keyed by (distance_bp, steps), as returned per chromosome.
PairTable = list[tuple[tuple[int, int], dict[str, int]]]


def _parse_bases(bases: str, refbase: str) -> list[str]:
    """One base per read from a pileup string (markup stripped)."""
    calls: list[str] = []
    i = 0
    while i < len(bases):
        c = bases[i]
        if c == "^":
            i += 2
            continue
        if c == "$":
            i += 1
            continue
        if c in "+-":
            m = re.match(r"[+-](\d+)", bases[i:])
            if m:
                i += 1 + len(m.group(1)) + int(m.group(1))
                continue
        if c in ".,":
            calls.append(refbase)
        elif c.upper() in "ACGTN":
            calls.append(c.upper())
        elif c in "*#":
            calls.append("-")
        i += 1
    return calls


def _classify(cis: int, trans: int, min_reads: int, min_majority: float) -> str:
    total = cis + trans
    if total < min_reads:
        return "insufficient"
    if max(cis, trans) / total < min_majority:
        return "ambiguous"
    return "cis" if cis > trans else "trans"


def _pairs_for_chrom(payload: ChromPayload) -> tuple[str, PairTable, PairTable]:
    """Resolved-pair counters for one chromosome (mpileup + phasing).

    ``payload`` is ``(chrom, sites, bam, ref, max_distance, max_steps,
    min_reads, min_majority, min_base_qual, min_map_qual, no_baq,
    max_depth)`` with
    ``sites`` a position-sorted list of ``(pos, alt, gene)`` tuples.
    Returns ``(chrom, genomewide_items, same_gene_items)`` where each
    items list is ``[((distance_bp, steps), {verdict: count}), ...]``.
    Top-level so chromosomes can be measured in worker processes
    (``--jobs``): per-chromosome mpileup at long-read depth dominates
    the runtime, and chromosomes are independent.
    """
    (
        chrom,
        sites,
        bam,
        ref,
        max_distance,
        max_steps,
        min_reads,
        min_majority,
        min_base_qual,
        min_map_qual,
        no_baq,
        max_depth,
    ) = payload
    with tempfile.NamedTemporaryFile("w", suffix=".pos", delete=False) as fh:
        for pos, _alt, _gene in sites:
            fh.write(f"{chrom}\t{pos}\n")
        posfile = fh.name
    # position -> {read name: base}; a name whose two mates disagree
    # at a site is dropped at that site (same rule as readbacked_phase).
    at: dict[int, dict[str, str]] = defaultdict(dict)
    conflict: dict[int, set[str]] = defaultdict(set)

    # Stream mpileup line-by-line instead of capture_output=True: the
    # latter materialises a whole chromosome's pileup in RAM (hundreds
    # of MB at long-read depth, before parsing starts), and splitlines()
    # copies it again. stderr goes to a scratch file so a chatty
    # samtools cannot deadlock on a full pipe while stdout drains.
    with tempfile.TemporaryFile("w+") as err:
        # -B/--no-BAQ matters on long reads: BAQ's per-read HMM over
        # multi-kb reads is catastrophically slow and memory-hungry
        # (single-position ONT mpileup: >120 s with BAQ, 0.09 s with -B,
        # measured 2026-12-15). Short-read runs keep BAQ (the default) so
        # the shipped short-read measurement is unchanged.
        mpileup_cmd = [
            "samtools", "mpileup",
            *(["-B"] if no_baq else []),
            "-f", ref, "-l", posfile,
            "--output-QNAME", "-Q", str(min_base_qual),
            "-q", str(min_map_qual),
            *(["-d", str(max_depth)] if max_depth else []),
            "-A", bam,
        ]
        proc = subprocess.Popen(
            mpileup_cmd,
            stdout=subprocess.PIPE,
            stderr=err,
            text=True,
        )
        assert proc.stdout is not None
        for line in proc.stdout:
            fields = line.split("\t")
            if len(fields) < 7:
                continue
            pos = int(fields[1])
            calls = _parse_bases(fields[4], fields[2].upper())
            names = fields[6].split(",")
            if len(calls) != len(names):
                continue
            site = at[pos]
            for name, call in zip(names, calls, strict=True):
                if name in conflict[pos]:
                    continue
                if name in site and site[name] != call:
                    conflict[pos].add(name)
                    del site[name]
                else:
                    site[name] = call

        returncode = proc.wait()
        Path(posfile).unlink(missing_ok=True)
        if returncode != 0:
            err.seek(0)
            raise RuntimeError(
                f"samtools mpileup failed for {chrom}: {err.read()[:500]}"
            )

    genomewide: dict[tuple[int, int], Counter[str]] = defaultdict(Counter)
    same_gene: dict[tuple[int, int], Counter[str]] = defaultdict(Counter)
    for steps in range(1, max_steps + 1):
        for i in range(len(sites) - steps):
            a_pos, a_alt, a_gene = sites[i]
            b_pos, b_alt, b_gene = sites[i + steps]
            dist = b_pos - a_pos
            if dist <= 0 or dist > max_distance:
                continue
            da, db = at.get(a_pos, {}), at.get(b_pos, {})
            cis = trans = 0
            for name, ba in da.items():
                bb = db.get(name)
                if bb is None or ba == "-" or bb == "-":
                    continue
                if (ba == a_alt) == (bb == b_alt):
                    cis += 1
                else:
                    trans += 1
            verdict = _classify(cis, trans, min_reads, min_majority)
            genomewide[(dist, steps)][verdict] += 1
            if a_gene is not None and a_gene == b_gene:
                same_gene[(dist, steps)][verdict] += 1
    return (
        chrom,
        [(key, dict(counts)) for key, counts in genomewide.items()],
        [(key, dict(counts)) for key, counts in same_gene.items()],
    )


def measure_trans_pairs(
    bam: str,
    vcf: str,
    ref: str,
    *,
    max_distance: int = MAX_DISTANCE_DEFAULT,
    max_steps: int = MAX_STEPS_DEFAULT,
    min_reads: int = 5,
    min_majority: float = 0.8,
    min_base_qual: int = 20,
    min_map_qual: int = 20,
    jobs: int = 1,
    no_baq: bool = False,
    max_depth: int = 0,
) -> dict[str, Any]:
    from mycoamr.model import Zygosity
    from mycoamr.panels import canonical_gene
    from mycoamr.variants import read_vcf

    variants, _report = read_vcf(vcf)
    hets = [v for v in variants if v.zygosity is Zygosity.HETEROZYGOUS]

    def gene_of(variant: Any) -> str | None:
        for cons in variant.consequences:
            if cons.gene and cons.substitution is not None:
                return canonical_gene(cons.gene, "Candida albicans")
        return None

    gene_by_pos = {
        (v.chrom, v.pos): gene_of(v) for v in hets if gene_of(v) is not None
    }
    by_chrom: dict[str, list[Any]] = defaultdict(list)
    for v in hets:
        by_chrom[v.chrom].append(v)

    # (distance, steps) -> [cis, trans, ambiguous, insufficient]
    genomewide: dict[tuple[int, int], Counter[str]] = defaultdict(Counter)
    same_gene: dict[tuple[int, int], Counter[str]] = defaultdict(Counter)

    payloads: list[ChromPayload] = []
    for chrom, group in sorted(by_chrom.items()):
        group.sort(key=lambda v: v.pos)
        sites = [
            (
                v.pos,
                v.alt.upper(),
                gene_by_pos.get((v.chrom, v.pos)),
            )
            for v in group
        ]
        payloads.append(
            (
                chrom,
                sites,
                bam,
                ref,
                max_distance,
                max_steps,
                min_reads,
                min_majority,
                min_base_qual,
                min_map_qual,
                no_baq,
                max_depth,
            )
        )

    def absorb(result: tuple[str, PairTable, PairTable]) -> None:
        chrom_done, gw_items, sg_items = result
        for key, counts in gw_items:
            genomewide[key].update(counts)
        for key, counts in sg_items:
            same_gene[key].update(counts)
        print(f"{chrom_done}: done", file=sys.stderr)

    if jobs and jobs > 1:
        if jobs > 2:
            print(
                f"warning: --jobs {jobs}: each worker holds a full "
                "chromosome's phasing dict in RAM; on a 16 GB machine "
                "this can swap-thrash (see module docstring) — "
                "--jobs 1 or 2 is safer for deep BAMs",
                file=sys.stderr,
            )
        from concurrent.futures import ProcessPoolExecutor

        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for result in pool.map(_pairs_for_chrom, payloads):
                absorb(result)
    else:
        for payload in payloads:
            absorb(_pairs_for_chrom(payload))

    def dump(table: dict[tuple[int, int], Counter[str]]) -> list[dict[str, Any]]:
        rows = []
        for (dist, steps), counts in sorted(table.items()):
            rows.append(
                {
                    "distance_bp": dist,
                    "steps": steps,
                    "cis": counts["cis"],
                    "trans": counts["trans"],
                    "ambiguous": counts["ambiguous"],
                    "insufficient": counts["insufficient"],
                }
            )
        return rows

    # A quality gate that rejects every read is indistinguishable, in the
    # per-pair verdicts alone, from a genome with no coverage: both leave
    # the per-site read dict empty, so every pair scores cis == trans == 0
    # and _classify returns "insufficient". Measured on SRR9073720 (PacBio
    # CLR, FDAARGOS_656), whose SRA submission stores the placeholder
    # quality '!' for every one of 624,936,310 bases: at -Q 10 mpileup
    # returned mean depth 0.00 over 200 heterozygous sites while the BAM
    # itself was healthy (86.4% mapped), and the run emitted 2,321,798
    # "insufficient" pairs and not one of any other verdict, with nothing
    # to say that anything had been filtered. Report the condition instead
    # of letting a wholly rejected input read as thin coverage.
    verdict_totals: Counter[str] = Counter()
    for counts in genomewide.values():
        verdict_totals.update(counts)
    pairs_total = sum(verdict_totals.values())
    resolved = verdict_totals["cis"] + verdict_totals["trans"]
    # "insufficient" means cis + trans < min_reads; "ambiguous" means the
    # tally did reach min_reads but no allele held min_majority. Zero
    # ambiguous alongside zero resolved therefore says no pair anywhere
    # reached min_reads reads -- a systemic failure, not the thin-coverage
    # tail, which leaves some pairs ambiguous wherever reads do arrive.
    starved = (
        pairs_total > 0
        and resolved == 0
        and verdict_totals["ambiguous"] == 0
    )
    coverage_check: dict[str, Any] = {
        "pairs_total": pairs_total,
        "pairs_resolved": resolved,
        "pairs_ambiguous": verdict_totals["ambiguous"],
        "pairs_insufficient": verdict_totals["insufficient"],
        "no_pair_reached_min_reads": starved,
    }
    if starved:
        causes = [
            "no read in the BAM overlapped a heterozygous site",
            (
                f"every read was filtered by -q {min_map_qual} "
                "(mapping quality)"
            ),
        ]
        if min_base_qual > 0:
            causes.insert(
                0,
                f"every base was filtered by -Q {min_base_qual}: some "
                "submissions, PacBio CLR especially, store the "
                "placeholder quality '!' (Q0) for every base, which no "
                "positive -Q can pass",
            )
        message = (
            f"no pair reached min_reads={min_reads} anywhere in "
            f"{pairs_total:,} observations: every pair scored "
            "insufficient and none ambiguous, so reads did not reach the "
            "tally at all. This is not thin coverage. Candidate causes: "
            + "; ".join(causes)
            + ". Check `samtools mpileup -Q 0` against the same sites "
            "before treating this measurement as a result."
        )
        coverage_check["candidate_causes"] = causes
        coverage_check["warning"] = message
        warnings.warn(message, RuntimeWarning, stacklevel=2)
        print(f"warning: {message}", file=sys.stderr)
    return {
        "bam": bam,
        "vcf": vcf,
        "ref": ref,
        "max_distance": max_distance,
        "max_steps": max_steps,
        "min_reads": min_reads,
        "min_majority": min_majority,
        "min_base_qual": min_base_qual,
        "min_map_qual": min_map_qual,
        "jobs": jobs,
        "no_baq": no_baq,
        "max_depth": max_depth,
        "n_het_sites": len(hets),
        "coverage_check": coverage_check,
        "genomewide": dump(genomewide),
        "same_gene_coding": dump(same_gene),
    }


@dataclass(frozen=True)
class TransPriorCalibration:
    """A trans prior measured on one isolate, ready to use.

    ``p_trans_adjacent`` is the headline figure and the one to compare
    against published values: the empirical trans share among confidently
    resolved pairs one heterozygous step apart, ``trans / (cis + trans)``.
    It is an observed ratio rather than a model prediction, which is what
    makes it comparable across isolates and pipelines.

    ``resolved_fraction`` is the honesty check and should be read first. It
    is the share of candidate pairs that were called at all, as opposed to
    counted ambiguous or insufficient. A low value means the BAM could not
    phase its own heterozygous sites, and then ``p_trans_adjacent`` is a
    ratio over whichever minority of pairs happened to resolve, not a
    property of the genome. Calibrating from such a run would substitute
    one unsuitable prior for another, so ``warnings`` says so explicitly
    rather than leaving the number to be read as sound.
    """

    p_trans_adjacent: float
    resolved_fraction: float
    n_resolved_pairs: int
    n_ambiguous_pairs: int
    n_insufficient_pairs: int
    n_het_sites: int
    best_model: str
    q_per_step: float | None
    subset: str
    warnings: tuple[str, ...]
    measurement: dict[str, Any]
    fit: dict[str, Any]

    def partner(self, het_probability: float, **kwargs: Any) -> Any:
        """Build a :class:`BufferingPartner` carrying this measured prior.

        Keyword arguments pass through, so phase, distance or step
        information can be supplied alongside the calibrated value.
        """
        from mycoamr.zygosity.buffering import BufferingPartner

        kwargs.setdefault("p_trans_given_het", self.p_trans_adjacent)
        return BufferingPartner(het_probability=het_probability, **kwargs)


#: Below this resolved share the measurement describes the BAM's phasing
#: ability rather than the genome's haplotype structure. Set from the
#: validated runs, where eight isolates resolved about 96% of
#: adjacent-site pairs and the weakest usable run resolved 0.73.
MIN_USABLE_RESOLVED_FRACTION = 0.5

#: Published adjacent-site values, for orientation in the warning text:
#: eight laboratory-adjacent isolates against one divergent clinical one.
REFERENCE_P_TRANS_ADJACENT = 0.042
REFERENCE_P_TRANS_ADJACENT_DIVERGENT = 0.272


def _count(value: object, field: str) -> int:
    """Narrow one of the fit's tallies to an int.

    ``fit_trans_switch_models`` is annotated ``dict[str, object]``, so its
    counts arrive untyped. Checking rather than casting means a change to
    that return shape surfaces here as a clear error instead of a
    ``TypeError`` several frames away.
    """
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"fit field {field!r} is not numeric: {value!r}")
    return int(value)



def calibrate_trans_prior(
    bam: str,
    vcf: str,
    ref: str,
    *,
    subset: str = "genomewide",
    **measure_kwargs: Any,
) -> TransPriorCalibration:
    """Measure and fit a trans prior from one isolate's own reads.

    ``subset`` selects which measured pairs to use. ``"genomewide"`` is the
    default and is the subset the published values were computed on.
    ``"same_gene_coding"`` restricts to pairs inside one coding gene, which
    is the subset buffering consumes, but it is frequently empty for
    long-read runs at large ``max_distance`` -- in the validated ONT runs it
    held no pairs at all -- so it is not a safe default.

    Remaining keyword arguments pass to :func:`measure_trans_pairs`.
    """
    measurement = measure_trans_pairs(bam, vcf, ref, **measure_kwargs)
    return calibration_from_measurement(measurement, subset=subset)


def calibration_from_measurement(
    measurement: Mapping[str, Any],
    *,
    subset: str = "genomewide",
) -> TransPriorCalibration:
    """Summarise and fit an existing measurement.

    Split from :func:`calibrate_trans_prior` so the whole summary-and-fit
    path can be exercised on a stored measurement, with no BAM and no
    ``samtools``. Every published measurement is a valid input, which is
    what lets the packaged figures be re-derived from the archived runs.
    """
    from mycoamr.benchmark.buffering_calibration import fit_trans_switch_models

    if subset not in ("genomewide", "same_gene_coding"):
        raise ValueError(
            f"subset must be 'genomewide' or 'same_gene_coding', got {subset!r}"
        )
    records = measurement.get(subset) or []
    if not records:
        other = "same_gene_coding" if subset == "genomewide" else "genomewide"
        raise ValueError(
            f"the {subset!r} subset holds no measured pairs, so there is "
            f"nothing to calibrate from. This is expected for "
            f"'same_gene_coding' on long-read runs; try subset={other!r}, "
            f"or raise max_distance."
        )

    adjacent = [r for r in records if r.get("steps") == 1]
    cis = sum(int(r["cis"]) for r in adjacent)
    trans = sum(int(r["trans"]) for r in adjacent)
    ambiguous = sum(int(r.get("ambiguous", 0)) for r in adjacent)
    insufficient = sum(int(r.get("insufficient", 0)) for r in adjacent)
    resolved = cis + trans
    if resolved == 0:
        raise ValueError(
            "no adjacent heterozygous pairs resolved to cis or trans, so no "
            "prior can be measured. The BAM may not span adjacent "
            "heterozygous sites; check max_distance and min_reads."
        )

    fit = fit_trans_switch_models(records)

    p_trans = trans / resolved
    considered = resolved + ambiguous + insufficient
    resolved_fraction = resolved / considered if considered else 0.0

    models = fit.get("models")
    if not isinstance(models, Mapping) or not models:
        raise TypeError(f"fit carried no models mapping: {models!r}")
    entries: dict[str, Mapping[str, Any]] = {
        str(name): entry
        for name, entry in models.items()
        if isinstance(entry, Mapping)
    }
    if not entries:
        raise TypeError("fit carried no usable model entries")
    # Lowest AIC wins. fit_trans_switch_models reports every model it fit
    # and leaves the choice to the caller, so making it here is part of
    # what this wrapper is for.
    best_name = min(entries, key=lambda name: _count(entries[name]["aic"], "aic"))
    best_entry = entries[best_name]
    # fit_trans_switch_models spreads a model's parameters flat into its
    # entry alongside loglik/aic, so q_per_step is a direct key and is
    # absent from the models that do not carry it.
    q = best_entry.get("q_per_step")
    # the flat model carries no switch rate, so None is the normal case
    q_per_step = (
        float(q)
        if isinstance(q, (int, float)) and not isinstance(q, bool)
        else None
    )

    warnings: list[str] = []
    if resolved_fraction < MIN_USABLE_RESOLVED_FRACTION:
        warnings.append(
            f"only {resolved_fraction:.1%} of adjacent pairs resolved "
            f"(validated runs reach about 96%); this measures the BAM's "
            f"phasing rather than the genome, and the prior should not be "
            f"used as calibrated"
        )
    if resolved < 100:
        warnings.append(
            f"only {resolved} resolved adjacent pairs; the ratio is noisy"
        )
    if p_trans > REFERENCE_P_TRANS_ADJACENT_DIVERGENT:
        warnings.append(
            f"p_trans_adjacent {p_trans:.3f} exceeds the divergent clinical "
            f"isolate's {REFERENCE_P_TRANS_ADJACENT_DIVERGENT}; check the "
            f"reference is the right one for this isolate"
        )

    return TransPriorCalibration(
        p_trans_adjacent=p_trans,
        resolved_fraction=resolved_fraction,
        n_resolved_pairs=_count(fit["n_resolved_pairs"], "n_resolved_pairs"),
        n_ambiguous_pairs=_count(fit["n_ambiguous_pairs"], "n_ambiguous_pairs"),
        n_insufficient_pairs=_count(fit["n_insufficient_pairs"], "n_insufficient_pairs"),
        n_het_sites=_count(measurement.get("n_het_sites", 0), "n_het_sites"),
        best_model=best_name,
        q_per_step=q_per_step,
        subset=subset,
        warnings=tuple(warnings),
        measurement=dict(measurement),
        fit=fit,
    )


__all__ = [
    "MIN_USABLE_RESOLVED_FRACTION",
    "REFERENCE_P_TRANS_ADJACENT",
    "REFERENCE_P_TRANS_ADJACENT_DIVERGENT",
    "TransPriorCalibration",
    "calibrate_trans_prior",
    "calibration_from_measurement",
    "measure_trans_pairs",
]
