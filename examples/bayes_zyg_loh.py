"""Probabilistic zygosity and LOH annotation for diploid fungal WGS.

For each site in one sample, computes:

- ``ZYG_PROB`` — ``P(AA),P(Aa),P(aa)`` from the site's read counts
  (``FORMAT/AD`` preferred, then ``AO``/``RO``, ``INFO/DP4``, then an
  ``AF``/``VAF`` fraction with ``DP``), using the beta-binomial posterior
  in :mod:`mycoamr.zygosity.posterior`. ``.`` when the site carries no
  usable counts: no evidence is reported as missing, never as a prior
  dressed up as a measurement. With ``--dosage`` the same field instead
  carries the extended posterior (``Number=R``; the header lists the
  biallelic state order): copy-number dosages (triploid 1/3, 2/3 by
  default), subclonal minor-population states, haploid states under
  ``--ploidy 1``, and the full per-allele posterior at multiallelic
  sites. Without ``--dosage`` a multiallelic site gets ``.`` — its alt
  depths are *not* summed into a fake biallelic site — and so does
  every site of a declared-haploid sample, because a diploid posterior
  has no meaning there.
- ``LOH_PROB`` — the per-window posterior from the coverage-aware LOH
  HMM (:func:`mycoamr.zygosity.scan_hmm`). ``.`` when the HMM refuses
  (too few windows, no usable heterozygosity, haploid, missing contig
  lengths): unassessed is not assessed-and-zero.

Coverage is *not* itself LOH evidence. Knowing a window was sequenced
is what lets the HMM tell a genuine absence of heterozygous sites from
a region no read mapped to; a window at >=80% coverage is merely
sequenced, not homozygous. The first version of this script reported
exactly that coverage fraction as ``LOH_PROB``, which the LOH scan's
documentation explains is the wrong quantity.

Usage
-----
    python examples/bayes_zyg_loh.py \\
        --vcf data/validation/orthogonal/SRR1544621/freebayes.vcf \\
        --coverage coverage.bed \\
        --out /tmp/annotated.vcf

``--coverage`` is optional (BED intervals known to be sequenced, a
``samtools depth -a`` file, or the 4-column ``chrom start end frac``
bed this script originally accepted — see ``--coverage-format``).
Without it the HMM still runs, with its caveat printed.

The input VCF is rewritten verbatim apart from the two INFO fields:
column order, IDs, QUAL, FILTER, FORMAT and every sample column are
preserved, so the output is a valid VCF that nothing downstream needs
to special-case. ``ZYG_PROB``/``LOH_PROB`` describe the
``--sample`` sample (default: the first) because INFO is site-level
while the posterior is per-sample.

Example posteriors (defaults, ``AD`` ref/alt): 50/50 -> Aa,
100/0 -> AA, 0/100 -> aa, each at 1.000 to three decimals. With
``--dosage`` the same sites spread over the wider state set (a 50/50
site is mostly 1/2 with the triploid neighbours taking their honest
share); a 900/100 site is ``subclonal_minor_alt``-leading where the
legacy field is confidently hom-ref, which is exactly the gap the
flag exists for.
"""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path
from typing import IO

from mycoamr.variants import load_coverage, merge_spans, read_vcf
from mycoamr.zygosity import (
    DEFAULT_CONCENTRATION,
    DEFAULT_ERROR_RATE,
    DEFAULT_WINDOW,
    dosage_states,
    posterior_from_counts,
    posterior_from_counts_extended,
    posterior_from_multiallelic_counts,
    scan_hmm,
)

#: Prior used by :func:`compute_zygosity_posterior`, kept in the dict
#: shape the original script exposed.
ZYG_PRIORS = {"AA": 0.6, "Aa": 0.3, "aa": 0.1}


def compute_zygosity_posterior(
    ad_ref: int,
    ad_alt: int,
    priors: dict[str, float] | None = None,
) -> dict[str, float]:
    """Posterior ``{"AA": ..., "Aa": ..., "aa": ...}`` given AD depths.

    Thin wrapper over :func:`mycoamr.zygosity.posterior_from_counts`
    kept so existing callers of this example keep working. Unlike the
    original implementation this is a genuine beta-binomial and is
    normalised in log space, so it stays finite at depths (500/500)
    where exponentiating log-likelihoods underflows every term to 0.
    """
    weights = priors if priors is not None else ZYG_PRIORS
    posterior = posterior_from_counts(
        ad_ref,
        ad_alt,
        priors=(weights["AA"], weights["Aa"], weights["aa"]),
    )
    return posterior.as_dict()


# ---------------------------------------------------------------------------
# VCF reading (raw pass-through: columns preserved, counts extracted)
# ---------------------------------------------------------------------------


def _open_text(path: Path) -> IO[str]:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")  # type: ignore[return-value]
    return path.open("r", encoding="utf-8")


def _open_write(path: Path) -> IO[str]:
    if path.suffix == ".gz":
        return gzip.open(path, "wt", encoding="utf-8")  # type: ignore[return-value]
    return path.open("w", encoding="utf-8")


def _to_int(value: str | None) -> int | None:
    if value is None or value in ("", "."):
        return None
    try:
        return int(float(value))
    except ValueError:
        return None


def _to_float(value: str | None) -> float | None:
    if value is None or value in ("", "."):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def parse_vcf(path: Path) -> tuple[list[str], list[str], list[dict]]:
    """Parse a VCF keeping every column verbatim for rewrite.

    The VCF column order is CHROM POS ID REF ALT QUAL FILTER INFO
    [FORMAT sample...]. An earlier version of this parser omitted ID,
    shifting REF/ALT/QUAL by one and breaking on any real file; the
    split below names all nine columns explicitly.

    Returns ``(meta_lines, samples, records)`` where each record holds
    its original ``fields`` plus the parsed pieces the annotation needs.
    BCF input is refused explicitly (see ``mycoamr.variants.read_vcf``).
    """
    if path.suffix == ".bcf" or path.name.endswith(".bcf.gz"):
        raise ValueError(
            f"BCF input is not supported ({path.name}); convert first: "
            f"bcftools view -Ov -o {path.with_suffix('.vcf')} {path}"
        )
    header_lines: list[str] = []
    samples: list[str] = []
    records: list[dict] = []

    with _open_text(path) as handle:
        for lineno, line in enumerate(handle, start=1):
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                header_lines.append(line)
                if line.startswith("#CHROM"):
                    samples = line.split("\t")[9:]
                continue
            fields = line.split("\t")
            if len(fields) < 8:
                raise ValueError(
                    f"{path}:{lineno}: expected at least 8 VCF columns, "
                    f"got {len(fields)}"
                )
            chrom, pos_s, _id, ref, alt, _qual, _filt, info = fields[:8]
            try:
                pos = int(pos_s)
            except ValueError:
                raise ValueError(
                    f"{path}:{lineno}: POS is not an integer: {pos_s!r}"
                ) from None
            fmt_keys = fields[8].split(":") if len(fields) > 8 else []
            sample_data: dict[str, dict[str, str]] = {}
            for i, name in enumerate(samples):
                values = fields[9 + i].split(":") if len(fields) > 9 + i else []
                sample_data[name] = dict(zip(fmt_keys, values, strict=False))
            records.append(
                {
                    "fields": fields,
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "info": info,
                    "samples": sample_data,
                }
            )
    return header_lines, samples, records


def _parse_info(raw: str) -> dict[str, str]:
    out: dict[str, str] = {}
    if raw in ("", "."):
        return out
    for item in raw.split(";"):
        if item:
            key, _, value = item.partition("=")
            out[key] = value
    return out


def _allele_counts_from_fields(
    fmt: dict[str, str], info: dict[str, str]
) -> tuple[int, ...] | None:
    """Exact per-allele read counts (ref first), or ``None``.

    The full vector is kept: alt alleles are *not* summed, because at a
    multiallelic site ``0/1/2`` and ``1/1/1`` sum to the same counts
    and are different genotypes. Exact counts before reconstructed
    ones: AD, then AO+RO (FreeBayes), then INFO/DP4 (biallelic only —
    it has no per-ALT split), then AF/VAF with DP (rounded back to
    counts per allele, which is approximate — this last resort is the
    only lossy source). A source that is present but unparsable
    (``AD=.,.``) is skipped, not read as zero depth.
    """
    ad = fmt.get("AD")
    if ad:
        parsed = [_to_int(part) for part in ad.split(",")]
        if len(parsed) >= 2 and None not in parsed and all(
            d is not None and d >= 0 for d in parsed
        ):
            return tuple(d for d in parsed if d is not None)

    ao, ro = fmt.get("AO"), fmt.get("RO")
    if ao is not None and ro is not None:
        alt_parts = [_to_int(part) for part in ao.split(",")]
        ref_depth = _to_int(ro)
        if (
            ref_depth is not None
            and ref_depth >= 0
            and alt_parts
            and None not in alt_parts
            and all(d is not None and d >= 0 for d in alt_parts)
        ):
            return (ref_depth, *[d for d in alt_parts if d is not None])

    dp4 = info.get("DP4")
    if dp4:
        parts = [_to_int(part) for part in dp4.split(",")]
        if len(parts) == 4 and None not in parts:
            depths = [d for d in parts if d is not None]
            return depths[0] + depths[1], depths[2] + depths[3]

    depth = _to_int(fmt.get("DP")) or _to_int(info.get("DP"))
    if depth is not None and depth > 0:
        for key in ("AF", "VAF"):
            raw = fmt.get(key)
            if not raw:
                continue
            fractions = [_to_float(part) for part in raw.split(",")]
            if None in fractions:
                continue
            fracs = [f for f in fractions if f is not None]
            if sum(fracs) <= 1.0:
                ref_depth = depth - sum(round(f * depth) for f in fracs)
                return (max(0, ref_depth), *[round(f * depth) for f in fracs])
    return None


def _counts_from_fields(
    fmt: dict[str, str], info: dict[str, str]
) -> tuple[int, int] | None:
    """(ref, summed-alt) counts — legacy two-count view of a site.

    Kept for callers of the original script shape. Summing the alt
    alleles is exactly what the dosage path refuses to do at a
    multiallelic site; prefer :func:`_allele_counts_from_fields`.
    """
    counts = _allele_counts_from_fields(fmt, info)
    if counts is None:
        return None
    return counts[0], sum(counts[1:])


# ---------------------------------------------------------------------------
# Coverage: covered regions for the HMM
# ---------------------------------------------------------------------------


def _covered_from_frac_bed(
    lines: list[str], min_fraction: float = 0.8
) -> dict[str, list[tuple[int, int]]]:
    """Covered regions from a ``chrom start end frac`` bed.

    Each row is a window with the fraction of its bases sequenced; only
    windows at or above ``min_fraction`` count as covered. This is the
    format the original script accepted. Standard BED (intervals, no
    fraction column) and ``samtools depth`` output go through
    :func:`mycoamr.variants.load_coverage` instead.
    """
    by_chrom: dict[str, list[tuple[int, int]]] = {}
    for line in lines:
        parts = line.strip().split()
        if len(parts) < 4 or line.lstrip().startswith(("#", "track", "browser")):
            continue
        frac = _to_float(parts[3])
        if frac is None or not 0.0 <= frac <= 1.0:
            continue
        start, end = _to_int(parts[1]), _to_int(parts[2])
        if start is None or end is None or end <= start or frac < min_fraction:
            continue
        by_chrom.setdefault(parts[0], []).append((start, end))
    return {chrom: merge_spans(spans) for chrom, spans in by_chrom.items()}


def parse_coverage_bed(path: Path, min_fraction: float = 0.8) -> dict[str, list[tuple[int, int]]]:
    """Covered regions from a 4-column frac-bed file at ``path``."""
    with _open_text(path) as handle:
        return _covered_from_frac_bed(handle.readlines(), min_fraction)


def _looks_like_frac_bed(lines: list[str]) -> bool:
    """Heuristic for ``--coverage-format auto``: a numeric 4th column in [0, 1]."""
    checked = 0
    for line in lines:
        stripped = line.strip()
        if not stripped or stripped.startswith(("#", "track", "browser")):
            continue
        parts = stripped.split()
        if len(parts) < 4:
            return False
        frac = _to_float(parts[3])
        if frac is None or not 0.0 <= frac <= 1.0:
            return False
        checked += 1
        if checked >= 200:
            return True
    return checked > 0


def _load_covered_regions(
    coverage_path: Path,
    coverage_format: str,
    window_size: int,
    contig_lengths: dict[str, int] | None,
) -> dict[str, list[tuple[int, int]]]:
    with _open_text(coverage_path) as handle:
        lines = handle.readlines()
    if coverage_format == "frac-bed" or (
        coverage_format == "auto" and _looks_like_frac_bed(lines)
    ):
        return _covered_from_frac_bed(lines)
    covered, _fmt = load_coverage(
        lines,
        fmt=coverage_format,
        window_size=window_size,
        contig_lengths=contig_lengths,
    )
    return covered


# ---------------------------------------------------------------------------
# Annotation
# ---------------------------------------------------------------------------


def _annotate_info(raw: str, zyg_str: str, loh_str: str) -> str:
    """INFO with ZYG_PROB/LOH_PROB set, everything else preserved in order."""
    pairs: list[tuple[str, str | None]] = []
    if raw not in ("", "."):
        for item in raw.split(";"):
            if not item:
                continue
            key, sep, value = item.partition("=")
            pairs.append((key, value if sep else None))
    replacements = {"ZYG_PROB": zyg_str, "LOH_PROB": loh_str}
    seen: set[str] = set()
    out: list[str] = []
    for info_key, info_value in pairs:
        if info_key in replacements:
            out.append(f"{info_key}={replacements[info_key]}")
            seen.add(info_key)
        elif info_value is None:
            out.append(info_key)
        else:
            out.append(f"{info_key}={info_value}")
    for new_key in ("ZYG_PROB", "LOH_PROB"):
        if new_key not in seen:
            out.append(f"{new_key}={replacements[new_key]}")
    return ";".join(out)


def run(
    vcf_path: Path,
    out_path: Path,
    *,
    coverage_path: Path | None = None,
    coverage_format: str = "auto",
    sample: str | None = None,
    species: str = "Candida albicans",
    ploidy: int = 2,
    loh_window: int = DEFAULT_WINDOW,
    error_rate: float = DEFAULT_ERROR_RATE,
    concentration: float = DEFAULT_CONCENTRATION,
    dosage: bool = False,
    copy_numbers: tuple[int, ...] | None = None,
    include_subclonal: bool = True,
) -> dict:
    """Annotate ``vcf_path`` and write ``out_path``; return summary counts.

    ``dosage=True`` switches ``ZYG_PROB`` to the extended posterior
    (copy-number dosages + subclonal states; multiallelic sites scored
    on their full count vector). ``copy_numbers`` defaults to ``(1,)``
    for a haploid sample and ``(2, 3)`` otherwise. Without ``dosage``
    the legacy three-state field is emitted for biallelic sites only:
    multiallelic sites and haploid samples get ``.`` rather than a
    summed-alt or diploid fiction.
    """
    if loh_window <= 0:
        raise ValueError(f"loh_window must be a positive integer, got {loh_window}")
    if ploidy not in (1, 2):
        raise ValueError(f"ploidy must be 1 or 2, got {ploidy}")
    effective_copy_numbers = copy_numbers or ((1,) if ploidy == 1 else (2, 3))
    dosage_labels: tuple[str, ...] = ()
    if dosage:
        # Build once up front: validates copy numbers before any work,
        # and gives the header its biallelic state order.
        dosage_labels = tuple(
            s.label
            for s in dosage_states(
                effective_copy_numbers,
                include_subclonal=include_subclonal,
                error_rate=error_rate,
            )
        )
    header_lines, samples, records = parse_vcf(vcf_path)
    if not samples:
        raise ValueError(
            "VCF has no sample columns; ZYG_PROB is per-sample and needs "
            "FORMAT read counts, so a sites-only VCF cannot be annotated"
        )
    if sample is not None and sample not in samples:
        raise ValueError(
            f"sample {sample!r} not in {vcf_path.name}; present: {samples}"
        )
    sample_name = sample or samples[0]

    # Library parse for the genome-wide LOH scan (tolerates every AF
    # source uniformly); the raw parse above keeps columns verbatim.
    variants, read_report = read_vcf(vcf_path, sample=sample_name)
    covered_regions = None
    if coverage_path is not None:
        covered_regions = _load_covered_regions(
            coverage_path,
            coverage_format,
            loh_window,
            read_report.contig_lengths or None,
        )
    loh_report = scan_hmm(
        variants,
        species,
        contig_lengths=read_report.contig_lengths or None,
        ploidy=ploidy,
        window_size=loh_window,
        covered_regions=covered_regions,
    )

    chrom_line = next(
        (line for line in header_lines if line.startswith("#CHROM")), None
    )
    meta_lines = [line for line in header_lines if not line.startswith("#CHROM")]
    if dosage:
        zyg_def = (
            '##INFO=<ID=ZYG_PROB,Number=R,Type=Float,Description="Extended '
            "posterior over dosage/subclonal states for sample "
            f'{sample_name} from read counts, in order '
            f'{",".join(dosage_labels)} at biallelic sites (multiallelic '
            'sites: per-allele copy compositions); . when no counts">'
        )
    else:
        zyg_def = (
            '##INFO=<ID=ZYG_PROB,Number=3,Type=Float,Description="Posterior '
            "probabilities for zygosity P(hom_ref),P(het),P(hom_alt) for sample "
            f'{sample_name} from read counts; . when no counts, at a '
            'multiallelic site, or for a haploid sample">'
        )
    info_defs = [
        zyg_def,
        (
            '##INFO=<ID=LOH_PROB,Number=1,Type=Float,Description="Posterior '
            "probability from the coverage-aware LOH HMM that this position is "
            'in an LOH tract; . when LOH could not be assessed">'
        ),
    ]
    declared = {
        line.split("ID=")[1].split(",")[0]
        for line in meta_lines
        if line.startswith("##INFO=<ID=")
    }
    out_header = meta_lines + [
        definition
        for definition in info_defs
        if definition.split("ID=")[1].split(",")[0] not in declared
    ]
    if chrom_line is not None:
        out_header.append(chrom_line)

    zyg_sums = [0.0, 0.0, 0.0]
    sites_with_counts = 0
    multiallelic_sites = 0
    dosage_map_counts: dict[str, int] = {}
    loh_sum = 0.0
    loh_assessed = 0
    out_lines: list[str] = []

    for record in records:
        alt = record["alt"]
        if "," in alt:
            multiallelic_sites += 1
        fmt = record["samples"].get(sample_name, {})
        info = _parse_info(record["info"])
        counts_vec = None
        if alt not in ("", "."):
            counts_vec = _allele_counts_from_fields(fmt, info)
        if counts_vec is None or sum(counts_vec) == 0:
            zyg_str = "."
        elif dosage:
            if len(counts_vec) == 2:
                posterior = posterior_from_counts_extended(
                    counts_vec[0],
                    counts_vec[1],
                    copy_numbers=effective_copy_numbers,
                    include_subclonal=include_subclonal,
                    error_rate=error_rate,
                    concentration=concentration,
                )
            else:
                posterior = posterior_from_multiallelic_counts(
                    counts_vec,
                    copy_numbers=effective_copy_numbers,
                    error_rate=error_rate,
                    concentration=concentration,
                )
            zyg_str = ",".join(f"{value:.3f}" for value in posterior.probabilities)
            label = posterior.most_likely_label
            dosage_map_counts[label] = dosage_map_counts.get(label, 0) + 1
            sites_with_counts += 1
        elif len(counts_vec) > 2 or ploidy == 1:
            # No summing alt alleles into a biallelic fiction, and no
            # diploid posterior for a haploid sample. Missing is the
            # honest value; --dosage computes the real thing.
            zyg_str = "."
        else:
            posterior = posterior_from_counts(
                counts_vec[0],
                counts_vec[1],
                error_rate=error_rate,
                concentration=concentration,
            )
            components = posterior.as_tuple()
            zyg_str = ",".join(f"{value:.3f}" for value in components)
            for i, value in enumerate(components):
                zyg_sums[i] += value
            sites_with_counts += 1

        loh_prob = loh_report.loh_probability(record["chrom"], record["pos"])
        loh_str = "." if loh_prob is None else f"{loh_prob:.3f}"
        if loh_prob is not None:
            loh_sum += loh_prob
            loh_assessed += 1

        fields = list(record["fields"])
        fields[7] = _annotate_info(record["info"], zyg_str, loh_str)
        out_lines.append("\t".join(fields))

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with _open_write(out_path) as handle:
        for line in out_header:
            handle.write(line + "\n")
        for line in out_lines:
            handle.write(line + "\n")

    summary = {
        "sample": sample_name,
        "sites": len(records),
        "sites_with_counts": sites_with_counts,
        "multiallelic_sites": multiallelic_sites,
        "dosage": dosage,
        "copy_numbers": effective_copy_numbers,
        "dosage_map_counts": dosage_map_counts,
        "mean_zyg_prob": (
            tuple(total / sites_with_counts for total in zyg_sums)
            if sites_with_counts and not dosage
            else None
        ),
        "loh_assessed_sites": loh_assessed,
        "mean_loh_prob": (loh_sum / loh_assessed) if loh_assessed else None,
        "loh_report": loh_report,
        "out": out_path,
    }
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, type=Path, help="Input VCF (may be .gz)")
    parser.add_argument(
        "--coverage",
        type=Path,
        default=None,
        help=(
            "Coverage input for the LOH HMM: BED intervals known to be "
            "sequenced, 'samtools depth -a' output, or a 4-column "
            "chrom/start/end/frac bed. Optional; without it a zero-count "
            "window may be unsequenced rather than LOH (the report says so)."
        ),
    )
    parser.add_argument(
        "--coverage-format",
        choices=("auto", "bed", "depth", "frac-bed"),
        default="auto",
        help="coverage format (default: detect)",
    )
    parser.add_argument("--out", required=True, type=Path, help="Output VCF path")
    parser.add_argument(
        "--sample",
        default=None,
        help="sample column to annotate (default: the first)",
    )
    parser.add_argument(
        "--species",
        default="Candida albicans",
        help="species label for the LOH report (default: Candida albicans)",
    )
    parser.add_argument(
        "--ploidy", type=int, choices=(1, 2), default=2, help="declared ploidy"
    )
    parser.add_argument(
        "--dosage",
        action="store_true",
        help=(
            "extended ZYG_PROB: copy-number dosage states (default "
            "2 and 3 copies; 1 copy for a haploid sample), subclonal "
            "minor-population states, and full per-allele posteriors "
            "at multiallelic sites instead of summed alt depths"
        ),
    )
    parser.add_argument(
        "--copy-numbers",
        default=None,
        help=(
            "comma-separated candidate copy numbers for --dosage "
            "(e.g. '2,3' or '1' for haploid); default derives from "
            "--ploidy"
        ),
    )
    parser.add_argument(
        "--no-subclonal",
        action="store_true",
        help="with --dosage, drop the subclonal minor-population states",
    )
    parser.add_argument(
        "--loh-window",
        type=int,
        default=DEFAULT_WINDOW,
        help=f"LOH HMM window size in bases (default: {DEFAULT_WINDOW})",
    )
    parser.add_argument(
        "--error-rate",
        type=float,
        default=DEFAULT_ERROR_RATE,
        help=f"alt fraction expected at a hom site (default: {DEFAULT_ERROR_RATE})",
    )
    parser.add_argument(
        "--concentration",
        type=float,
        default=DEFAULT_CONCENTRATION,
        help=(
            "beta-binomial concentration; smaller allows more allelic "
            f"bias (default: {DEFAULT_CONCENTRATION})"
        ),
    )
    args = parser.parse_args(argv)

    copy_numbers = None
    if args.copy_numbers is not None:
        try:
            copy_numbers = tuple(int(part) for part in args.copy_numbers.split(","))
        except ValueError:
            parser.error(f"--copy-numbers must be comma-separated ints, got {args.copy_numbers!r}")

    try:
        summary = run(
            args.vcf,
            args.out,
            coverage_path=args.coverage,
            coverage_format=args.coverage_format,
            sample=args.sample,
            species=args.species,
            ploidy=args.ploidy,
            loh_window=args.loh_window,
            error_rate=args.error_rate,
            concentration=args.concentration,
            dosage=args.dosage,
            copy_numbers=copy_numbers,
            include_subclonal=not args.no_subclonal,
        )
    except (OSError, ValueError, KeyError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    print("=== Bayes Zyg/LOH Summary ===")
    print(f"Sample: {summary['sample']}")
    print(f"Sites processed: {summary['sites']}")
    print(
        f"Sites with read counts: {summary['sites_with_counts']} "
        f"(ZYG_PROB=. for the rest)"
    )
    if summary["multiallelic_sites"]:
        if summary["dosage"]:
            print(
                f"Multiallelic sites (full per-allele posterior): "
                f"{summary['multiallelic_sites']}"
            )
        else:
            print(
                f"Multiallelic sites (alt depths NOT summed; "
                f"ZYG_PROB=. — use --dosage): "
                f"{summary['multiallelic_sites']}"
            )
    if args.ploidy == 1 and not args.dosage:
        print(
            "ZYG_PROB=. everywhere: a diploid posterior does not apply "
            "to a haploid sample (use --dosage)"
        )
    if summary["dosage"]:
        counts = summary["dosage_map_counts"]
        if counts:
            top = ", ".join(
                f"{label} x{n}" for label, n in sorted(counts.items(), key=lambda kv: -kv[1])
            )
            print(f"Dosage MAP states (copy numbers {summary['copy_numbers']}): {top}")
        else:
            print("Dosage MAP states: n/a (no site had read counts)")
    mean_zyg = summary["mean_zyg_prob"]
    if mean_zyg is None:
        if not summary["dosage"]:
            print("Mean ZYG_PROB (AA,Aa,aa): n/a (no site had a legacy posterior)")
    else:
        print(
            "Mean ZYG_PROB (AA,Aa,aa): "
            f"{mean_zyg[0]:.3f}, {mean_zyg[1]:.3f}, {mean_zyg[2]:.3f}"
        )
    print(f"LOH: {summary['loh_report'].summary}")
    mean_loh = summary["mean_loh_prob"]
    if mean_loh is None:
        print("Mean LOH_PROB: n/a (LOH not assessed at any site)")
    else:
        print(f"Mean LOH_PROB: {mean_loh:.3f} over {summary['loh_assessed_sites']} site(s)")
    print(f"Output written to {summary['out']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
