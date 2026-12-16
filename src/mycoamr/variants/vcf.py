"""VCF reading, with allele fraction traced to its source.

Zygosity calling in a diploid needs allele fraction, and **no VCF field
reliably holds it**. Different callers put it in different places:

===================== ========================================================
caller                where the alt fraction lives
===================== ========================================================
GATK HaplotypeCaller  ``FORMAT/AD`` — allelic depths; fraction is derived
FreeBayes             ``FORMAT/AO`` and ``FORMAT/RO``, or ``FORMAT/AF``
bcftools / samtools   ``FORMAT/AD``, older files ``INFO/DP4``
DeepVariant           ``FORMAT/VAF``
Mutect2               ``FORMAT/AF``
===================== ========================================================

**The trap is ``INFO/AF``.** In many VCFs that is the *population* allele
frequency — from gnomAD or a cohort — not this sample's alt fraction. They are
different quantities that happen to share a name and a 0–1 range. Reading it
as a sample fraction produces zygosity calls that look plausible and are
meaningless. This module therefore never uses ``INFO/AF`` unless explicitly
asked, and records which field every number came from.

Deliberately a pure-Python parser: no pysam on the default path, so
installation needs no compiler. BCF input is supported through the
optional ``bcf`` extra (``pip install mycoamr[bcf]``): pysam converts
BCF to text VCF in a temporary file and this parser reads that, so BCF
and VCF inputs go through identical interpretation code.
"""

from __future__ import annotations

import gzip
import os
import re
import tempfile
from collections.abc import Iterator
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import IO

from mycoamr.model import Zygosity
from mycoamr.variants.consequence import (
    Consequence,
    parse_ann,
    parse_bcsq,
    parse_csq,
)
from mycoamr.zygosity.thresholds import DEFAULT, ZygosityThresholds


class AFSource(str, Enum):
    """Where an allele fraction came from.

    Carried on every variant so a reported zygosity can always be traced to
    the number behind it, and to the field behind that.
    """

    FORMAT_AF = "FORMAT/AF"
    FORMAT_VAF = "FORMAT/VAF"
    FORMAT_AD = "FORMAT/AD"
    FORMAT_AO_RO = "FORMAT/AO+RO"
    INFO_DP4 = "INFO/DP4"
    INFO_AF = "INFO/AF"
    GENOTYPE_ONLY = "GT"
    UNAVAILABLE = "unavailable"

    @property
    def is_measured(self) -> bool:
        """True when the fraction came from read counts rather than a genotype.

        A fraction inferred from ``GT`` alone is not a measurement: a ``0/1``
        call becomes 0.5 by definition, which tells you what the caller
        decided, not what the reads showed.
        """
        return self not in (
            AFSource.GENOTYPE_ONLY,
            AFSource.UNAVAILABLE,
            AFSource.INFO_AF,
        )


@dataclass(frozen=True)
class Variant:
    """One ALT allele at one site in one sample."""

    chrom: str
    pos: int
    ref: str
    alt: str
    genotype: str | None
    allele_fraction: float | None
    af_source: AFSource
    depth: int | None = None
    quality: float | None = None
    filter_: str | None = None
    consequences: tuple[Consequence, ...] = ()
    thresholds: ZygosityThresholds = DEFAULT
    #: Actual read counts for this ALT allele, retained at parse time.
    #: ``ref_depth`` is the reference-supporting count and ``alt_depth``
    #: the count supporting *this* ALT (other ALT alleles at a
    #: multiallelic site are excluded, so ``ref_depth + alt_depth`` can
    #: be less than ``depth``). Both are ``None`` when the VCF carried
    #: no usable counts (e.g. a bare ``FORMAT/AF``); deriving them later
    #: from ``round(allele_fraction * depth)`` is lossy.
    ref_depth: int | None = None
    alt_depth: int | None = None
    #: Where ``ref_depth``/``alt_depth`` came from, by the same
    #: vocabulary as :attr:`af_source`. ``UNAVAILABLE`` when no counts
    #: were parsed (or a caller supplied counts without recording a
    #: source).
    counts_source: AFSource = AFSource.UNAVAILABLE

    def __post_init__(self) -> None:
        if (self.ref_depth is None) != (self.alt_depth is None):
            raise ValueError(
                "ref_depth and alt_depth must be supplied together, "
                f"got ref_depth={self.ref_depth!r}, alt_depth={self.alt_depth!r}"
            )
        for name, value in (
            ("ref_depth", self.ref_depth),
            ("alt_depth", self.alt_depth),
        ):
            if value is None:
                continue
            if isinstance(value, bool) or not isinstance(value, int):
                raise ValueError(f"{name} must be an int, got {value!r}")
            if value < 0:
                raise ValueError(f"{name} must be non-negative, got {value}")
        if isinstance(self.counts_source, str) and not isinstance(
            self.counts_source, AFSource
        ):
            try:
                object.__setattr__(self, "counts_source", AFSource(self.counts_source))
            except ValueError:
                raise ValueError(
                    f"unknown counts_source: {self.counts_source!r}"
                ) from None

    @property
    def read_counts(self) -> tuple[int, int] | None:
        """``(ref_depth, alt_depth)`` as actually parsed, or ``None``.

        ``(0, 0)`` is a real (if uninformative) parse of e.g. ``AD=0,0``
        and is returned as such; callers computing a posterior should
        treat a zero total as no evidence, not as the prior.
        """
        if self.ref_depth is None or self.alt_depth is None:
            return None
        return (self.ref_depth, self.alt_depth)

    @property
    def zygosity(self) -> Zygosity:
        """Zygosity from allele fraction, falling back to the genotype.

        Allele fraction is preferred because it is a measurement; the genotype
        is the caller's conclusion, which in a diploid may have been reached
        under haploid assumptions.
        """
        if self.allele_fraction is not None and self.af_source.is_measured:
            return self.thresholds.classify(self.allele_fraction)
        return zygosity_from_genotype(self.genotype)

    @property
    def is_possible_minor_population(self) -> bool:
        """True for a fraction too low to call het but too high to dismiss."""
        if not self.af_source.is_measured:
            return False
        return self.thresholds.is_possible_minor_population(self.allele_fraction)

    @property
    def passed_filters(self) -> bool:
        return self.filter_ in (None, "", ".", "PASS")

    def substitutions(self) -> tuple[Consequence, ...]:
        """Consequences that name a protein substitution."""
        return tuple(c for c in self.consequences if c.substitution is not None)


@dataclass
class ReadReport:
    """What a VCF read produced, and what it could not.

    Counts rather than silence: a reader that drops a third of its input while
    reporting success is the failure mode this package exists to avoid.
    """

    path: str
    sample: str | None = None
    sites: int = 0
    variants: int = 0
    multiallelic_sites: int = 0
    filtered_out: int = 0
    af_sources: dict[str, int] = field(default_factory=dict)
    no_af: int = 0
    annotated: int = 0
    contig_lengths: dict[str, int] = field(default_factory=dict)
    with_read_counts: int = 0
    read_count_sources: dict[str, int] = field(default_factory=dict)

    @property
    def counts_coverage(self) -> float:
        """Fraction of variants with actual parsed read counts."""
        if self.variants == 0:
            return 0.0
        return self.with_read_counts / self.variants

    @property
    def af_coverage(self) -> float:
        """Fraction of variants with a usable measured allele fraction."""
        if self.variants == 0:
            return 0.0
        return 1.0 - (self.no_af / self.variants)


def zygosity_from_genotype(gt: str | None) -> Zygosity:
    """Classify a VCF ``GT`` string.

    A haploid call (``1``) yields ``UNKNOWN``, not ``HOMOZYGOUS_ALT``. This is
    the central point of the package: a single allele reported for a diploid
    organism means the caller collapsed the genotype, and the true zygosity is
    not recoverable from it. Asserting homozygosity there would manufacture
    the certainty other tools silently claim.
    """
    if not gt or gt in (".", "./.", ".|."):
        return Zygosity.UNKNOWN

    alleles = re.split(r"[/|]", gt)
    if any(a == "." for a in alleles):
        return Zygosity.UNKNOWN
    if len(alleles) == 1:
        return Zygosity.UNKNOWN
    if len(set(alleles)) > 1:
        return Zygosity.HETEROZYGOUS
    return Zygosity.HOMOZYGOUS_REF if alleles[0] == "0" else Zygosity.HOMOZYGOUS_ALT


def _to_float(value: str | None) -> float | None:
    if value is None or value in ("", "."):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def _to_int(value: str | None) -> int | None:
    if value is None or value in ("", "."):
        return None
    try:
        return int(float(value))
    except ValueError:
        return None


def extract_allele_fraction(
    fmt: dict[str, str],
    info: dict[str, str],
    alt_index: int,
    allow_info_af: bool = False,
) -> tuple[float | None, AFSource]:
    """Find this sample's alt allele fraction, and say where it came from.

    Args:
        fmt: the sample's FORMAT fields.
        info: the site's INFO fields.
        alt_index: 0-based index of the ALT allele in question.
        allow_info_af: permit ``INFO/AF`` as a last resort. Off by default
            because in most VCFs it is a population frequency, not a sample
            fraction.

    Returns:
        ``(fraction, source)``. The fraction is ``None`` when nothing usable
        is present, with source ``UNAVAILABLE`` — never a default of 0.5.
    """

    def nth(raw: str | None, n: int) -> str | None:
        if raw is None:
            return None
        parts = raw.split(",")
        return parts[n] if n < len(parts) else None

    # Explicit per-sample fractions, most trustworthy first.
    for key, source in (
        ("VAF", AFSource.FORMAT_VAF),
        ("AF", AFSource.FORMAT_AF),
    ):
        value = _to_float(nth(fmt.get(key), alt_index))
        if value is not None and 0.0 <= value <= 1.0:
            return value, source

    # GATK and bcftools: derive from allelic depths.
    ad = fmt.get("AD")
    if ad:
        parsed = [_to_int(d) for d in ad.split(",")]
        # Narrow to int before arithmetic: a single unparsable depth makes
        # the whole AD field untrustworthy, so drop it rather than guess.
        if len(parsed) > alt_index + 1 and None not in parsed:
            depths = [d for d in parsed if d is not None]
            total = sum(depths)
            if total > 0:
                return depths[alt_index + 1] / total, AFSource.FORMAT_AD

    # FreeBayes: alt and ref observation counts.
    ao, ro = fmt.get("AO"), fmt.get("RO")
    if ao is not None and ro is not None:
        alt_obs = _to_int(nth(ao, alt_index))
        ref_obs = _to_int(ro)
        if alt_obs is not None and ref_obs is not None:
            total = alt_obs + ref_obs
            if total > 0:
                return alt_obs / total, AFSource.FORMAT_AO_RO

    # Older samtools/bcftools: INFO/DP4 = ref_fwd,ref_rev,alt_fwd,alt_rev.
    dp4 = info.get("DP4")
    if dp4:
        parts = [_to_int(p) for p in dp4.split(",")]
        if len(parts) == 4 and all(p is not None for p in parts):
            ref_n = parts[0] + parts[1]  # type: ignore[operator]
            alt_n = parts[2] + parts[3]  # type: ignore[operator]
            if ref_n + alt_n > 0:
                return alt_n / (ref_n + alt_n), AFSource.INFO_DP4

    if allow_info_af:
        value = _to_float(nth(info.get("AF"), alt_index))
        if value is not None and 0.0 <= value <= 1.0:
            return value, AFSource.INFO_AF

    return None, AFSource.UNAVAILABLE


def extract_read_counts(
    fmt: dict[str, str],
    info: dict[str, str],
    alt_index: int,
) -> tuple[int | None, int | None, AFSource]:
    """Actual ``(ref, alt)`` read counts for one ALT allele, and their source.

    Exact counts before anything reconstructed, in the same field
    preference the example annotator uses: ``FORMAT/AD``, then
    ``FORMAT/AO`` + ``FORMAT/RO``, then ``INFO/DP4``. A bare fraction
    (``FORMAT/AF``/``VAF``) carries no counts and yields
    ``(None, None, UNAVAILABLE)`` — reconstructing counts from
    ``round(AF * DP)`` is left to callers who choose the lossy
    fallback, never done silently here.

    For a multiallelic site the alt count is the one for *this* ALT
    allele (``AD[alt_index + 1]`` / ``AO[alt_index]``); other ALT
    alleles' reads are excluded rather than summed, because each
    :class:`Variant` is one ALT allele. ``DP4`` has no per-allele
    split, so its alt count is the site total, as in
    :func:`extract_allele_fraction`. A field that is present but
    unparsable (``AD=.,.``) or negative is skipped, not read as zero.
    """
    def nth(raw: str | None, n: int) -> str | None:
        if raw is None:
            return None
        parts = raw.split(",")
        return parts[n] if n < len(parts) else None

    ad = fmt.get("AD")
    if ad:
        parsed = [_to_int(d) for d in ad.split(",")]
        if (
            len(parsed) > alt_index + 1
            and None not in parsed
            and all(d is not None and d >= 0 for d in parsed)
        ):
            depths = [d for d in parsed if d is not None]
            return depths[0], depths[alt_index + 1], AFSource.FORMAT_AD

    ao, ro = fmt.get("AO"), fmt.get("RO")
    if ao is not None and ro is not None:
        alt_obs = _to_int(nth(ao, alt_index))
        ref_obs = _to_int(ro)
        if (
            alt_obs is not None
            and ref_obs is not None
            and alt_obs >= 0
            and ref_obs >= 0
        ):
            return ref_obs, alt_obs, AFSource.FORMAT_AO_RO

    dp4 = info.get("DP4")
    if dp4:
        parts = [_to_int(p) for p in dp4.split(",")]
        if len(parts) == 4 and all(p is not None and p >= 0 for p in parts):
            depths = [p for p in parts if p is not None]
            return depths[0] + depths[1], depths[2] + depths[3], AFSource.INFO_DP4

    return None, None, AFSource.UNAVAILABLE


def _parse_info(raw: str) -> dict[str, str]:
    out: dict[str, str] = {}
    if raw in ("", "."):
        return out
    for item in raw.split(";"):
        if not item:
            continue
        key, _, value = item.partition("=")
        out[key] = value
    return out


def _open(path: Path) -> IO[str]:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")  # type: ignore[return-value]
    return path.open("r", encoding="utf-8")


#: ``##contig=<ID=chr1,length=12345>``. Needed by LOH scanning, which must
#: enumerate windows that contain no variants at all -- those are exactly
#: what a loss-of-heterozygosity tract looks like in a VCF.
_CONTIG = re.compile(r"ID=([^,>]+).*?length=(\d+)")

_CSQ_FORMAT = re.compile(r'Format:\s*([^">]+)')


def _convert_bcf(path: Path) -> Path:
    """Convert a BCF file to a temporary text VCF via pysam.

    The text parser then applies identical interpretation to BCF and
    VCF inputs, which is what makes their results comparable by
    construction rather than by a second implementation.
    """
    try:
        import pysam
    except ImportError as exc:
        raise ImportError(
            "BCF input requires the optional pysam dependency: "
            "pip install 'mycoamr[bcf]' — or convert first: "
            f"bcftools view -Ov -o {path.with_suffix('.vcf')} {path}"
        ) from exc
    fd, tmp_name = tempfile.mkstemp(suffix=".vcf")
    os.close(fd)
    tmp = Path(tmp_name)
    try:
        with (
            pysam.VariantFile(str(path)) as source,
            pysam.VariantFile(str(tmp), "w", header=source.header) as dest,
        ):
            for record in source:
                dest.write(record)
    except Exception:
        tmp.unlink(missing_ok=True)
        raise
    return tmp


def read_vcf(
    path: Path | str,
    sample: str | None = None,
    thresholds: ZygosityThresholds = DEFAULT,
    pass_only: bool = False,
    allow_info_af: bool = False,
) -> tuple[list[Variant], ReadReport]:
    """Read a VCF into variants, one per ALT allele per site.

    Args:
        path: a ``.vcf``, ``.vcf.gz`` or ``.bcf`` file. BCF goes through
            the optional pysam extra (see the module docstring); without
            pysam installed a ``.bcf`` path raises ``ImportError`` with
            the install and ``bcftools view`` alternatives rather than
            being misread as text.
        sample: which sample column to read. Defaults to the first, and raises
            if the name is not present rather than silently reading another.
        thresholds: zygosity windows to attach to each variant.
        pass_only: drop variants that failed filters, and count them.
        allow_info_af: see :func:`extract_allele_fraction`.

    Returns:
        ``(variants, report)``.
    """
    path = Path(path)
    if path.suffix == ".bcf" or path.name.endswith(".bcf.gz"):
        tmp = _convert_bcf(path)
        try:
            bcf_variants, report = read_vcf(
                tmp,
                sample=sample,
                thresholds=thresholds,
                pass_only=pass_only,
                allow_info_af=allow_info_af,
            )
        finally:
            tmp.unlink(missing_ok=True)
        report.path = str(path)
        return bcf_variants, report
    report = ReadReport(path=str(path), sample=sample)
    variants: list[Variant] = []
    csq_fields: tuple[str, ...] = ()
    sample_names: list[str] = []
    sample_index: int | None = None

    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue

            if line.startswith("##"):
                if line.startswith("##contig="):
                    m = _CONTIG.search(line)
                    if m is not None:
                        report.contig_lengths[m.group(1)] = int(m.group(2))
                if "ID=CSQ" in line:
                    m = _CSQ_FORMAT.search(line)
                    if m is not None:
                        csq_fields = tuple(
                            f.strip() for f in m.group(1).split("|")
                        )
                continue

            if line.startswith("#CHROM"):
                cols = line.split("\t")
                sample_names = cols[9:] if len(cols) > 9 else []
                if not sample_names:
                    sample_index = None
                elif sample is None:
                    sample_index = 0
                    report.sample = sample_names[0]
                elif sample in sample_names:
                    sample_index = sample_names.index(sample)
                else:
                    raise KeyError(
                        f"sample {sample!r} not in {path.name}; "
                        f"present: {sample_names}"
                    )
                continue

            cols = line.split("\t")
            if len(cols) < 8:
                continue

            report.sites += 1
            chrom, pos_s, _id, ref, alt_s, qual_s, filt, info_s = cols[:8]
            alts = alt_s.split(",")
            if len(alts) > 1:
                report.multiallelic_sites += 1

            info = _parse_info(info_s)

            consequences: tuple[Consequence, ...] = ()
            if "ANN" in info:
                consequences = parse_ann(info["ANN"])
            elif "CSQ" in info and csq_fields:
                consequences = parse_csq(info["CSQ"], csq_fields)
            elif "BCSQ" in info:
                consequences = parse_bcsq(info["BCSQ"])

            fmt: dict[str, str] = {}
            if sample_index is not None and len(cols) > 9 + sample_index:
                keys = cols[8].split(":")
                values = cols[9 + sample_index].split(":")
                # strict=False: the VCF spec lets a sample omit trailing FORMAT
                    # fields, so a short value list is valid.
                fmt = dict(zip(keys, values, strict=False))

            for i, alt in enumerate(alts):
                af, source = extract_allele_fraction(
                    fmt, info, i, allow_info_af=allow_info_af
                )
                gt = fmt.get("GT")
                if af is None and gt is not None:
                    source = AFSource.GENOTYPE_ONLY

                ref_depth, alt_depth, counts_source = extract_read_counts(
                    fmt, info, i
                )

                variant = Variant(
                    chrom=chrom,
                    pos=int(pos_s),
                    ref=ref,
                    alt=alt,
                    genotype=gt,
                    allele_fraction=af,
                    af_source=source,
                    depth=_to_int(fmt.get("DP")) or _to_int(info.get("DP")),
                    quality=_to_float(qual_s),
                    filter_=filt,
                    consequences=consequences,
                    thresholds=thresholds,
                    ref_depth=ref_depth,
                    alt_depth=alt_depth,
                    counts_source=counts_source,
                )

                if pass_only and not variant.passed_filters:
                    report.filtered_out += 1
                    continue

                report.variants += 1
                report.af_sources[source.value] = (
                    report.af_sources.get(source.value, 0) + 1
                )
                if ref_depth is not None:
                    report.with_read_counts += 1
                    report.read_count_sources[counts_source.value] = (
                        report.read_count_sources.get(counts_source.value, 0) + 1
                    )
                if not source.is_measured:
                    report.no_af += 1
                if consequences:
                    report.annotated += 1
                variants.append(variant)

    return variants, report


def iter_vcf(
    path: Path | str,
    sample: str | None = None,
    thresholds: ZygosityThresholds = DEFAULT,
    pass_only: bool = False,
    allow_info_af: bool = False,
) -> Iterator[Variant]:
    """Stream variants from a VCF, for files too large to hold in memory."""
    variants, _ = read_vcf(
        path,
        sample=sample,
        thresholds=thresholds,
        pass_only=pass_only,
        allow_info_af=allow_info_af,
    )
    yield from variants
