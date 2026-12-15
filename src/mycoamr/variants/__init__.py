"""Reading called variants.

The central problem is that allele fraction — which zygosity calling needs —
is not in a fixed VCF field, and one field that looks right (``INFO/AF``) is
usually a population frequency rather than this sample's fraction. See
:mod:`mycoamr.variants.vcf`.
"""

from mycoamr.variants.consequence import (
    AA3_TO_AA1,
    Consequence,
    parse_ann,
    parse_bcsq,
    parse_bcsq_amino_acid,
    parse_csq,
    parse_hgvs_protein,
)
from mycoamr.variants.coverage import (
    DEFAULT_MIN_DEPTH,
    DEFAULT_MIN_FRACTION,
    detect_format,
    from_bed,
    from_depth,
    iter_uncovered,
    load_coverage,
    merge_spans,
    total_covered,
)
from mycoamr.variants.vcf import (
    AFSource,
    ReadReport,
    Variant,
    extract_allele_fraction,
    extract_read_counts,
    iter_vcf,
    read_vcf,
    zygosity_from_genotype,
)

__all__ = [
    "AA3_TO_AA1",
    "DEFAULT_MIN_DEPTH",
    "DEFAULT_MIN_FRACTION",
    "AFSource",
    "Consequence",
    "ReadReport",
    "Variant",
    "detect_format",
    "extract_allele_fraction",
    "extract_read_counts",
    "from_bed",
    "from_depth",
    "iter_uncovered",
    "iter_vcf",
    "load_coverage",
    "merge_spans",
    "parse_ann",
    "parse_bcsq",
    "parse_bcsq_amino_acid",
    "parse_csq",
    "parse_hgvs_protein",
    "read_vcf",
    "total_covered",
    "zygosity_from_genotype",
]
