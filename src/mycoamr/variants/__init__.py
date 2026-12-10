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
from mycoamr.variants.vcf import (
    AFSource,
    ReadReport,
    Variant,
    extract_allele_fraction,
    iter_vcf,
    read_vcf,
    zygosity_from_genotype,
)

__all__ = [
    "AA3_TO_AA1",
    "AFSource",
    "Consequence",
    "ReadReport",
    "Variant",
    "extract_allele_fraction",
    "iter_vcf",
    "parse_ann",
    "parse_bcsq",
    "parse_bcsq_amino_acid",
    "parse_csq",
    "parse_hgvs_protein",
    "read_vcf",
    "zygosity_from_genotype",
]
