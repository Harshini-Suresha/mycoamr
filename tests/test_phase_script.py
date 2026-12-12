"""Tests for the read-backed phasing example's VCF rewriting.

The example is not importable as part of the package -- it needs samtools and
is deliberately outside the library -- so it is loaded by path.
"""

import gzip
import importlib.util
from pathlib import Path

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "readbacked_phase.py"

VCF = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tISO\n"
    "chr1\t100\t.\tA\tT\t.\tPASS\t.\tGT:AD\t0/1:50,50\n"
    "chr1\t200\t.\tG\tC\t.\tPASS\t.\tGT:AD\t1/0:50,50\n"
    "chr1\t300\t.\tC\tT\t.\tPASS\t.\tGT:AD\t1/1:0,100\n"
)


def load_example():
    spec = importlib.util.spec_from_file_location("readbacked_phase", EXAMPLE)
    assert spec is not None, EXAMPLE
    assert spec.loader is not None, EXAMPLE
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_rewrites_gzipped_input(tmp_path):
    """The cohort VCFs are bgzipped; reading one as text crashed the rewrite."""
    vcf_in = tmp_path / "in.vcf.gz"
    with gzip.open(vcf_in, "wt", encoding="utf-8") as fh:
        fh.write(VCF)
    out = tmp_path / "out.vcf"
    hap = {("chr1", 100): 0, ("chr1", 200): 1}
    written = load_example().write_phased_vcf(vcf_in, out, hap)
    lines = out.read_text(encoding="utf-8").splitlines()
    assert written == 2
    assert lines[0] == "##fileformat=VCFv4.2"
    assert lines[1].startswith("#CHROM\tPOS")
    assert lines[2].split("\t")[9] == "1|0:50,50"
    assert lines[3].split("\t")[9] == "0|1:50,50"
    # A homozygous genotype is not rewritten even when its position is known.
    assert lines[4].split("\t")[9] == "1/1:0,100"


def test_plain_input_is_also_read(tmp_path):
    vcf_in = tmp_path / "in.vcf"
    vcf_in.write_text(VCF, encoding="utf-8")
    out = tmp_path / "out.vcf"
    written = load_example().write_phased_vcf(vcf_in, out, {("chr1", 100): 1})
    assert written == 1
    assert out.read_text(encoding="utf-8").splitlines()[2].split("\t")[9] == "0|1:50,50"
