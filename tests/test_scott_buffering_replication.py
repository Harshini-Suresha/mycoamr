"""Smoke test for the Scott per-variant replication example.

Loaded by path. Two synthetic serial cases over minimal VCFs exercise
the endpoint machinery (deltas, Spearman/CI/p plumbing, missing-isolate
reporting) and the ERG251 truth-case reporting without real cohort data.
"""

import gzip
import importlib.util
import json
from pathlib import Path

EXAMPLE = (
    Path(__file__).resolve().parent.parent
    / "examples"
    / "scott_buffering_replication.py"
)
PARITY = (
    Path(__file__).resolve().parent.parent
    / "r"
    / "mycoamr"
    / "inst"
    / "extdata"
    / "parity"
    / "parity.tsv"
)

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=200000>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)


def load_example():
    spec = importlib.util.spec_from_file_location(
        "scott_buffering_replication", EXAMPLE
    )
    assert spec is not None, EXAMPLE
    assert spec.loader is not None, EXAMPLE
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _vcf(path: Path, sites: str) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write(HEADER + sites)


def test_replication_end_to_end(tmp_path):
    module = load_example()
    results = tmp_path / "results"
    results.mkdir()
    # Case 1: het -> hom (unbuffered rises with SMG). Case 2: het -> het.
    site_het = (
        "chr1\t100\t.\tA\tT\t50\tPASS\t"
        "BCSQ=missense|ERG251|tx|protein_coding|-|145W>145*|100A>T\tGT:AD\t0/1:25,25\n"
    )
    site_hom = site_het.replace("0/1:25,25", "1/1:0,50")
    _vcf(results / "SRR111.csq.vcf.gz", site_het)
    _vcf(results / "SRR112.csq.vcf.gz", site_hom)
    _vcf(results / "SRR121.csq.vcf.gz", site_het)
    _vcf(results / "SRR122.csq.vcf.gz", site_het)
    _vcf(results / "SRR33436583.csq.vcf.gz", site_het)
    for run in ("SRR111", "SRR112", "SRR121", "SRR122", "SRR33436583"):
        (results / f"{run}.cov.bed").write_text("chr1\t0\t200000\n", encoding="utf-8")

    manifest = tmp_path / "manifest.tsv"
    header = "run_accession\tisolate_label\tcase\trelative_day\tmean_flc_smg\n"
    rows = (
        "SRR111\t1-1\t1\t1\t0.10\n"
        "SRR112\t1-2\t1\t2\t0.30\n"
        "SRR121\t2-1\t2\t1\t0.20\n"
        "SRR122\t2-2\t2\t2\t0.21\n"
        "SRR33436583\t120\t120\t1\t556\n"
    )
    manifest.write_text(header + rows, encoding="utf-8")

    outdir = tmp_path / "out"
    rc = module.main(
        [
            "--manifest", str(manifest),
            "--results", str(results),
            "--records", str(PARITY),
            "--outdir", str(outdir),
        ]
    )
    assert rc == 0
    report = json.loads(
        (outdir / "scott_buffering_replication.json").read_text(encoding="utf-8")
    )
    assert report["primary_expected_unbuffered_vs_delta_smg"]["n"] == 2
    assert report["missing_isolates"] == []
    truth = report["truth_case_isolate_120"]
    assert truth["found"] is True
    erg251_calls = truth["calls"]
    assert len(erg251_calls) == 1
    assert erg251_calls[0]["zygosity"] == "het"
    assert erg251_calls[0]["n_matched_records"] == 0
