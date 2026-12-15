"""Smoke test for the missed-calls benchmark example.

Loaded by path (examples are not importable as part of the package).
Four minimal isolates exercise the GT-vs-posterior counting and the
ERG251/panel grouping without needing real cohort data.
"""

import gzip
import importlib.util
import json
from pathlib import Path

EXAMPLE = (
    Path(__file__).resolve().parent.parent
    / "examples"
    / "missed_calls_benchmark.py"
)

VCF = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=NC_032092.1,length=1000000>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    # ERG251 het pair in one gene (buffering partners), plus a hom-alt.
    "NC_032092.1\t100\t.\tA\tT\t50\tPASS\tBCSQ=missense|ERG251|tx|protein_coding|-|10A>10T|100A>T\tGT:AD\t0/1:25,25\n"
    "NC_032092.1\t200\t.\tA\tT\t50\tPASS\tBCSQ=missense|ERG251|tx|protein_coding|-|20A>20T|200A>T\tGT:AD\t0/1:25,25\n"
    "NC_032092.1\t250\t.\tA\tT\t50\tPASS\tBCSQ=missense|ERG251|tx|protein_coding|-|30A>30T|250A>T\tGT:AD\t0/1:25,25\n"
    "NC_032092.1\t300\t.\tA\tT\t50\tPASS\t.\tGT:AD\t1/1:0,50\n"
)


def load_example():
    spec = importlib.util.spec_from_file_location("missed_calls_benchmark", EXAMPLE)
    assert spec is not None, EXAMPLE
    assert spec.loader is not None, EXAMPLE
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_benchmark_end_to_end(tmp_path):
    module = load_example()
    batch = tmp_path / "batch"
    batch.mkdir()
    for name in ("SRR1542425", "SRR1544598", "SRR1544616", "SRR1544621"):
        with gzip.open(batch / f"{name}.csq.vcf.gz", "wt", encoding="utf-8") as fh:
            fh.write(VCF)
        (batch / f"{name}.cov.bed").write_text(
            "NC_032092.1\t0\t1000000\n", encoding="utf-8"
        )
    outdir = tmp_path / "out"
    rc = module.main(
        [
            "--batch-dir", str(batch),
            "--fungar", str(tmp_path / "missing.json"),
            "--outdir", str(outdir),
        ]
    )
    assert rc == 0
    report = json.loads(
        (outdir / "missed_calls_benchmark.json").read_text(encoding="utf-8")
    )
    totals = report["totals"]
    assert totals["n_measured"] == 16
    assert totals["gt_vs_map_disagreements"] == 0
    # Each ERG251 het has an unresolved same-gene partner at the 0.5
    # prior: P(no WT) = 0.5 * P(partner het) ~= 0.5 -> candidates.
    assert totals["invisible_unbuffered_candidates"] >= 4
    assert (outdir / "missed_calls_benchmark.md").exists()
