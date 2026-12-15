"""Tests for ``examples/bayes_zyg_loh.py``.

The example is not importable as part of the package, so it is loaded
by path, following ``test_phase_script.py``. The cases here are the
ones the first version failed: it unpacked VCF columns without ID
(so REF/ALT/QUAL shifted by one), crashed in the LOH function on any
input, rewrote sites as ``REF/ALT`` in a single column with no
``#CHROM`` line or FORMAT, and crashed printing its summary. Each
test pins one of those down.
"""

import gzip
import importlib.util
from pathlib import Path

import pytest

EXAMPLE = (
    Path(__file__).resolve().parent.parent / "examples" / "bayes_zyg_loh.py"
)

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=100000>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)

SITES = (
    # Balanced: heterozygous. Kept ID and a flag-only INFO field to prove
    # both survive the rewrite verbatim.
    "chr1\t100\trs1\tA\tT\t50\tPASS\tFLAGX;DP=100\tGT:AD\t0/1:50,50\n"
    "chr1\t200\t.\tA\tT\t50\tPASS\t.\tGT:AD\t0/0:100,0\n"
    "chr1\t300\t.\tA\tT\t50\tPASS\t.\tGT:AD\t1/1:0,100\n"
    # Deep balanced counts: the underflow regression case.
    "chr1\t400\t.\tA\tT\t50\tPASS\t.\tGT:AD\t0/1:500,500\n"
    # No counts at all: GT only, then AD present but missing.
    "chr1\t500\t.\tA\tT\t50\tPASS\t.\tGT\t0/1\n"
    "chr1\t600\t.\tA\tT\t50\tPASS\t.\tGT:AD\t0/1:.,.\n"
)


def load_example():
    spec = importlib.util.spec_from_file_location("bayes_zyg_loh", EXAMPLE)
    assert spec is not None, EXAMPLE
    assert spec.loader is not None, EXAMPLE
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _write_vcf(tmp_path, body=SITES, name="in.vcf"):
    path = tmp_path / name
    path.write_text(HEADER + body, encoding="utf-8")
    return path


def _records(path):
    return [
        line.split("\t")
        for line in path.read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    ]


def _info_value(record, key):
    for pair in record[7].split(";"):
        if pair.startswith(key + "="):
            return pair[len(key) + 1 :]
    return None


def test_compute_zygosity_posterior_wrapper(tmp_path):
    module = load_example()
    posterior = module.compute_zygosity_posterior(50, 50)
    assert set(posterior) == {"AA", "Aa", "aa"}
    assert sum(posterior.values()) == pytest.approx(1.0)
    assert posterior["Aa"] > 0.99


def test_canonical_sites(tmp_path):
    module = load_example()
    out = tmp_path / "out.vcf"
    assert module.main(["--vcf", str(_write_vcf(tmp_path)), "--out", str(out)]) == 0

    records = _records(out)
    assert _info_value(records[0], "ZYG_PROB") == "0.000,1.000,0.000"
    assert _info_value(records[1], "ZYG_PROB") == "1.000,0.000,0.000"
    assert _info_value(records[2], "ZYG_PROB") == "0.000,0.000,1.000"
    assert _info_value(records[3], "ZYG_PROB") == "0.000,1.000,0.000"


def test_output_is_a_valid_vcf_with_columns_preserved(tmp_path):
    module = load_example()
    out = tmp_path / "out.vcf"
    assert module.main(["--vcf", str(_write_vcf(tmp_path)), "--out", str(out)]) == 0

    text = out.read_text(encoding="utf-8")
    assert "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1" in text
    assert '##INFO=<ID=ZYG_PROB,Number=3,Type=Float' in text
    assert '##INFO=<ID=LOH_PROB,Number=1,Type=Float' in text

    records = _records(out)
    assert records[0][:7] == ["chr1", "100", "rs1", "A", "T", "50", "PASS"]
    assert records[0][8] == "GT:AD"
    assert records[0][9] == "0/1:50,50"
    # Existing INFO, including a flag-only field, preserved in order.
    assert records[0][7].startswith("FLAGX;DP=100;ZYG_PROB=")
    assert all(len(record) == 10 for record in records)


def test_sites_without_counts_get_missing_not_a_prior(tmp_path):
    module = load_example()
    out = tmp_path / "out.vcf"
    assert module.main(["--vcf", str(_write_vcf(tmp_path)), "--out", str(out)]) == 0
    records = _records(out)
    assert _info_value(records[4], "ZYG_PROB") == "."
    assert _info_value(records[5], "ZYG_PROB") == "."


def test_toy_vcf_has_unassessed_loh_not_zero_loh(tmp_path, capsys):
    # A 100 kb / handful-of-sites VCF cannot support an HMM. The honest
    # output is '.' everywhere plus the refusal in the summary, not 0.000.
    module = load_example()
    out = tmp_path / "out.vcf"
    assert module.main(["--vcf", str(_write_vcf(tmp_path)), "--out", str(out)]) == 0
    assert all(_info_value(r, "LOH_PROB") == "." for r in _records(out))
    assert "not assessed" in capsys.readouterr().out


def test_rerunning_on_annotated_vcf_does_not_duplicate(tmp_path):
    module = load_example()
    first = tmp_path / "first.vcf"
    second = tmp_path / "second.vcf"
    vcf = str(_write_vcf(tmp_path))
    assert module.main(["--vcf", vcf, "--out", str(first)]) == 0
    assert module.main(["--vcf", str(first), "--out", str(second)]) == 0

    text = second.read_text(encoding="utf-8")
    assert text.count("##INFO=<ID=ZYG_PROB") == 1
    assert text.count("##INFO=<ID=LOH_PROB") == 1
    record = _records(second)[0]
    assert record[7].count("ZYG_PROB=") == 1
    assert record[7].count("LOH_PROB=") == 1


def test_empty_vcf_summary_does_not_crash(tmp_path, capsys):
    module = load_example()
    out = tmp_path / "out.vcf"
    empty = _write_vcf(tmp_path, body="")
    assert module.main(["--vcf", str(empty), "--out", str(out)]) == 0
    assert "n/a" in capsys.readouterr().out
    assert _records(out) == []


def test_sites_only_vcf_is_refused(tmp_path, capsys):
    module = load_example()
    sites_only = tmp_path / "sites.vcf"
    sites_only.write_text(
        HEADER.replace("\tFORMAT\tS1", "") + "chr1\t100\t.\tA\tT\t50\tPASS\t.\n",
        encoding="utf-8",
    )
    rc = module.main(
        ["--vcf", str(sites_only), "--out", str(tmp_path / "out.vcf")]
    )
    assert rc == 2
    assert "no sample columns" in capsys.readouterr().err


def test_unknown_sample_is_refused(tmp_path, capsys):
    module = load_example()
    rc = module.main(
        [
            "--vcf", str(_write_vcf(tmp_path)),
            "--out", str(tmp_path / "out.vcf"),
            "--sample", "NOPE",
        ]
    )
    assert rc == 2
    assert "NOPE" in capsys.readouterr().err


def test_short_line_is_refused_not_dropped(tmp_path, capsys):
    module = load_example()
    bad = _write_vcf(tmp_path, body="chr1\t100\t.\tA\n")
    rc = module.main(["--vcf", str(bad), "--out", str(tmp_path / "out.vcf")])
    assert rc == 2
    assert "at least 8 VCF columns" in capsys.readouterr().err


def test_gzipped_input_and_output(tmp_path):
    module = load_example()
    vcf_gz = tmp_path / "in.vcf.gz"
    with gzip.open(vcf_gz, "wt", encoding="utf-8") as handle:
        handle.write(HEADER + SITES)
    out_gz = tmp_path / "out.vcf.gz"
    assert module.main(["--vcf", str(vcf_gz), "--out", str(out_gz)]) == 0
    with gzip.open(out_gz, "rt", encoding="utf-8") as handle:
        records = [
            line.rstrip("\n").split("\t")
            for line in handle
            if not line.startswith("#")
        ]
    assert _info_value(records[0], "ZYG_PROB") == "0.000,1.000,0.000"


def test_ao_ro_and_multiallelic_counts(tmp_path):
    module = load_example()
    body = (
        "chr1\t100\t.\tA\tT\t50\tPASS\t.\tGT:AO:RO\t0/1:40:40\n"
        "chr1\t200\t.\tA\tT,G\t50\tPASS\t.\tGT:AD\t0/1:34,33,33\n"
    )
    out = tmp_path / "out.vcf"
    assert module.main(["--vcf", str(_write_vcf(tmp_path, body=body)), "--out", str(out)]) == 0
    records = _records(out)
    assert _info_value(records[0], "ZYG_PROB") == "0.000,1.000,0.000"
    # Multiallelic alt depths are NOT summed into a biallelic het: the
    # legacy field is missing there. --dosage (below) scores the site.
    assert _info_value(records[1], "ZYG_PROB") == "."


def test_dosage_mode_multiallelic_site_gets_full_vector_posterior(tmp_path, capsys):
    module = load_example()
    body = "chr1\t200\t.\tA\tT,G\t50\tPASS\t.\tGT:AD\t0/1:34,33,33\n"
    out = tmp_path / "out.vcf"
    rc = module.main(
        ["--vcf", str(_write_vcf(tmp_path, body=body)), "--out", str(out), "--dosage"]
    )
    assert rc == 0
    text = out.read_text(encoding="utf-8")
    assert "##INFO=<ID=ZYG_PROB,Number=R" in text
    values = [float(v) for v in _info_value(_records(out)[0], "ZYG_PROB").split(",")]
    assert sum(values) == pytest.approx(1.0, abs=0.01)
    # Equal thirds is exactly the triploid 1/1/1 composition, so with
    # copy numbers (2, 3) that state leads — a genotype the summed-alt
    # legacy field would have called a confident diploid het.
    assert "1/1/1 x1" in capsys.readouterr().out

    # Diploid-only: no single composition can claim the site — 1/1/0
    # and 1/0/1 tie, so the leading mass is split.
    diploid_out = tmp_path / "diploid.vcf"
    rc = module.main(
        [
            "--vcf", str(_write_vcf(tmp_path, body=body)),
            "--out", str(diploid_out), "--dosage", "--copy-numbers", "2",
        ]
    )
    assert rc == 0
    values = [
        float(v) for v in _info_value(_records(diploid_out)[0], "ZYG_PROB").split(",")
    ]
    assert sum(values) == pytest.approx(1.0, abs=0.01)
    assert max(values) < 0.6
    assert "full per-allele posterior" in capsys.readouterr().out


def test_dosage_mode_triploid_and_subclonal_sites(tmp_path):
    module = load_example()
    body = (
        "chr1\t100\t.\tA\tT\t50\tPASS\t.\tGT:AD\t0/1:670,330\n"
        "chr1\t200\t.\tA\tT\t50\tPASS\t.\tGT:AD\t0/1:900,100\n"
    )
    out = tmp_path / "out.vcf"
    rc = module.main(
        ["--vcf", str(_write_vcf(tmp_path, body=body)), "--out", str(out), "--dosage"]
    )
    assert rc == 0
    records = _records(out)
    triploid = [float(v) for v in _info_value(records[0], "ZYG_PROB").split(",")]
    minor = [float(v) for v in _info_value(records[1], "ZYG_PROB").split(",")]
    # Biallelic dosage order: hom_ref, subclonal_minor_alt, 1/3, 1/2,
    # 2/3, subclonal_minor_ref, hom_alt.
    assert len(triploid) == len(minor) == 7
    assert triploid.index(max(triploid)) == 2  # 1/3 dosage leads
    assert minor.index(max(minor)) == 1  # subclonal minor-alt leads


def test_haploid_sample_gets_no_legacy_posterior_but_dosage_works(tmp_path):
    module = load_example()
    body = "chr1\t100\t.\tA\tT\t50\tPASS\t.\tGT:AD\t1:50,50\n"
    legacy_out = tmp_path / "legacy.vcf"
    rc = module.main(
        [
            "--vcf", str(_write_vcf(tmp_path, body=body)),
            "--out", str(legacy_out), "--ploidy", "1",
        ]
    )
    assert rc == 0
    assert _info_value(_records(legacy_out)[0], "ZYG_PROB") == "."

    dosage_out = tmp_path / "dosage.vcf"
    rc = module.main(
        [
            "--vcf", str(_write_vcf(tmp_path, body=body)),
            "--out", str(dosage_out), "--ploidy", "1", "--dosage",
        ]
    )
    assert rc == 0
    values = [float(v) for v in _info_value(_records(dosage_out)[0], "ZYG_PROB").split(",")]
    # Haploid states only: hom_ref, subclonal_minor_alt,
    # subclonal_minor_ref, hom_alt — no het state exists to claim a
    # balanced site, so the two subclonal states split it.
    assert len(values) == 4
    assert values[1] == pytest.approx(values[2], abs=0.01)
    assert max(values) == pytest.approx(values[1])


def test_frac_bed_coverage_parsing(tmp_path):
    module = load_example()
    bed = tmp_path / "cov.bed"
    bed.write_text(
        "chr1\t0\t10000\t0.95\n"
        "chr1\t10000\t20000\t0.50\n"
        "chr1\t20000\t30000\t0.90\n",
        encoding="utf-8",
    )
    # The 0.50 window is sequenced too little to count as covered.
    assert module.parse_coverage_bed(bed) == {"chr1": [(0, 10000), (20000, 30000)]}


def _genome_wide_vcf(tmp_path):
    """200 kb contig, 1 kb HMM windows, one 30 kb LOH tract at 50-80 kb."""
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=200000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
    ]
    for start in range(0, 200_000, 1000):
        if 50_000 <= start < 80_000:
            lines.append(
                f"chr1\t{start + 100}\t.\tA\tT\t50\tPASS\t.\tGT:AD\t1/1:0,50"
            )
        else:
            for i in range(6):
                lines.append(
                    f"chr1\t{start + i * 150 + 1}\t.\tA\tT\t50\tPASS\t.\t"
                    "GT:AD\t0/1:25,25"
                )
    vcf = tmp_path / "genome.vcf"
    vcf.write_text("\n".join(lines) + "\n", encoding="utf-8")
    coverage = tmp_path / "cov.bed"
    coverage.write_text("chr1\t0\t200000\t0.95\n", encoding="utf-8")
    return vcf, coverage


def test_genome_wide_loh_probability(tmp_path):
    module = load_example()
    vcf, coverage = _genome_wide_vcf(tmp_path)
    out = tmp_path / "out.vcf"
    rc = module.main(
        [
            "--vcf", str(vcf),
            "--coverage", str(coverage),
            "--out", str(out),
            "--loh-window", "1000",
        ]
    )
    assert rc == 0
    by_pos = {int(r[1]): r for r in _records(out)}
    # Inside the tract the HMM posterior is near 1; outside, near 0.
    assert float(_info_value(by_pos[60_100], "LOH_PROB")) > 0.8
    assert float(_info_value(by_pos[199_001], "LOH_PROB")) < 0.2
    # The hom-alt call inside the tract is homozygous *because* of LOH.
    assert _info_value(by_pos[60_100], "ZYG_PROB") == "0.000,0.000,1.000"

