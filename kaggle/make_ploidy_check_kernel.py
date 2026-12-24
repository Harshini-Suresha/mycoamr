"""Build the kernel that tests whether CHN1's trans excess is aneuploidy.

CHN1 (SAMN17317142) returns a trans fraction of 0.272 among adjacent
heterozygous pairs that ONT resolves confidently, against 0.038-0.044 across
seven other isolates. Its ambiguous and insufficient verdicts barely move, so
collapsed paralogues are excluded; the excess is in confident trans calls. The
reading on the table is that its two haplotypes are substantially divergent,
each carrying private variants.

Aneuploidy is the unexcluded alternative. A third copy of a chromosome creates
sites where two copies carry one allele and one carries another, which a diploid
caller reports as heterozygous and a phaser can place in apparently opposite
configurations without any haplotype divergence at all. The two explanations
make different, non-overlapping predictions about allele balance:

    trisomy      allele balance clusters near 0.33 and 0.67, and read depth on
                 the affected chromosome runs about 1.5x the genome median
    divergence   allele balance clusters near 0.50 and depth is flat

This kernel measures both, per chromosome, from the FORMAT/AD field the phase
pipeline already emits. It runs the identical Illumina alignment and calling
path as the phase replication so the numbers are comparable, and it runs on a
CONTROL isolate as well as CHN1, because an allele-balance spread means nothing
without knowing what this pipeline produces on a genome known to behave.

ONT is not downloaded: this test needs only the Illumina reads, and CHN1's ONT
run is the 5 GB file whose transfer has already failed once.

    python kaggle/make_ploidy_check_kernel.py chn1
    python kaggle/make_ploidy_check_kernel.py control
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

USERNAME = "harshinisuresha"

# CHN1 and a control drawn from the seven that plateau. SAMN53807991 is chosen
# as the control because its ONT depth (61.7x) sits mid-range among them and its
# step-1 unresolved fraction (0.0422) is near their median, so it is an ordinary
# member of that group rather than its best or worst case.
SAMPLES = {
    "chn1": ("SAMN17317142", "SRR13441295"),
    "control": ("SAMN53807991", "SRR36382393"),
}

# Pre-committed before the data exist, so the verdict is not chosen afterwards.
# A chromosome is called aneuploid if BOTH its allele balance sits away from the
# diploid expectation AND its depth is raised; either alone is not enough, since
# allele balance alone moves under allelic dropout and depth alone moves under
# copy-number variation in subchromosomal segments.
AB_DIPLOID_LO, AB_DIPLOID_HI = 0.45, 0.55
AB_TRISOMY_LO, AB_TRISOMY_HI = 0.28, 0.40
DEPTH_RATIO_ANEUPLOID = 1.30

SCRIPT_TAIL = r'''
print("=== 5. MEASURE: allele balance and depth per chromosome ===", flush=True)
import collections, statistics

AB_DIPLOID_LO, AB_DIPLOID_HI = __AB_DIPLOID__
AB_TRISOMY_LO, AB_TRISOMY_HI = __AB_TRISOMY__
DEPTH_RATIO_ANEUPLOID = __DEPTH_RATIO__

# allele balance at every het site, from the AD field the calling step emitted
raw = sh(f"{CR} bcftools query -f '%CHROM\\t[%AD]\\t[%DP]\\n' {WORK}/het.vcf.gz",
         timeout=3600)
per_chrom = collections.defaultdict(list)
for line in raw.splitlines():
    parts = line.split("\t")
    if len(parts) < 3:
        continue
    chrom, ad, dp = parts[0], parts[1], parts[2]
    bits = ad.split(",")
    if len(bits) < 2:
        continue
    try:
        ref_n, alt_n = int(bits[0]), int(bits[1])
        depth = int(dp)
    except ValueError:
        continue
    tot = ref_n + alt_n
    if tot < 10:
        continue
    per_chrom[chrom].append((alt_n / tot, depth))

# per-chromosome median depth over ALL positions, not just het sites, so the
# depth ratio is not itself a function of where het sites happen to fall
cov = sh(f"{CR} samtools depth -a -Q 20 {WORK}/ill.bam "
         f"| awk '{{s[$1]+=$3; n[$1]++}} END {{for (c in s) print c, s[c]/n[c]}}'",
         timeout=7200)
mean_depth = {}
for line in cov.splitlines():
    bits = line.split()
    if len(bits) == 2:
        try:
            mean_depth[bits[0]] = float(bits[1])
        except ValueError:
            pass
genome_median = statistics.median(mean_depth.values()) if mean_depth else 0.0

rows = {}
for chrom, vals in sorted(per_chrom.items()):
    if len(vals) < 200:
        continue
    abs_ = sorted(v[0] for v in vals)
    med = statistics.median(abs_)
    dep = mean_depth.get(chrom, 0.0)
    ratio = (dep / genome_median) if genome_median else None
    looks_trisomic = (
        (AB_TRISOMY_LO <= med <= AB_TRISOMY_HI
         or AB_TRISOMY_LO <= 1 - med <= AB_TRISOMY_HI)
        and ratio is not None and ratio >= DEPTH_RATIO_ANEUPLOID)
    rows[chrom] = {
        "het_sites": len(vals),
        "median_allele_balance": round(med, 4),
        "allele_balance_iqr": [round(abs_[len(abs_) // 4], 4),
                               round(abs_[3 * len(abs_) // 4], 4)],
        "mean_depth": round(dep, 1),
        "depth_ratio_to_genome_median": round(ratio, 3) if ratio else None,
        "diploid_band": AB_DIPLOID_LO <= med <= AB_DIPLOID_HI,
        "looks_trisomic": looks_trisomic,
    }
    print(f"  {chrom:14} n={len(vals):>7}  AB={med:.4f} "
          f"[{rows[chrom]['allele_balance_iqr'][0]:.3f},"
          f"{rows[chrom]['allele_balance_iqr'][1]:.3f}]  "
          f"depth={dep:>7.1f} ratio={rows[chrom]['depth_ratio_to_genome_median']}"
          f"{'  <-- TRISOMIC' if looks_trisomic else ''}", flush=True)

aneuploid = sorted(c for c, r in rows.items() if r["looks_trisomic"])
off_band = sorted(c for c, r in rows.items() if not r["diploid_band"])

print("=== 6. verdict ===", flush=True)
if aneuploid:
    verdict = (f"ANEUPLOIDY DETECTED on {aneuploid}: allele balance away from "
               f"0.5 together with raised depth. The trans excess may be a copy-"
               f"number artifact rather than haplotype divergence.")
elif off_band:
    verdict = (f"EQUIVOCAL: {off_band} sit outside the diploid allele-balance "
               f"band but without raised depth, so aneuploidy is not supported "
               f"and is not excluded either.")
else:
    verdict = ("NO ANEUPLOIDY: every chromosome sits in the diploid allele-"
               "balance band with flat depth, so the trans excess is not "
               "explained by a third chromosome copy.")
print(" ", verdict, flush=True)

result = {
    "sample": SAMPLE, "illumina_run": ILLUMINA,
    "design": ("allele balance and depth per chromosome from the same Illumina "
               "calling path the phase replication uses; trisomy predicts "
               "AB near 0.33/0.67 with raised depth, haplotype divergence "
               "predicts AB near 0.50 with flat depth"),
    "thresholds": {"diploid_band": [AB_DIPLOID_LO, AB_DIPLOID_HI],
                   "trisomy_band": [AB_TRISOMY_LO, AB_TRISOMY_HI],
                   "depth_ratio": DEPTH_RATIO_ANEUPLOID,
                   "pre_committed": True},
    "genome_median_depth": round(genome_median, 1),
    "per_chromosome": rows,
    "aneuploid_chromosomes": aneuploid,
    "outside_diploid_band": off_band,
    "verdict": verdict,
}
out = pathlib.Path("/kaggle/working") / f"ploidy_check_{SAMPLE}.json"
out.write_text(json.dumps(result, indent=1))
print("  wrote", out, flush=True)
'''


def build(key: str) -> pathlib.Path:
    sample, illumina = SAMPLES[key]
    src = pathlib.Path("kaggle/make_ont_phase_replication_kernel.py").read_text()
    m = re.search(r"SCRIPT = r'''(.*?)'''", src, re.S)
    if not m:
        raise SystemExit("could not locate SCRIPT in the phase kernel")
    script = m.group(1)
    cut = script.find('print("=== 5. ONT alignment ===')
    if cut == -1:
        raise SystemExit("could not locate section 5 in the phase kernel script")
    head = script[:cut]
    # this test needs Illumina only; CHN1's ONT run is the 5 GB transfer that
    # has already failed once, and nothing below reads ONT
    head = head.replace("for run in (ILLUMINA, ONT):", "for run in (ILLUMINA,):")
    if "for run in (ILLUMINA,):" not in head:
        raise SystemExit("could not restrict the download loop to Illumina")
    tail = (SCRIPT_TAIL
            .replace("__AB_DIPLOID__", f"{AB_DIPLOID_LO}, {AB_DIPLOID_HI}")
            .replace("__AB_TRISOMY__", f"{AB_TRISOMY_LO}, {AB_TRISOMY_HI}")
            .replace("__DEPTH_RATIO__", str(DEPTH_RATIO_ANEUPLOID)))
    body = head + tail
    body = re.sub(r'^SAMPLE = .*$', f'SAMPLE = "{sample}"', body, flags=re.M)
    body = re.sub(r'^ILLUMINA = .*$', f'ILLUMINA = "{illumina}"', body, flags=re.M)
    body = re.sub(r'^ONT = .*$', 'ONT = ""  # not used by this kernel', body,
                  flags=re.M)
    for var, val in (("SAMPLE", sample), ("ILLUMINA", illumina)):
        if f'{var} = "{val}"' not in body:
            body = f'{var} = "{val}"\n' + body
    if 'ONT = ' not in body:
        body = 'ONT = ""\n' + body

    slug = f"mycoamr-ploidy-check-{key}"
    out = pathlib.Path("kaggle") / f"ploidy_check_{key}"
    out.mkdir(parents=True, exist_ok=True)
    nb = {"cells": [{"cell_type": "code", "execution_count": None,
                     "metadata": {}, "outputs": [], "source": body.splitlines(True)}],
          "metadata": {"kernelspec": {"display_name": "Python 3",
                                      "language": "python", "name": "python3"},
                       "language_info": {"name": "python"}},
          "nbformat": 4, "nbformat_minor": 5}
    (out / "ploidy_check.ipynb").write_text(json.dumps(nb, indent=1))
    (out / "kernel-metadata.json").write_text(json.dumps({
        "id": f"{USERNAME}/{slug}",
        "title": f"mycoamr ploidy check {key}",
        "code_file": "ploidy_check.ipynb", "language": "python",
        "kernel_type": "notebook", "is_private": True,
        "enable_gpu": False, "enable_internet": True,
        "dataset_sources": [f"{USERNAME}/calb-sc5314-reference"], "competition_sources": [], "kernel_sources": [],
    }, indent=1))
    print(f"wrote {out.resolve()}  ({sample} {illumina})")
    return out


if __name__ == "__main__":
    keys = sys.argv[1:] or sorted(SAMPLES)
    for k in keys:
        if k not in SAMPLES:
            raise SystemExit(f"unknown key {k}; choose from {sorted(SAMPLES)}")
        build(k)
