"""Build the kernels that genotype Ford et al.'s cohort for the MIC benchmark.

The library claims a resistance variant's zygosity changes how it should be
read. ``data/validation/mic_benchmark/PREREGISTRATION.md`` fixes the test of
that claim against measured phenotype, and these kernels produce its input:
for each of 37 isolates with a published fluconazole MIC, every variant in a
curated azole-resistance gene, with its allelic depths and zygosity.

**These kernels compute no statistics.** They emit genotypes and nothing else.
The pre-registered analysis runs locally against the committed artifacts, so
the comparison stays auditable and separate from the data generation -- a
kernel that both produced the genotypes and scored the hypothesis could not be
checked without re-running it.

Reads come from PRJNA257929 at a median 127x. That is deeper than the question
needs -- zygosity at a called site is settled well before it -- but the depth is
left alone rather than subsampled, because ``bcftools mpileup -d 300`` already
caps what the caller reads and an aligner pass over the full run is the honest
input. The cost is runtime, not accuracy.

Variants are called over the whole genome and annotated with ``bcftools csq``
against ``calb.gff``, then filtered to the panel's genes. Calling genome-wide
rather than over a gene interval list keeps the call set identical to the one
the published phase measurements used, and leaves the panel restriction to a
single auditable step.

    python kaggle/make_mic_benchmark_kernels.py          # all four batches
    python kaggle/make_mic_benchmark_kernels.py 0        # just batch 0
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

USERNAME = "harshinisuresha"
COHORT = pathlib.Path("data/validation/mic_benchmark/ford2015_isolates.json")
N_BATCHES = 4

#: What mpileup is allowed to read at a site. Matches the published phase
#: measurements so the two call sets stay comparable.
MAX_PILEUP_DEPTH = 300


def cohort() -> list[dict]:
    rows = json.loads(COHORT.read_text())
    usable = [r for r in rows if r.get("run_accession") and r.get("mic_ug_ml") is not None]
    if len(usable) != 37:
        raise SystemExit(f"expected 37 usable isolates, cohort has {len(usable)}")
    return usable


def batches() -> list[list[dict]]:
    rows = sorted(cohort(), key=lambda r: (int(r["patient"]), r["paper_strain"]))
    out: list[list[dict]] = [[] for _ in range(N_BATCHES)]
    # round-robin by patient order so no batch is all-resistant or all-
    # susceptible: a batch that fails then costs coverage, not a whole arm
    # of the comparison.
    for i, row in enumerate(rows):
        out[i % N_BATCHES].append(row)
    return out


PIPELINE = r'''
reads_dir = WORK / "reads"
reads_dir.mkdir(exist_ok=True)


def fetch_run(run):
    """Download one run's fastqs, FTP first. Mirrors the phase kernel's loop,
    which is the path these accessions have already been served over."""
    got = []
    for idx, schemes in enumerate(ena_fastq_urls(run), start=1):
        dest = reads_dir / f"{run}_{idx}.fastq.gz"
        if dest.exists() and dest.stat().st_size > 1_000_000:
            got.append(dest)
            continue
        codes = []
        for u in schemes:
            r = subprocess.run(["curl", "-fsSL", "--retry", "8",
                                "--retry-delay", "15", "--retry-all-errors",
                                "--max-time", "5400", "-o", str(dest), u],
                               capture_output=True, text=True)
            codes.append(f"{u.split(':')[0]}=rc{r.returncode}")
            if r.returncode == 0 and dest.exists() and dest.stat().st_size > 1_000_000:
                break
        else:
            raise RuntimeError(f"could not fetch {run} file {idx}: {'; '.join(codes)}")
        got.append(dest)
    if not got:
        raise RuntimeError(f"{run}: no fastq fetched")
    print(f"    fetched {len(got)} file(s), "
          f"{sum(p.stat().st_size for p in got)/1e9:.2f} GB", flush=True)
    return got


print("=== 4. genotype each isolate ===", flush=True)
import json as _json

GFF = str(REF).replace(".fa", ".gff")
if not pathlib.Path(GFF).is_file():
    cands = sorted(pathlib.Path("/kaggle/input").glob("**/*.gff*"))
    if not cands:
        raise SystemExit("no GFF beside the reference; bcftools csq needs one")
    GFF = str(cands[0])
print(f"  consequence GFF: {GFF}", flush=True)

PANEL = __PANEL__
results = []

for row in ISOLATES:
    run, strain = row["run_accession"], row["paper_strain"]
    print(f"\n  --- {strain} ({run}), MIC {row['mic_ug_ml']} ug/mL ---", flush=True)
    try:
        fetched = fetch_run(run)
    except Exception as exc:
        print(f"    FETCH FAILED: {exc}", flush=True)
        results.append({**row, "status": "fetch_failed", "error": str(exc)[:200]})
        continue

    reads = " ".join(str(p) for p in fetched)
    bam = f"{WORK}/{strain}.bam"
    sh(f"{CR} minimap2 -ax sr -t 4 {REF} {reads} 2>/dev/null "
       f"| {CR} samtools sort -@ 2 -o {bam} -", timeout=20000)
    sh(f"{CR} samtools index {bam}")

    depth = sh(f"{CR} samtools depth -a -Q 20 {bam} "
               f"| awk '{{s+=$3}} END {{print s/NR}}'", check=False).strip()
    print(f"    mean depth: {depth}", flush=True)

    vcf = f"{WORK}/{strain}.vcf.gz"
    sh(f"{CR} bcftools mpileup -f {REF} -q 20 -Q 20 -d {MAX_PILEUP_DEPTH} "
       f"-a FORMAT/AD,FORMAT/DP -Ou {bam} "
       f"| {CR} bcftools call -mv -Ou "
       f"| {CR} bcftools norm -f {REF} -m -any -Ou "
       f"| {CR} bcftools view -i 'QUAL>=30 && FORMAT/DP>=10' -Oz -o {vcf}",
       timeout=20000)
    sh(f"{CR} bcftools index -t {vcf}")

    csq = f"{WORK}/{strain}.csq.vcf.gz"
    sh(f"{CR} bcftools csq -f {REF} -g {GFF} --force -p a -Oz -o {csq} {vcf}",
       timeout=9000, check=False)
    if not pathlib.Path(csq).is_file() or pathlib.Path(csq).stat().st_size == 0:
        print("    csq produced nothing; keeping the uannotated call set", flush=True)
        csq = vcf
    else:
        sh(f"{CR} bcftools index -t {csq}", check=False)

    # every variant whose consequence names a panel gene, with its depths
    gene_re = "|".join(PANEL)
    raw = sh(
        f"{CR} bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%QUAL\\t"
        f"[%GT]\\t[%AD]\\t[%DP]\\t%INFO/BCSQ\\n' {csq} 2>/dev/null "
        f"| grep -Ei '{gene_re}' || true", check=False)

    variants = []
    for line in raw.splitlines():
        f = line.split("\t")
        if len(f) < 9:
            continue
        ad = f[6].split(",")
        variants.append({
            "chrom": f[0], "pos": int(f[1]), "ref": f[2], "alt": f[3],
            "qual": float(f[4]) if f[4] not in (".", "") else None,
            "gt": f[5],
            "ref_depth": int(ad[0]) if ad and ad[0].isdigit() else None,
            "alt_depth": int(ad[1]) if len(ad) > 1 and ad[1].isdigit() else None,
            "dp": int(f[7]) if f[7].isdigit() else None,
            "bcsq": f[8][:300],
        })
    n_tot = sh(f"{CR} bcftools view -H {vcf} | wc -l", check=False).strip()
    print(f"    {n_tot} variants genome-wide, {len(variants)} in panel genes",
          flush=True)
    results.append({**row, "status": "ok", "mean_depth": depth,
                    "n_variants_genomewide": n_tot,
                    "panel_variants": variants})

    for p in fetched:
        pathlib.Path(p).unlink(missing_ok=True)
    pathlib.Path(bam).unlink(missing_ok=True)
    pathlib.Path(bam + ".bai").unlink(missing_ok=True)

print("\n=== 5. write ===", flush=True)
payload = {
    "cohort": "Ford et al. 2015, PRJNA257929",
    "preregistration": "data/validation/mic_benchmark/PREREGISTRATION.md",
    "batch": BATCH,
    "max_pileup_depth": MAX_PILEUP_DEPTH,
    "panel_genes": PANEL,
    "note": "genotypes only; the pre-registered analysis runs locally",
    "isolates": results,
}
out = pathlib.Path("/kaggle/working/mic_benchmark_batch%d.json" % BATCH)
out.write_text(_json.dumps(payload, indent=1))
ok = sum(1 for r in results if r["status"] == "ok")
print(f"  {ok}/{len(results)} isolates genotyped -> {out}", flush=True)
'''


def build(which: int | None = None) -> None:
    src = pathlib.Path("kaggle/make_ont_phase_replication_kernel.py").read_text()
    m = re.search(r"SCRIPT = r'''(.*?)'''", src, re.S)
    if not m:
        raise SystemExit("could not locate SCRIPT in the phase kernel")
    full = m.group(1)

    # Keep the toolchain and reference setup and the ena_fastq_urls helper,
    # but cut BEFORE the phase kernel's own download loop: that loop runs at
    # import over its hardcoded ILLUMINA/ONT accessions, so carrying it over
    # would fetch the wrong isolates before this kernel reached its own work.
    cut = full.find('reads = WORK / "reads"')
    if cut < 0:
        raise SystemExit("could not find the fetch loop to cut before")
    prelude = full[:cut]
    if "def ena_fastq_urls" not in prelude:
        raise SystemExit("prelude lost ena_fastq_urls")
    if "def sh" not in prelude:
        raise SystemExit("prelude lost the sh helper")
    # The phase kernel's own accessions survive only as its unsubstituted
    # placeholders, which nothing past the cut reads; drop them so the kernel
    # carries no accession it does not use.
    prelude = re.sub(r'^(ILLUMINA|ONT) = "__[A-Z]+__"\n', "", prelude, flags=re.M)
    if re.search(r"^for run in \(", prelude, re.M):
        raise SystemExit("the phase kernel's fetch loop survived the cut")
    if "bcftools" not in prelude:
        raise SystemExit("prelude's conda env would not provide bcftools")

    sys.path.insert(0, "src")
    from mycoamr import get_panel
    panel = sorted(g.name for g in get_panel("Candida albicans").genes)

    for idx, rows in enumerate(batches()):
        if which is not None and idx != which:
            continue
        body = (
            prelude
            + f"\nBATCH = {idx}\n"
            + f"MAX_PILEUP_DEPTH = {MAX_PILEUP_DEPTH}\n"
            + f"ISOLATES = {json.dumps(rows, indent=1)}\n"
            + PIPELINE.replace("__PANEL__", json.dumps(panel))
        )
        slug = f"mycoamr-mic-benchmark-{idx}"
        out = pathlib.Path(f"kaggle/mic_benchmark_{idx}")
        out.mkdir(parents=True, exist_ok=True)
        nb = {"cells": [{"cell_type": "code", "execution_count": None,
                         "metadata": {}, "outputs": [],
                         "source": body.splitlines(True)}],
              "metadata": {"kernelspec": {"display_name": "Python 3",
                                          "language": "python",
                                          "name": "python3"},
                           "language_info": {"name": "python"}},
              "nbformat": 4, "nbformat_minor": 5}
        (out / "mic_benchmark.ipynb").write_text(json.dumps(nb, indent=1))
        (out / "kernel-metadata.json").write_text(json.dumps({
            "id": f"{USERNAME}/{slug}",
            "title": f"mycoamr mic benchmark {idx}",
            "code_file": "mic_benchmark.ipynb", "language": "python",
            "kernel_type": "notebook", "is_private": True,
            "enable_gpu": False, "enable_internet": True,
            "dataset_sources": [f"{USERNAME}/calb-sc5314-reference"],
            "competition_sources": [], "kernel_sources": [],
        }, indent=1))
        strains = ", ".join(r["paper_strain"] for r in rows)
        print(f"  batch {idx}: {len(rows)} isolates -> {out}")
        print(f"            {strains}")


if __name__ == "__main__":
    build(int(sys.argv[1]) if len(sys.argv) > 1 else None)
