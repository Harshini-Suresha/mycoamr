"""Add consequence annotation to v1.40's DeepVariant calls.

    python examples/annotate_v140_calls.py

Like v1.37's, the v1.40 kernels emit raw DeepVariant VCFs with no `bcftools
csq` step. mycoamr matches variants to FungAMR by protein substitution, so an
unannotated VCF yields zero resistance calls -- the defect that made v1.37's
first scoring void. This adds the BCSQ field those VCFs lack and changes
nothing about the calls themselves.

v1.40's cohort is C. tropicalis, so this uses the MYA-3404 reference rather
than v1.37's C. albicans SC5314. `-p a` is required because DeepVariant emits
unphased heterozygous genotypes and csq refuses them otherwise.
"""

from __future__ import annotations

import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
ROOT = REPO / "data" / "v140" / "calling"
REF = REPO / "data" / "reference" / "ctropicalis" / "ctrop.fa"
GFF = REPO / "data" / "reference" / "ctropicalis" / "ctrop.gff"


def log(msg: str) -> None:
    print(f"[{datetime.now(timezone.utc):%H:%M:%S}] {msg}", flush=True)


def count_records(path) -> int:
    """Number of data records, used to catch a csq crash that truncates output."""
    r = subprocess.run(["bcftools", "view", "-H", str(path)],
                       capture_output=True, text=True)
    return 0 if r.returncode else r.stdout.count("\n")


def main() -> int:
    for p in (REF, GFF):
        if not p.exists():
            log(f"missing reference: {p.relative_to(REPO)}")
            return 1
    vcfs = sorted(p for p in ROOT.rglob("*.deepvariant.vcf.gz"))
    log(f"{len(vcfs)} DeepVariant VCFs to annotate")
    done = failed = 0
    for vcf in vcfs:
        out = vcf.with_name(vcf.name.replace(".deepvariant.vcf.gz",
                                             ".csq.vcf.gz"))
        if out.exists():
            done += 1
            continue
        r = subprocess.run(
            ["bcftools", "csq", "-f", str(REF), "-g", str(GFF),
             "--force", "-p", "a", "-Oz", "-o", str(out), str(vcf)],
            capture_output=True, text=True)
        annotated = subprocess.run(
            ["bcftools", "view", "-h", str(out)],
            capture_output=True, text=True).stdout.count("BCSQ")
        n_in, n_out = count_records(vcf), count_records(out)
        if r.returncode or not annotated or n_in != n_out:
            failed += 1
            out.unlink(missing_ok=True)
            log(f"  FAILED {vcf.name}: records {n_out}/{n_in}; "
                f"{r.stderr.strip()[:90]}")
        else:
            done += 1
            log(f"  {done}/{len(vcfs)} {out.name}")
    log(f"annotated {done}, failed {failed}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
