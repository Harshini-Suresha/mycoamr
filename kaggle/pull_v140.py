"""Download v1.40's seven batches into data/v140/calling.

    python kaggle/pull_v140.py

Batches are pulled as they complete; a kernel that has not been pushed yet is
reported and skipped rather than treated as an error. Each file is gzip-tested
because a kernel reporting COMPLETE is not the same as a VCF that opens.
"""

from __future__ import annotations

import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEST = REPO / "data" / "v140" / "calling"
BATCHES = range(1, 8)


def log(msg: str) -> None:
    print(f"[{datetime.now(timezone.utc):%H:%M:%S}] {msg}", flush=True)


def main() -> int:
    DEST.mkdir(parents=True, exist_ok=True)
    for n in BATCHES:
        kernel = f"harshinisuresha/mycoamr-deepvariant-v140-batch-{n}"
        out = DEST / f"batch_{n}"
        if out.exists() and any(out.glob("*.deepvariant.vcf.gz")):
            log(f"batch {n}: already pulled")
            continue
        out.mkdir(parents=True, exist_ok=True)
        r = subprocess.run(["kaggle", "kernels", "output", kernel, "-p", str(out)],
                           capture_output=True, text=True)
        got = sorted(out.glob("*.deepvariant.vcf.gz"))
        log(f"batch {n}: {len(got)} vcf"
            + ("" if got else f"  {(r.stdout + r.stderr).strip()[:110]}"))

    vcfs = sorted(DEST.rglob("*.deepvariant.vcf.gz"))
    bad = [p for p in vcfs
           if subprocess.run(["gzip", "-t", str(p)], capture_output=True).returncode]
    log(f"total {len(vcfs)} VCFs, {len(bad)} corrupt")
    for p in bad:
        log(f"  CORRUPT {p.relative_to(REPO)}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
