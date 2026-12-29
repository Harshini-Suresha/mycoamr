"""Attempt 2 for the 23 v1.38 isolates ENA truncated: same runs, from NCBI.

    python kaggle/make_v138_sra_retry.py

Eight of v1.38's ten batches reported COMPLETE and returned 73 of the 96
isolates they should have. Batch 5's log shows the cause: 38 instances of
`curl` exit 18, a transfer closed early by the far end, which is the same
ENA flakiness that cost v1.36 twelve attempts on one accession.

These kernels fetch the same accessions from NCBI SRA with prefetch and
fasterq-dump instead of EBI. Permitted by the amendment in
data/validation/v138_retry_rule.md, which was written before this file and
explains why a mirror is not a method change: the accessions are the ones the
pre-registered cohort file fixes, ENA and SRA serve the same submitted reads,
alignment and calling are untouched, and a transport error offers no number
to steer towards.

Everything downstream of the download is left exactly as the batch kernels
had it -- the same reference, downsampling cap, caller, `bcftools csq` step
and coverage gate -- because changing any of it would make these isolates
incomparable with the 73 already in hand.

Attempt 2 of 2. Whatever this does not recover is a reported failure and is
not replaced.
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

REPO = pathlib.Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "kaggle" / "v138_batch_1" / "ctropicalis_call_1.ipynb"
RULE = REPO / "data" / "validation" / "v138_retry_rule.md"

# Split so neither kernel risks the 12-hour ceiling: the batch kernels did 12
# isolates each, and these runs are drawn from the same cohort.
GROUPS = {
    1: ("SRR12823723 SRR23915309 SRR23915310 SRR23915325 SRR23915367 "
        "SRR23915376 SRR23915383 SRR23915387 SRR23915392 SRR23915401 "
        "SRR23915425 SRR23915426"),
    2: ("SRR23915427 SRR23915435 SRR23915439 SRR23915440 SRR23915444 "
        "SRR23915445 SRR23915447 SRR23915454 SRR23915458 SRR23915464 "
        "SRR23915467 SRR23915671"),
    # Added 2026-12-29 by the batch 9 cancellation amendment. Kept apart from
    # groups 1 and 2 rather than folded in: batch 9 showed 12 isolates plus ENA
    # retries can exceed the 12-hour ceiling.
    3: ("SRR23915582 SRR23915592 SRR23915594 SRR23915624 SRR23915627 "
        "SRR23915631"),
}

# sra-tools is not reliably current in Ubuntu's archive, so the toolkit comes
# from NCBI's own release, pinned, exactly as hpc/call_deepvariant.py does.
ENV_CELL = """\
!apt-get -qq update > /dev/null 2>&1
!apt-get -qq install -y bwa samtools bcftools pigz > /dev/null 2>&1

# NCBI SRA toolkit, pinned. Ubuntu's sra-toolkit lags far enough behind that
# prefetch can fail on recent submissions.
!curl -sSL --retry 5 --retry-delay 10 -o /tmp/sratoolkit.tar.gz \\
    https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.1.1/sratoolkit.3.1.1-ubuntu64.tar.gz
!mkdir -p /opt/sra && tar -xzf /tmp/sratoolkit.tar.gz -C /opt/sra --strip-components=1
import os
os.environ["PATH"] = "/opt/sra/bin:" + os.environ["PATH"]
!mkdir -p ~/.ncbi && printf '/LIBS/GUID = "%s"\\n' "$(uuidgen)" > ~/.ncbi/user-settings.mkfg

!bwa 2>&1 | head -3
!samtools --version | head -1
!bcftools --version | head -1
!prefetch --version | head -2
"""

OLD_READS = """    # --- reads
    for u in ena_fastq_urls(run):
        f = d / os.path.basename(u)
        if f.exists() and f.stat().st_size > 0:
            continue
        fetch_fastq(u, f)
"""

NEW_READS = '''    # --- reads, from NCBI SRA rather than EBI.
    # This is the only change from the batch kernels. See
    # data/validation/v138_retry_rule.md: same accession, same submitted
    # reads, everything downstream untouched.
    r1, r2 = d / f"{run}_1.fastq.gz", d / f"{run}_2.fastq.gz"
    if not (r1.exists() and r2.exists()):
        sra = d / f"{run}.sra"
        if not sra.exists():
            sh(f"prefetch --max-size 100G -O {d} {run}")
            got = list(d.glob(f"**/{run}.sra"))
            if not got:
                raise RuntimeError(f"{run}: prefetch produced no .sra")
            if got[0] != sra:
                got[0].replace(sra)
        # --split-files so mates land as _1/_2, matching what the batch
        # kernels got from ENA and what the downsampler below expects.
        sh(f"fasterq-dump --split-files --threads {THREADS} "
           f"--outdir {d} {sra}")
        for mate in (1, 2):
            plain = d / f"{run}_{mate}.fastq"
            if not plain.exists():
                raise RuntimeError(
                    f"{run}: fasterq-dump produced no _{mate}.fastq; this "
                    f"cohort is PAIRED throughout, so a missing mate means "
                    f"an incomplete extraction rather than a single-end run."
                )
            sh(f"pigz -p {THREADS} -f {plain}")
        sra.unlink(missing_ok=True)
'''


# The tail hedge. Groups 1 and 2 carry 12 isolates each, which at the measured
# 1.04 h per isolate costs about 12.5 h against a 12-hour session ceiling, so
# their last isolates are expected to be cut off mid-run. A fifth CPU slot is
# free and has no uncovered isolate to work on, so it pre-emptively carries the
# tails. These accessions are DELIBERATE DUPLICATES of isolates already in
# flight; data/validation/v138_tail_hedge.md fixes in advance that the parent
# retry's result is authoritative and the hedge's copy is used only where the
# parent produced none.
HEDGE = {
    4: ("SRR23915401 SRR23915425 SRR23915426 "
        "SRR23915464 SRR23915467 SRR23915671"),
}
HEDGE_RULE = REPO / "data" / "validation" / "v138_tail_hedge.md"


def main() -> int:
    if not RULE.exists():
        raise SystemExit(f"the retry rule must be registered first: {RULE}")
    nb_src = json.loads(TEMPLATE.read_text())
    build = dict(GROUPS)
    if "--hedge" in sys.argv:
        if not HEDGE_RULE.exists():
            raise SystemExit(f"the hedge rule must be registered first: {HEDGE_RULE}")
        # A hedge may only duplicate isolates the cohort-covering groups already
        # carry. It must never introduce an accession of its own, which would be
        # a cohort change wearing a retry's clothes.
        cover = set(" ".join(GROUPS.values()).split())
        extra = sorted(set(" ".join(HEDGE.values()).split()) - cover)
        if extra:
            raise SystemExit(f"hedge carries accessions no group does: {extra}")
        build = dict(HEDGE)
    planned = sorted(set(" ".join(GROUPS.values()).split()))
    expected = sorted(set(
        (REPO / "data" / "v138" / "missing_accessions.txt").read_text().split()))
    if planned != expected:
        raise SystemExit(
            f"accession mismatch: {len(planned)} planned vs "
            f"{len(expected)} missing; refusing to build")

    for n, runs in build.items():
        nb = json.loads(json.dumps(nb_src))          # deep copy
        cells = nb["cells"]

        c1 = "".join(cells[1]["source"])
        hedge = "--hedge" in sys.argv and n in HEDGE
        c1 = re.sub(r"^BATCH = 1.*$",
                    f"BATCH = {n}  # "
                    + ("v1.38 tail hedge, see "
                       "data/validation/v138_tail_hedge.md" if hedge else
                       f"v1.38 SRA retry {n}, see "
                       "data/validation/v138_retry_rule.md"),
                    c1, count=1, flags=re.M)
        c1 = re.sub(r"BATCHES = \{\n.*?\n\}",
                    f'BATCHES = {{\n    {n}: "{runs}",\n}}',
                    c1, count=1, flags=re.S)
        cells[1]["source"] = c1.splitlines(keepends=True)

        cells[3]["source"] = ENV_CELL.splitlines(keepends=True)

        c7 = "".join(cells[7]["source"])
        if OLD_READS not in c7:
            raise SystemExit("the ENA reads block was not found; template moved")
        c7 = c7.replace(OLD_READS, NEW_READS, 1)
        # the r1/r2 existence check below is now redundant but harmless; the
        # PAIRED guard it carries is kept, since fasterq-dump can also drop a
        # mate.
        cells[7]["source"] = c7.splitlines(keepends=True)

        if hedge:
            title = (
                "# mycoamr — v1.38 tail hedge: the isolates the ceiling "
                "is expected to cut\n"
                "\n"
                f"{len(runs.split())} isolates, the last three of each running\n"
                "v1.38 SRA retry. Those retries carry 12 isolates each, which\n"
                "at the measured 1.04 h per isolate costs about 12.5 h against\n"
                "a 12-hour ceiling, so their tails are expected to be cut off\n"
                "mid-run. These accessions are deliberate duplicates of\n"
                "isolates already in flight. The parent retry's result is\n"
                "authoritative; this kernel's copy is used only where the\n"
                "parent produced none. Fixed in advance in\n"
                "`data/validation/v138_tail_hedge.md`. Nothing downstream of\n"
                "the fetch differs from the batch kernels.\n")
        else:
            title = (
                f"# mycoamr — v1.38 SRA retry {n} of 2: isolates ENA truncated\n"
                "\n"
                f"Attempt 2 of 2 for {len(runs.split())} of the 23 isolates that\n"
                "eight COMPLETE v1.38 batches failed to download. Reads come from\n"
                "NCBI SRA instead of EBI; nothing downstream of the fetch differs\n"
                "from the batch kernels. Registered in\n"
                "`data/validation/v138_retry_rule.md` before this notebook was\n"
                "built.\n")
        cells[0]["source"] = title.splitlines(keepends=True)

        stem = "v138_tail_hedge" if hedge else f"v138_sra_retry_{n}"
        out = REPO / "kaggle" / stem
        out.mkdir(parents=True, exist_ok=True)
        (out / f"{stem}.ipynb").write_text(
            json.dumps(nb, indent=1) + "\n")

        meta = json.loads(
            (TEMPLATE.parent / "kernel-metadata.json").read_text())
        slug = "mycoamr-v138-tail-hedge" if hedge else f"mycoamr-v138-sra-retry-{n}"
        meta["id"] = f"harshinisuresha/{slug}"
        meta["title"] = slug.replace("-", " ")
        meta["code_file"] = f"{stem}.ipynb"
        # v1.38 calls with bwa/samtools/bcftools, all CPU tools, so the GPU
        # the batch template requested bought nothing and only charged the
        # 30-hour weekly quota -- which was exhausted, blocking every push
        # with "Maximum weekly GPU quota of 30.00 hours reached".
        meta["enable_gpu"] = False
        (out / "kernel-metadata.json").write_text(
            json.dumps(meta, indent=2) + "\n")

        body = json.dumps(nb)
        assert "ena_fastq_urls(run)" not in body.split("def process")[1], \
            f"retry {n}: process() still calls the ENA resolver"
        assert "fasterq-dump" in body, f"retry {n}: no SRA fetch"
        assert "csq" in body, f"retry {n}: lost the annotation step"
        print(f"  {out.name}: {len(runs.split())} isolates, SRA fetch, csq kept")
    return 0


if __name__ == "__main__":
    sys.exit(main())
