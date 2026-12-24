"""Build the kernel that tests the phase plateau on a FOURTH BioProject.

The plateau replicates across six isolates from two BioProjects and failed in a
seventh, CHN1, from a third. Whether that is a limit on generality or a property
of CHN1 cannot be settled without an isolate from outside those projects, and an
earlier ENA sweep concluded none existed. That sweep was wrong twice:

  * it used tax_eq(5476), which excludes strain-level taxids -- CHN1 itself
    (taxid 1182532) was missing from its own results
  * it searched OXFORD_NANOPORE only, when PacBio reads phase just as well

Re-run over the full taxonomic subtree and both long-read platforms, exactly one
usable isolate appears outside the three projects already used: FDAARGOS_656
(SAMN11056371, PRJNA231221, the FDA-ARGOS reference collection), a clinical
C. albicans isolate from Washington DC carrying Illumina HiSeq at 343x and
PacBio Sequel at 379x.

PLATFORM CONFOUND, stated before the run. Every prior measurement used ONT, and
the parameters are pinned to the SC5314 ONT run. PacBio Sequel is CLR chemistry
with a different error profile, so a difference in the result could be the
platform rather than the genome. The design carries its own control for this:
the step-1 unresolved fraction. Heterozygous sites one step apart sit on a
single long read on either platform, and the seven plateau isolates resolve
about 96% of such pairs. If this isolate's step-1 value lands in their
0.038-0.044 band, the platform is behaving comparably and the rest of its curve
can be read; if it lands high, platform and genome cannot be separated and the
run says nothing about generality. That is a real possible outcome and it will
be reported as such rather than worked around.

Alignment uses minimap2 -ax map-pb, the preset for PacBio CLR, in place of
map-ont. Every measurement parameter is otherwise unchanged.

    python kaggle/make_pacbio_phase_kernel.py
"""

from __future__ import annotations

import json
import pathlib
import re

USERNAME = "harshinisuresha"

SAMPLE = "SAMN11056371"
ILLUMINA = "SRR9073716"   # Illumina HiSeq, 343x
LONGREAD = "SRR9073720"   # PacBio Sequel, 379x
STRAIN = "FDAARGOS_656"
STUDY = "PRJNA231221"

# Resolved locally so the run does not depend on an ENA filereport lookup, which
# has failed twice on an SSL handshake with no fallback.
PRERESOLVED = {
    "SRR9073716": ["ftp.sra.ebi.ac.uk/vol1/fastq/SRR907/006/SRR9073716/SRR9073716_1.fastq.gz",
                   "ftp.sra.ebi.ac.uk/vol1/fastq/SRR907/006/SRR9073716/SRR9073716_2.fastq.gz"],
    "SRR9073720": ["ftp.sra.ebi.ac.uk/vol1/fastq/SRR907/000/SRR9073720/SRR9073720_subreads.fastq.gz"],
}


def build() -> pathlib.Path:
    src = pathlib.Path("kaggle/make_ont_phase_replication_kernel.py").read_text()
    m = re.search(r"SCRIPT = r'''(.*?)'''", src, re.S)
    if not m:
        raise SystemExit("could not locate SCRIPT in the phase kernel")
    body = m.group(1)

    # PacBio CLR preset in place of the ONT one
    if "map-ont" not in body:
        raise SystemExit("expected map-ont in the phase kernel")
    body = body.replace("-ax map-ont", "-ax map-pb")

    body = re.sub(r'^SAMPLE = .*$', f'SAMPLE = "{SAMPLE}"', body, flags=re.M)
    body = re.sub(r'^ILLUMINA = .*$', f'ILLUMINA = "{ILLUMINA}"', body, flags=re.M)
    body = re.sub(r'^ONT = .*$', f'ONT = "{LONGREAD}"  # PacBio Sequel', body,
                  flags=re.M)
    for var, val in (("SAMPLE", SAMPLE), ("ILLUMINA", ILLUMINA), ("ONT", LONGREAD)):
        if f'{var} = "{val}"' not in body:
            raise SystemExit(f"failed to pin {var}")

    # bake the resolved paths in, same as the ONT kernels
    pre = "PRERESOLVED = " + json.dumps(PRERESOLVED, indent=4)
    if "PRERESOLVED = {" in body:
        body = re.sub(r"PRERESOLVED = \{.*?\n\}", pre, body, count=1, flags=re.S)
    else:
        body = body.replace("def ena_fastq_urls(run):", pre + "\n\n\ndef ena_fastq_urls(run):", 1)
    for run in PRERESOLVED:
        if run not in body:
            raise SystemExit(f"{run} missing from the baked paths")

    note = (f'\nprint("=== isolate: {STRAIN} ({SAMPLE}), study {STUDY}, '
            f'PacBio Sequel ===", flush=True)\n'
            f'print("  platform differs from every prior isolate; the step-1 '
            f'unresolved fraction is the control for that", flush=True)\n')
    body = body.replace('print("=== 1. toolchain ===', note + 'print("=== 1. toolchain ===', 1)

    slug = "mycoamr-pacbio-phase-fdaargos656"
    out = pathlib.Path("kaggle/pacbio_phase_fdaargos656")
    out.mkdir(parents=True, exist_ok=True)
    nb = {"cells": [{"cell_type": "code", "execution_count": None, "metadata": {},
                     "outputs": [], "source": body.splitlines(True)}],
          "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python",
                                      "name": "python3"},
                       "language_info": {"name": "python"}},
          "nbformat": 4, "nbformat_minor": 5}
    (out / "pacbio_phase.ipynb").write_text(json.dumps(nb, indent=1))
    (out / "kernel-metadata.json").write_text(json.dumps({
        "id": f"{USERNAME}/{slug}",
        "title": "mycoamr pacbio phase fdaargos656",
        "code_file": "pacbio_phase.ipynb", "language": "python",
        "kernel_type": "notebook", "is_private": True,
        "enable_gpu": False, "enable_internet": True,
        "dataset_sources": [f"{USERNAME}/calb-sc5314-reference"],
        "competition_sources": [], "kernel_sources": [],
    }, indent=1))
    print(f"wrote {out.resolve()}  ({SAMPLE} {ILLUMINA} {LONGREAD})")
    return out


if __name__ == "__main__":
    build()
