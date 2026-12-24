"""Diagnose why the FDAARGOS_656 PacBio run resolved zero pairs.

NOT A MEASUREMENT. This kernel cannot feed the trans-prior endpoint, and its
number must never be reported as FDAARGOS_656's trans prior or as evidence
about C. albicans phasing. The registered run already answered that question
under its own pre-committed rule: make_pacbio_phase_kernel.py stated, before
the run, that the step-1 unresolved fraction is the platform control, that the
seven plateau isolates sit at 0.038-0.044, and that a high value means
"platform and genome cannot be separated and the run says nothing about
generality ... reported as such rather than worked around". The observed
step-1 unresolved fraction was 1.000. The control fired. That outcome stands
and this kernel does not revisit it.

What this kernel is for: the library. The registered run resolved 0 of
2,321,798 pair observations, flat at 100% insufficient across every distance
band from 1 bp to 20 kb, with ZERO ambiguous. Because _classify() counts
"insufficient" when cis+trans < min_reads and "ambiguous" only when enough
reads were counted but disagreed, zero ambiguous means no pair anywhere ever
had five reads reach the tally. At 35x with 6.7 kb reads, including 12,176
pairs <=5 bp apart that a single read spans trivially, that is not a spanning
failure. Two causes produce an identical signature in the output file:

  (a) every base was filtered by --min-base-qual 10, so no read ever entered
      the cis/trans tally; or
  (b) the pileup read nothing from that BAM for a structural reason.

The downloaded JSON holds only four outcome counts per (distance, steps) bin,
so it cannot separate them. This run does, by instrumenting the BAM directly
and by setting --min-base-qual 0.

If (a): read counts appear with the gate off and samtools reports a low mean
base quality. That is a real finding about the library -- the ONT-tuned
default silently zeroes PacBio CLR input rather than reporting that it
rejected everything -- and it argues for a diagnostic in measure_trans_prior
itself, so a future user sees "all reads failed the quality gate" instead of
2.3 million silent insufficients.

If (b): read counts stay zero with the gate off, and the fault is upstream of
quality filtering.

Either answer improves the library. Neither revives the isolate.

    python kaggle/make_pacbio_basequal_diagnostic.py
"""

from __future__ import annotations

import ast
import json
import pathlib
import re

USERNAME = "harshinisuresha"
SLUG = "mycoamr-pacbio-basequal-diagnostic"
OUT = pathlib.Path("kaggle/pacbio_basequal_diagnostic")

# The instrumentation, inserted immediately before the measurement call. Every
# line reports; none changes what is measured.
PROBE = '''
print("=== 6a. DIAGNOSTIC: what does the BAM actually contain? ===", flush=True)
sh(f"{CR} samtools flagstat {ont_bam} | head -8")
sh(f"{CR} samtools view -c {ont_bam}")
# Mean base quality over the first 200k alignments: the quantity the Q10 gate
# acts on. PacBio CLR sits near Q10-13; a placeholder-quality submission sits
# at Q0 and would fail every gate silently.
sh(f"{CR} samtools view {ont_bam} | head -200000 | "
   "awk '{q=$11; n=length(q); for(i=1;i<=n;i++){s+=(substr(q,i,1)==\\"!\\")?0:1; t++}} "
   "END {if(t) printf \\"  non-placeholder base fraction: %.4f over %d bases\\\\n\\", s/t, t; "
   "else print \\"  no bases read\\"}'")
# The decisive probe: how many reads does mpileup actually deliver at het
# sites, with the gate as registered (Q10) and with it off (Q0)? Same sites,
# same BAM, one parameter apart.
sh(f"{CR} bcftools query -f '%CHROM\\t%POS\\n' {WORK}/het.vcf.gz > /tmp/probe.all", check=False)
sh("head -200 /tmp/probe.all > /tmp/probe.sites && wc -l < /tmp/probe.sites", check=False)
for q in (10, 0):
    sh(f"{CR} samtools mpileup -f {REF} -l /tmp/probe.sites -Q {q} -q 20 --no-BAQ {ont_bam} 2>/dev/null | "
       "awk '{d+=$4; n++} END {if(n) printf \\"  -Q %s: %d sites, mean depth %.2f\\\\n\\", "
       f"\\"{q}\\", n, d/n; else print \\"  -Q {q}: no sites returned\\"}}'", check=False)
'''


def build() -> pathlib.Path:
    src = pathlib.Path("kaggle/make_pacbio_phase_kernel.py").read_text(encoding="utf-8")
    phase = pathlib.Path("kaggle/make_ont_phase_replication_kernel.py").read_text(encoding="utf-8")

    match = re.search(r"SCRIPT = r'''(.*?)'''", phase, re.S)
    if not match:
        raise SystemExit("could not locate SCRIPT in the phase kernel")
    body = match.group(1)

    # Same platform preset and pinning as the registered PacBio kernel, read
    # from that file rather than restated, so the two cannot drift apart.
    if "-ax map-ont" not in body:
        raise SystemExit("expected map-ont in the phase kernel")
    body = body.replace("-ax map-ont", "-ax map-pb")
    for var, pattern in (("SAMPLE", r'SAMPLE = "([^"]+)"'),
                         ("ILLUMINA", r'ILLUMINA = "([^"]+)"'),
                         ("LONGREAD", r'LONGREAD = "([^"]+)"')):
        found = re.search(pattern, src)
        if not found:
            raise SystemExit(f"cannot read {var} from the registered PacBio builder")
        globals()[var] = found.group(1)
    body = re.sub(r'^SAMPLE = .*$', f'SAMPLE = "{SAMPLE}"', body, flags=re.M)        # noqa: F821
    body = re.sub(r'^ILLUMINA = .*$', f'ILLUMINA = "{ILLUMINA}"', body, flags=re.M)  # noqa: F821
    body = re.sub(r'^ONT = .*$', f'ONT = "{LONGREAD}"  # PacBio Sequel', body, flags=re.M)  # noqa: F821

    # The one measurement parameter this run changes, and the reason it may.
    if "min_base_qual=10" not in body:
        raise SystemExit("min_base_qual=10 not found; the phase builder changed")
    body = body.replace("min_base_qual=10", "min_base_qual=0")

    # Insert the probe before the measurement, not after: if the run dies later
    # the diagnosis is already printed.
    anchor = 'print("=== 6'
    if anchor not in body:
        raise SystemExit("cannot find the measurement section to anchor the probe")
    idx = body.index(anchor)
    body = body[:idx] + PROBE.strip("\n") + "\n\n" + body[idx:]

    # Rename every output so nothing here can be mistaken for the registered run.
    body = body.replace('f"trans_prior_{ONT}.json"', 'f"basequal_diagnostic_{ONT}.json"')
    body = body.replace("ont_phase_replication_", "pacbio_basequal_diagnostic_")

    banner = "\n".join([
        'print("=== DIAGNOSTIC RUN, NOT A MEASUREMENT ===", flush=True)',
        'print("  min_base_qual is 0 here, not the registered 10.", flush=True)',
        'print("  The registered step-1 control already fired at 1.000 against", flush=True)',
        'print("  a 0.038-0.044 band, so this isolate says nothing about", flush=True)',
        'print("  generality. This run diagnoses the library only.", flush=True)',
        '',
    ]) + "\n"
    body = body.replace('print("=== 1. toolchain ===', banner + 'print("=== 1. toolchain ===', 1)

    # Parse before writing. Attempt 4 was burned by a quoting bug that every
    # substring check passed; ast.parse would have caught it in a second.
    try:
        ast.parse(body)
    except SyntaxError as exc:
        raise SystemExit(f"generated kernel does not parse: line {exc.lineno}: {exc.msg}") from exc

    OUT.mkdir(parents=True, exist_ok=True)
    nb = {"cells": [{"cell_type": "code", "execution_count": None, "metadata": {},
                     "outputs": [], "source": body.splitlines(True)}],
          "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python",
                                      "name": "python3"},
                       "language_info": {"name": "python"}},
          "nbformat": 4, "nbformat_minor": 5}
    (OUT / "pacbio_basequal_diagnostic.ipynb").write_text(json.dumps(nb, indent=1))
    (OUT / "kernel-metadata.json").write_text(json.dumps({
        "id": f"{USERNAME}/{SLUG}",
        "title": "mycoamr pacbio basequal diagnostic",
        "code_file": "pacbio_basequal_diagnostic.ipynb", "language": "python",
        "kernel_type": "notebook", "is_private": True,
        "enable_gpu": False, "enable_internet": True,
        "dataset_sources": [f"{USERNAME}/calb-sc5314-reference"],
        "competition_sources": [], "kernel_sources": [],
    }, indent=1))
    print(f"wrote {OUT.resolve()}")
    return OUT


if __name__ == "__main__":
    build()
