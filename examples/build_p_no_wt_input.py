"""Build the per-isolate TSV that Bridge B consumes (ANALYSIS_PLAN.md v1.18).

`examples/p_no_wt_predicts_mic.py --input` expects one row per isolate:

    run, cohort, frame, log2_mic, mic_censored, p_no_wt, binary, af_sum

This joins the three sources that produce it:

- **calls** from C. tropicalis cohort VCFs, analysed with
  `mycoamr.cohort.metrics.analyse` exactly as the cross-sectional endpoint
  does (same ResistanceIndex, species, genome length and coverage rule):
  `p_no_wt` is `IsolateMetrics.expected_unbuffered`, `binary` is
  `IsolateMetrics.resistance_matches`, and `af_sum` sums the measured allele
  fractions of matched calls;
- **MIC** from the Keighley 2022 tables (`fluconazole_mic_ug_ml`, with the
  `mic_is_censored` flag from the MIC table when present);
- **frame** from the cohort manifest's `survey_frame` column.

v1.18 registers one frame per output file rather than both in one: the
primary is the reconstructed national-survey frame, and the all-83 analysis
is the labelled enrichment-affected secondary. Emitting them into one file
would put the secondary inside the same Holm family as the primary, which
the plan does not register. Run the script once per frame.

Isolates are excluded -- counted and named, never imputed -- when they have
no VCF, no positive MIC, or (per v1.18) no P(no wild-type copy) because
buffering was not assessed for every matched call.

Censored MICs (``above_range``) enter at their stated ceiling value, the
highest tied rank, per v1.14; the sensitivity excluding them is the
``--exclude-censored`` run of the consuming script.

Usage:
    python examples/build_p_no_wt_input.py \
        --results data/ctropicalis/vcf \
        --frame national_survey \
        --out /tmp/ctropicalis_isolates.tsv
"""

from __future__ import annotations

import argparse
import csv
import math
import pathlib
import sys
from typing import Any

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

SPECIES = "Candida tropicalis"
#: ASM633v3, the reference the Keighley cohort is called against.
GENOME_BP = 14_630_139
DEFAULT_MANIFEST = REPO / "data" / "keighley2022_cohort.tsv"
DEFAULT_MIC_TABLE = REPO / "data" / "keighley2022_ctropicalis_mic.tsv"
FRAMES = {
    "national_survey": "ctropicalis_primary_national_survey",
    "all": "ctropicalis_secondary_all",
}
COLUMNS = ["run", "cohort", "frame", "log2_mic", "mic_censored", "p_no_wt", "binary", "af_sum"]
#: Per-call rows for the v1.19 call-level analysis: one row per matched
#: resistance call with an assessed P(no wild-type copy).
CALL_COLUMNS = ["run", "gene", "mutation", "hard_het", "af", "p_no_wt_call"]


def fluconazole_from_summary(summary: str) -> float | None:
    """Fluconazole MIC from a free-text summary like "Fluconazole:2 µg/mL".

    ``None`` when absent or when the summary holds more than one distinct
    fluconazole value: v1.18 runs an isolate only on a single numeric
    value, never on an average over a summary.
    """
    import re

    values = {
        float(m.group(1))
        for m in re.finditer(r"Fluconazole\s*:\s*([0-9]+(?:\.[0-9]+)?)", summary)
    }
    return values.pop() if len(values) == 1 else None


def read_mic(
    manifest_path: pathlib.Path,
    mic_table_path: pathlib.Path | None,
    *,
    frame_column: str | None = "survey_frame",
    mic_summary_column: str | None = None,
) -> dict[str, dict[str, Any]]:
    """``run -> {mic, censored, frame}``; the MIC table's censoring wins."""
    out: dict[str, dict[str, Any]] = {}
    with manifest_path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            run = row.get("run_accession", "").strip()
            if not run:
                continue
            mic_text = (row.get("fluconazole_mic_ug_ml") or "").strip()
            mic = float(mic_text) if mic_text else None
            if mic is None and mic_summary_column:
                mic = fluconazole_from_summary(row.get(mic_summary_column, ""))
            out[run] = {
                "mic": mic,
                "censored": "",
                "frame": (
                    (row.get(frame_column) or "").strip()
                    if frame_column
                    else "all"
                ),
            }
    if mic_table_path is not None and mic_table_path.exists():
        with mic_table_path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                run = row.get("run_accession", "").strip()
                if run not in out:
                    continue
                mic_text = (row.get("fluconazole_mic_ug_ml") or "").strip()
                if mic_text:
                    out[run]["mic"] = float(mic_text)
                out[run]["censored"] = (row.get("mic_is_censored") or "").strip()
    return out


def join_rows(
    metrics: list[dict[str, Any]],
    mic_by_run: dict[str, dict[str, Any]],
    *,
    frame: str,
    cohort_label: str | None = None,
) -> tuple[list[dict[str, Any]], list[tuple[str, str]]]:
    """Join per-isolate metrics to MIC/frame; return rows and exclusions.

    ``metrics`` rows carry ``run``, ``p_no_wt``, ``binary`` and ``af_sum``
    (see the module docstring). Every exclusion is returned as
    ``(run, reason)`` so the report can count and name them.
    """
    if frame not in FRAMES:
        raise ValueError(f"frame must be one of {sorted(FRAMES)}, got {frame!r}")
    label = cohort_label or FRAMES[frame]
    rows: list[dict[str, Any]] = []
    excluded: list[tuple[str, str]] = []
    for entry in metrics:
        run = str(entry["run"])
        info = mic_by_run.get(run)
        if info is None:
            excluded.append((run, "not in the MIC manifest"))
            continue
        if frame != "all" and info["frame"] != frame:
            continue
        mic = info["mic"]
        if mic is None or mic <= 0:
            excluded.append((run, "no positive fluconazole MIC"))
            continue
        if entry.get("p_no_wt") is None:
            excluded.append((run, "P(no WT) not assessed for every matched call"))
            continue
        rows.append(
            {
                "run": run,
                "cohort": label,
                "frame": info["frame"],
                "log2_mic": math.log2(mic),
                "mic_censored": info["censored"],
                "p_no_wt": float(entry["p_no_wt"]),
                "binary": int(entry["binary"]),
                "af_sum": float(entry["af_sum"]),
            }
        )
    rows.sort(key=lambda r: r["run"])
    return rows, excluded


def calls_metrics(
    results: list[pathlib.Path],
    *,
    manifest: pathlib.Path,
    species: str,
    genome_bp: int,
    calls_out: pathlib.Path | None = None,
) -> list[dict[str, Any]]:
    """Per-isolate metrics from cohort VCFs, via the cohort layer.

    When ``calls_out`` is given, one row per matched resistance call with
    an assessed P(no wild-type copy) is written there too (v1.19 input),
    parallel to ``SampleAnalysis.buffering``.
    """
    from mycoamr.annotate.match import ResistanceIndex
    from mycoamr.cohort.metrics import analyse, resistance_calls
    from mycoamr.cohort.report import find_coverage, find_vcf
    from mycoamr.databases import fungamr
    from mycoamr.model import Zygosity

    vcf_paths = list(results)
    found: list[tuple[str, pathlib.Path]] = []
    with manifest.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            run = row.get("run_accession", "").strip()
            vcf = find_vcf(vcf_paths, run) if run else None
            if vcf is not None:
                found.append((run, vcf))
    if not found:
        # Refuse before loading the database or writing anything: a dry run
        # on an empty results directory must leave no files behind.
        return []
    records, _ = fungamr.load()
    index = ResistanceIndex(list(records), species=species)
    out: list[dict[str, Any]] = []
    call_rows: list[dict[str, Any]] = []
    for run, vcf in found:
        analysis = analyse(
            run,
            vcf,
            index,
            coverage_path=find_coverage(vcf_paths, run),
            genome_bp=genome_bp,
            species=species,
        )
        af_sum = sum(
            call.call.allele_fraction
            for call in analysis.calls
            if call.call.matched and call.call.allele_fraction is not None
        )
        out.append(
            {
                "run": run,
                "p_no_wt": analysis.metrics.expected_unbuffered,
                "binary": analysis.metrics.resistance_matches,
                "af_sum": af_sum,
            }
        )
        resistant = resistance_calls(analysis.calls)
        for call, estimate in zip(resistant, analysis.buffering, strict=True):
            if estimate.probability is None:
                continue
            call_rows.append(
                {
                    "run": run,
                    "gene": call.canonical_gene or call.call.gene,
                    "mutation": call.call.mutation,
                    "hard_het": int(call.call.zygosity is Zygosity.HETEROZYGOUS),
                    "af": (
                        ""
                        if call.call.allele_fraction is None
                        else f"{call.call.allele_fraction:.6f}"
                    ),
                    "p_no_wt_call": f"{estimate.probability:.10f}",
                }
            )
    if calls_out is not None:
        calls_out.parent.mkdir(parents=True, exist_ok=True)
        with calls_out.open("w", newline="") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=CALL_COLUMNS, delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(call_rows)
        print(f"{len(call_rows)} call row(s) written to {calls_out}")
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=pathlib.Path, action="append", required=True,
                        help="directory (or directories) holding cohort VCFs")
    parser.add_argument("--manifest", type=pathlib.Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--mic-table", type=pathlib.Path, default=DEFAULT_MIC_TABLE)
    parser.add_argument("--frame", choices=[*FRAMES, "all"], default="national_survey")
    parser.add_argument("--cohort-label", default=None,
                        help="cohort value in the output (default: per-frame name)")
    parser.add_argument("--species", default=SPECIES)
    parser.add_argument("--genome-bp", type=int, default=GENOME_BP)
    parser.add_argument("--frame-column", default="survey_frame",
                        help="manifest column holding the frame; 'none' = every row is 'all'")
    parser.add_argument("--mic-summary-column", default=None,
                        help="parse Fluconazole:<x> from this column when no MIC column exists")
    parser.add_argument("--out", type=pathlib.Path, required=True)
    parser.add_argument("--calls-out", type=pathlib.Path, default=None,
                        help="also write per-call rows (v1.19 input)")
    args = parser.parse_args(argv)

    metrics = calls_metrics(
        args.results,
        manifest=args.manifest,
        species=args.species,
        genome_bp=args.genome_bp,
        calls_out=args.calls_out,
    )
    if not metrics:
        raise SystemExit(
            "no cohort VCF found in "
            + ", ".join(str(p) for p in args.results)
            + " -- nothing to build; Bridge B needs that cohort's calling outputs first"
        )
    mic_by_run = read_mic(
        args.manifest,
        args.mic_table,
        frame_column=None if args.frame_column == "none" else args.frame_column,
        mic_summary_column=args.mic_summary_column,
    )
    rows, excluded = join_rows(
        metrics, mic_by_run, frame=args.frame, cohort_label=args.cohort_label
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} isolate(s) written to {args.out} (frame {args.frame})")
    for run, reason in excluded:
        print(f"  excluded {run}: {reason}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
