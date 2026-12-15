"""Run the v1.5 matched-substitution zygosity endpoint.

Registered in ANALYSIS_PLAN.md v1.5. Strata are (gene, substitution, drug);
the statistic is van Elteren's stratified Wilcoxon, so isolates carrying
different substitutions are never compared and variant burden is controlled
by construction.

The endpoint may legitimately return **untestable**. That is a registered
outcome, not a failure, and it is reported rather than replaced.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import pathlib
import random
import re
import statistics
from collections import defaultdict
from typing import TypedDict

from mycoamr.cohort.stats import (
    audit_strata,
    spearman,
    van_elteren,
    van_elteren_permutation_p,
)


class Call(TypedDict):
    gene: str
    substitution: str
    zygosity: str
    allele_fraction: float


class Member(TypedDict):
    run: str
    log2_mic: float
    hom: bool
    allele_fraction: float
    study: str


SEED = 20261215
B = 10_000
MIN_AD = 10
MIN_PER_ZYGOSITY = 2
MIC_RE = re.compile(r"([A-Za-z][A-Za-z0-9\- ]*?)\s*:\s*([<>]?=?)\s*([0-9.]+)")


def parse_mics(summary: str) -> dict[str, float]:
    """Parse 'Fluconazole:2 µg/mL; Miconazole:0.5 µg/mL' into a mapping.

    A censored value such as '>=256' is entered at its bound. That
    understates the spread and so biases toward the null, the same rule
    v1.6 fixed in advance for the McTaggart series.
    """
    out: dict[str, float] = {}
    for drug, _op, value in MIC_RE.findall(summary or ""):
        name = drug.strip().lower()
        if name:
            try:
                out[name] = float(value)
            except ValueError:
                continue
    return out


def read_calls(vcf: pathlib.Path) -> list[Call]:
    """Missense calls with a usable genotype and adequate allele depth."""
    calls: list[Call] = []
    with gzip.open(vcf, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or "BCSQ=missense|" not in line:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            sample = parts[9].split(":")
            gt = sample[0]
            if gt not in ("0/1", "1/1"):
                continue
            fmt = parts[8].split(":")
            ad = sample[fmt.index("AD")] if "AD" in fmt else ""
            depths: list[int] = [int(x) for x in ad.split(",") if x.isdigit()]
            total_depth = sum(depths)
            if total_depth < MIN_AD:
                continue
            idx = line.index("BCSQ=missense|")
            seg = line[idx + 14:].split(";")[0].split("\t")[0].split("|")
            gene = seg[0]
            aa = seg[5] if len(seg) > 5 else ""
            af = depths[1] / total_depth if len(depths) > 1 else 0.0
            calls.append(
                {
                    "gene": gene,
                    "substitution": aa,
                    "zygosity": "hom" if gt == "1/1" else "het",
                    "allele_fraction": af,
                }
            )
    return calls


def build_strata(
    manifest: list[dict[str, str]], vcf_dir: pathlib.Path
) -> tuple[dict[str, dict[str, str]], dict[str, list[Member]], list[str]]:
    strata: dict[str, dict[str, str]] = defaultdict(dict)
    payload: dict[str, list[Member]] = defaultdict(list)
    absent: list[str] = []
    for row in manifest:
        acc = row["run_accession"]
        vcf = vcf_dir / f"{acc}.csq.vcf.gz"
        if not vcf.exists():
            absent.append(acc)
            continue
        mics = parse_mics(row.get("mic_summary", ""))
        for call in read_calls(vcf):
            for drug, mic in mics.items():
                if mic <= 0:
                    continue
                key = f"{call['gene']}|{call['substitution']}|{drug}"
                strata[key][acc] = call["zygosity"]
                payload[key].append(
                    {
                        "run": acc,
                        "log2_mic": math.log2(mic),
                        "hom": call["zygosity"] == "hom",
                        "allele_fraction": call["allele_fraction"],
                        "study": row.get("study_accession", ""),
                    }
                )
    return dict(strata), dict(payload), absent


def eligible(strata: dict[str, dict[str, str]]) -> dict[str, dict[str, str]]:
    return {
        k: v
        for k, v in strata.items()
        if sum(1 for z in v.values() if z == "het") >= MIN_PER_ZYGOSITY
        and sum(1 for z in v.values() if z == "hom") >= MIN_PER_ZYGOSITY
    }


def effect_size(payload: dict[str, list[Member]]) -> float:
    diffs = []
    for members in payload.values():
        hom = [m["log2_mic"] for m in members if m["hom"]]
        het = [m["log2_mic"] for m in members if not m["hom"]]
        if hom and het:
            diffs.append(statistics.median(hom) - statistics.median(het))
    return statistics.median(diffs) if diffs else float("nan")


def bootstrap_ci(payload: dict[str, list[Member]]) -> tuple[float, float]:
    rng = random.Random(SEED)
    keys = list(payload)
    draws = []
    for _ in range(B):
        resampled: dict[str, list[Member]] = {}
        for k in keys:
            members = payload[k]
            resampled[k] = [rng.choice(members) for _ in members]
        value = effect_size(resampled)
        if value == value:
            draws.append(value)
    if not draws:
        return (float("nan"), float("nan"))
    draws.sort()
    return (draws[int(0.025 * len(draws))], draws[int(0.975 * len(draws)) - 1])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort", type=pathlib.Path,
                    default=pathlib.Path("data/matched_substitution_cohort.tsv"))
    ap.add_argument("--vcf-dir", type=pathlib.Path,
                    default=pathlib.Path("data/matched_substitution/vcf"))
    ap.add_argument("--out", type=pathlib.Path,
                    default=pathlib.Path("data/validation/matched_substitution.md"))
    ap.add_argument("--json", type=pathlib.Path,
                    default=pathlib.Path("data/validation/matched_substitution.json"))
    args = ap.parse_args()

    with args.cohort.open(encoding="utf-8", newline="") as fh:
        manifest = list(csv.DictReader(fh, delimiter="\t"))

    strata, payload, absent = build_strata(manifest, args.vcf_dir)
    keep = eligible(strata)
    kept_payload = {k: payload[k] for k in keep}
    groups = {
        r["run_accession"]: r.get("study_accession", "") for r in manifest
    }
    audit = audit_strata(keep, groups, min_isolates=MIN_PER_ZYGOSITY * 2)

    lines = [
        "# Matched-substitution zygosity endpoint (v1.5, pre-registered)",
        "",
        f"- isolates in the manifest: {len(manifest)}",
        f"- VCFs not yet present: {len(absent)}"
        + (f" ({', '.join(sorted(absent)[:6])}…)" if absent else ""),
        f"- candidate strata: {len(strata)}",
        f"- strata with >= {MIN_PER_ZYGOSITY} isolates at each zygosity: {len(keep)}",
        "",
    ]

    if absent:
        lines += [
            "## Not yet runnable",
            "",
            ("Calling has not finished for every isolate. This is a data-"
            "availability state, not the registered **untestable** outcome."),
            "",
        ]
    elif not keep:
        lines += [
            "## UNTESTABLE (registered outcome)",
            "",
            ("No (gene, substitution, drug) stratum carries at least "
            f"{MIN_PER_ZYGOSITY} isolates at each zygosity. v1.5 fixed in "
            "advance that this is reported as untestable and is **not** "
            "replaced with a different test."),
            "",
        ]
    elif not audit.testable:
        lines += ["## UNTESTABLE (failed the stratum audit)", ""]
        lines += [f"- {r}" for r in audit.reasons]
        lines += [
            "",
            (f"Group-confounded strata: {len(audit.confounded)}/{audit.n_strata}. "
            "See ANALYSIS_PLAN.md v1.8: the unit of independence is the "
            "isolate, not the stratum."),
            "",
        ]
    else:
        stat = van_elteren(
            [[(m["log2_mic"], m["hom"]) for m in kept_payload[k]]
             for k in keep]
        )
        p = van_elteren_permutation_p(
            [[(m["log2_mic"], m["hom"]) for m in kept_payload[k]]
             for k in keep],
            iterations=B,
            seed=SEED,
        )
        delta = effect_size(kept_payload)
        lo, hi = bootstrap_ci(kept_payload)
        direction = (
            "as predicted (hom > het)" if stat > 0
            else "**opposite to the prediction — falsification**"
        )
        lines += [
            "## Primary",
            "",
            f"- van Elteren statistic: **{stat:+.3f}** ({direction})",
            f"- permutation p (within stratum, B={B}): **{p:.4f}**",
            (f"- median within-stratum log2(MIC) difference, hom - het: "
            f"{delta:+.3f} (95% CI {lo:+.3f}, {hi:+.3f})"),
            f"- strata contributing: {len(keep)}, isolates: {audit.n_isolates}",
            "",
        ]
        af_pairs = [
            (m["allele_fraction"], m["log2_mic"])
            for members in kept_payload.values()
            for m in members
        ]
        if len(af_pairs) >= 4:
            lines += [
                "## Secondary",
                "",
                ("- allele fraction vs log2(MIC), Spearman: "
                f"{spearman([a for a, _ in af_pairs], [b for _, b in af_pairs]):.3f}"),
                "",
            ]

    lines += ["## Every stratum", "", "| stratum | n_het | n_hom |", "|---|---:|---:|"]
    for k, v in sorted(strata.items()):
        het = sum(1 for z in v.values() if z == "het")
        hom = sum(1 for z in v.values() if z == "hom")
        if het and hom:
            lines.append(f"| {k} | {het} | {hom} |")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    args.json.write_text(
        json.dumps(
            {
                "n_manifest": len(manifest),
                "absent": sorted(absent),
                "n_candidate_strata": len(strata),
                "n_eligible_strata": len(keep),
                "audit": {
                    "testable": audit.testable,
                    "reasons": list(audit.reasons),
                    "n_confounded": len(audit.confounded),
                },
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print("\n".join(lines[:22]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
