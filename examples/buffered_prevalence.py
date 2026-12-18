"""How often does a reported resistance variant still have a wild-type copy?

Descriptive, post hoc, NOT pre-registered (see ANALYSIS_PLAN.md: this is not
an endpoint and no hypothesis is tested here). It answers a question about
representation rather than about phenotype:

    Across every *C. albicans* isolate this project has called, how many
    FungAMR-matched resistance-variant observations retain a wild-type copy
    at the same locus?

Every presence-based or hard-call annotator reports these observations
identically -- "resistance mutation present". The quantity below is the
share of them for which that report omits the fact that a wild-type copy is
still there. It needs no MIC, so it is not limited by the serial-cohort
ceiling recorded under v1.9, and its n is the number of variant
observations, not the number of series.

**What this does and does not claim.** "A wild-type copy remains" is a
statement about genotype, measured by P(no wild-type copy) from read counts,
phase and the LOH posterior. It is *not* a claim that the isolate is
phenotypically susceptible: that inference is the buffering thesis, which
this project reports as unvalidated at the serial endpoint. The finding here
is that current annotation cannot express the distinction at all, and that
the distinction is common rather than a corner case.

Each observation is one (run, gene, mutation) triple, deduplicated, so an
isolate called in two batches is counted once and a gene with several
reported mutations contributes one observation per mutation.

Usage::

    python examples/buffered_prevalence.py --out data/validation
"""

from __future__ import annotations

import argparse
import json
import math
import random
from collections import Counter, defaultdict
from pathlib import Path

from mycoamr.annotate import ResistanceIndex
from mycoamr.cohort.metrics import SPECIES, analyse, resistance_calls
from mycoamr.databases import fungamr

#: Where called VCFs live. Missing directories are skipped, so this runs on a
#: partial checkout; the report records which were found.
VCF_ROOTS = ("data",)

#: A wild-type copy "remains" below this, and is "gone" above the other.
#: Deliberately wide: everything between is reported as uncertain rather than
#: pushed to whichever side makes the number larger.
BUFFERED_AT = 0.1
UNBUFFERED_AT = 0.9


def find_vcfs(roots: tuple[str, ...]) -> list[Path]:
    seen: dict[str, Path] = {}
    for root in roots:
        base = Path(root)
        if not base.exists():
            continue
        for pattern in ("*.vcf.gz", "*.vcf"):
            for path in sorted(base.rglob(pattern)):
                # Skip reference/truth material and anything gVCF-shaped.
                name = path.name
                if ".gvcf" in name or "/ref/" in path.as_posix():
                    continue
                run = name.split(".")[0]
                # Prefer a compressed copy, else first seen; one per run.
                if run not in seen or (
                    name.endswith(".vcf.gz") and not seen[run].name.endswith(".vcf.gz")
                ):
                    seen[run] = path
    return [seen[r] for r in sorted(seen)]


def _spearman(a: list[float], b: list[float]) -> float:
    def rank(v: list[float]) -> list[float]:
        order = sorted(range(len(v)), key=lambda i: v[i])
        out = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            for k in range(i, j + 1):
                out[order[k]] = (i + j) / 2 + 1
            i = j + 1
        return out

    ra, rb = rank(a), rank(b)
    ma, mb = sum(ra) / len(ra), sum(rb) / len(rb)
    num = sum((p - ma) * (q - mb) for p, q in zip(ra, rb, strict=True))
    den = math.sqrt(sum((p - ma) ** 2 for p in ra) * sum((q - mb) ** 2 for q in rb))
    return num / den if den else float("nan")


def evidence_trend(rows: list[dict[str, object]]) -> dict[str, object]:
    """Does a wild-type copy survive less often where the evidence is stronger?

    Observations repeat within an isolate, so significance is assessed by
    permuting whole isolates and the interval comes from an isolate-cluster
    bootstrap, not from treating 285 observations as independent.
    """
    graded = [r for r in rows if r.get("evidence_strength") is not None]
    if not graded:
        return {"n": 0}
    xs = [float(r["evidence_strength"]) for r in graded]  # type: ignore[arg-type]
    ys = [1.0 if r["state"] == "wild_type_copy_remains" else 0.0 for r in graded]
    observed = _spearman(xs, ys)

    by_run: defaultdict[str, list[dict[str, object]]] = defaultdict(list)
    for r in graded:
        by_run[str(r["run"])].append(r)
    runs = list(by_run)

    rng = random.Random(0)
    boots: list[float] = []
    for _ in range(5000):
        sample: list[dict[str, object]] = []
        for _ in range(len(runs)):
            sample.extend(by_run[rng.choice(runs)])
        value = _spearman(
            [float(r["evidence_strength"]) for r in sample],  # type: ignore[arg-type]
            [1.0 if r["state"] == "wild_type_copy_remains" else 0.0 for r in sample],
        )
        if not math.isnan(value):
            boots.append(value)
    boots.sort()

    rng2 = random.Random(1)
    blocks = [
        [1.0 if r["state"] == "wild_type_copy_remains" else 0.0 for r in by_run[k]]
        for k in runs
    ]
    hits = 0
    for _ in range(5000):
        rng2.shuffle(blocks)
        flat = [v for block in blocks for v in block]
        if abs(_spearman(xs, flat)) >= abs(observed):
            hits += 1

    return {
        "n_observations": len(graded),
        "n_isolates": len(runs),
        "rho": observed,
        "cluster_bootstrap_ci": [
            boots[int(0.025 * len(boots))],
            boots[int(0.975 * len(boots))],
        ],
        "cluster_permutation_p": (hits + 1) / 5001,
        "seeds": {"bootstrap": 0, "permutation": 1},
        "reading": (
            "Positive rho means a wild-type copy remains MORE often where the "
            "FungAMR evidence is WEAKER (strength 8 = weakest). Confound, "
            "stated because it cannot be removed with these data: evidence "
            "strength is not independent of study design -- strongly evidenced "
            "mutations were largely characterised in resistant clinical "
            "isolates, which are selected for homozygosity, while weakly "
            "evidenced ones are common polymorphisms seen in carriage surveys. "
            "Part of the gradient therefore reflects which isolates each class "
            "was discovered in, not biology alone."
        ),
    }


def classify(probability: float) -> str:
    if probability <= BUFFERED_AT:
        return "wild_type_copy_remains"
    if probability >= UNBUFFERED_AT:
        return "no_wild_type_copy"
    return "uncertain"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("data/validation"))
    parser.add_argument("--records", type=Path, default=None)
    args = parser.parse_args()

    records, _ = fungamr.load(args.records)
    index = ResistanceIndex(records, SPECIES)

    vcfs = find_vcfs(VCF_ROOTS)
    observations: list[dict[str, object]] = []
    failed: list[str] = []
    per_isolate: Counter[str] = Counter()

    for path in vcfs:
        run = path.name.split(".")[0]
        try:
            result = analyse(run, path, index)
        except Exception as exc:  # a bad VCF must not end the sweep
            failed.append(f"{run}: {type(exc).__name__}")
            continue
        matched = resistance_calls(result.calls)
        if len(matched) != len(result.buffering):
            failed.append(f"{run}: call/estimate length mismatch")
            continue
        for call, estimate in zip(matched, result.buffering, strict=True):
            mutation = getattr(call.call, "mutation", None)
            # FungAMR confidence is signed: negative means evidence of NO
            # resistance. resistance_calls() already keeps only calls with a
            # positive-direction record; strength (1 strongest, 8 weakest)
            # separates a well-evidenced resistance mutation from a weakly
            # catalogued polymorphism, which matters because ERG11 carries
            # several common benign variants.
            supporting = [
                r for r in call.call.matched if r.confidence.direction == "resistance"
            ]
            strength = (
                min(r.confidence.strength for r in supporting) if supporting else None
            )
            observations.append(
                {
                    "run": run,
                    "source": path.parent.as_posix(),
                    "gene": call.canonical_gene or getattr(call.call, "gene", None),
                    "mutation": str(mutation) if mutation is not None else None,
                    "drugs": sorted(call.drugs) if call.drugs else [],
                    "genotype": str(estimate.genotype),
                    "p_no_wild_type_copy": estimate.probability,
                    "state": classify(estimate.probability),
                    "evidence_strength": strength,
                }
            )
            per_isolate[run] += 1

    # One observation per (run, gene, mutation).
    unique: dict[tuple[object, object, object], dict[str, object]] = {}
    for obs in observations:
        unique[(obs["run"], obs["gene"], obs["mutation"])] = obs
    rows = list(unique.values())

    states = Counter(str(r["state"]) for r in rows)
    total = len(rows)
    by_gene: defaultdict[str, Counter[str]] = defaultdict(Counter)
    by_drug: defaultdict[str, Counter[str]] = defaultdict(Counter)
    for r in rows:
        by_gene[str(r["gene"])][str(r["state"])] += 1
        for drug in r["drugs"] or ["(unspecified)"]:  # type: ignore[union-attr]
            by_drug[str(drug)][str(r["state"])] += 1

    # Per-source split. data/matched_substitution was chosen so that
    # substitutions appear at BOTH zygosities (ANALYSIS_PLAN.md v1.5), so it is
    # biased toward a balanced split by construction and is reported apart.
    by_source: defaultdict[str, Counter[str]] = defaultdict(Counter)
    for r in rows:
        by_source[str(r["source"])][str(r["state"])] += 1
    # Stratify by evidence strength: 1-2 is well-evidenced, and the common
    # benign ERG11 variants sit in the weak tail.
    by_strength: defaultdict[str, Counter[str]] = defaultdict(Counter)
    for r in rows:
        by_strength[str(r["evidence_strength"])][str(r["state"])] += 1
    strong_rows = [
        r
        for r in rows
        if r["evidence_strength"] is not None and int(r["evidence_strength"]) <= 2  # type: ignore[arg-type]
    ]
    strong = Counter(str(r["state"]) for r in strong_rows)
    n_strong = len(strong_rows)

    selected = {s: dict(c) for s, c in by_source.items() if "matched_substitution" in s}
    unselected_rows = [
        r for r in rows if "matched_substitution" not in str(r["source"])
    ]
    unselected = Counter(str(r["state"]) for r in unselected_rows)
    n_unsel = len(unselected_rows)

    report = {
        "generated_from_vcfs": len(vcfs),
        "isolates_with_matches": len(per_isolate),
        "observations_total": total,
        "thresholds": {
            "wild_type_copy_remains_at_or_below": BUFFERED_AT,
            "no_wild_type_copy_at_or_above": UNBUFFERED_AT,
        },
        "states": dict(states),
        "share": {k: (v / total if total else None) for k, v in states.items()},
        "by_gene": {g: dict(c) for g, c in sorted(by_gene.items())},
        "by_drug": {d: dict(c) for d, c in sorted(by_drug.items())},
        "by_source": {s: dict(c) for s, c in sorted(by_source.items())},
        "by_evidence_strength": {s: dict(c) for s, c in sorted(by_strength.items())},
        "strong_evidence_only": {
            "definition": "FungAMR resistance-direction record of strength <= 2",
            "observations": n_strong,
            "states": dict(strong),
            "share": {
                k: (v / n_strong if n_strong else None) for k, v in strong.items()
            },
        },
        "evidence_trend": evidence_trend(rows),
        "zygosity_selected_sets": selected,
        "excluding_zygosity_selected": {
            "observations": n_unsel,
            "states": dict(unselected),
            "share": {
                k: (v / n_unsel if n_unsel else None) for k, v in unselected.items()
            },
        },
        "failed": failed,
        "caveat": (
            "Descriptive and post hoc; not a pre-registered endpoint. "
            "'A wild-type copy remains' is a genotype statement, not a claim "
            "of phenotypic susceptibility: that inference is the buffering "
            "thesis, which this project reports as unvalidated at the serial "
            "endpoint. The finding is that presence-based annotation cannot "
            "express the distinction, and that it is common."
        ),
    }

    args.out.mkdir(parents=True, exist_ok=True)
    header = (
        "run\tsource\tgene\tmutation\tgenotype\tp_no_wild_type_copy\t"
        "state\tevidence_strength"
    )
    (args.out / "buffered_prevalence_observations.tsv").write_text(
        header
        + "\n"
        + "\n".join(
            "\t".join(
                str(r[k])
                for k in (
                    "run",
                    "source",
                    "gene",
                    "mutation",
                    "genotype",
                    "p_no_wild_type_copy",
                    "state",
                    "evidence_strength",
                )
            )
            for r in sorted(rows, key=lambda r: (str(r["run"]), str(r["gene"])))
        )
        + "\n",
        encoding="utf-8",
    )
    (args.out / "buffered_prevalence.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )

    lines = [
        "# How often does a reported resistance variant retain a wild-type copy?",
        "",
        (
            "Generated by `examples/buffered_prevalence.py`. **Descriptive and "
            "post hoc; not a pre-registered endpoint.** One observation is one "
            "(run, gene, mutation) triple."
        ),
        "",
        f"- VCFs read: {len(vcfs)}",
        f"- Isolates with at least one FungAMR match: {len(per_isolate)}",
        f"- Resistance-variant observations: {total}",
        "",
        "| state | n | share |",
        "|---|---:|---:|",
    ]
    for state in ("wild_type_copy_remains", "uncertain", "no_wild_type_copy"):
        n = states.get(state, 0)
        lines.append(
            f"| {state} | {n} | {n / total:.1%} |"
            if total
            else f"| {state} | {n} | - |"
        )
    lines += [
        "",
        (
            f"Thresholds: a wild-type copy is taken to remain at "
            f"P(no wild-type copy) <= {BUFFERED_AT}, and to be gone at "
            f">= {UNBUFFERED_AT}. Everything between is reported as uncertain "
            "rather than assigned to whichever side is more favourable."
        ),
        "",
        "## By gene",
        "",
        "| gene | wild-type copy remains | uncertain | no wild-type copy |",
        "|---|---:|---:|---:|",
    ]
    for gene, counts in sorted(by_gene.items(), key=lambda kv: -sum(kv[1].values())):
        lines.append(
            f"| {gene} | {counts.get('wild_type_copy_remains', 0)} | "
            f"{counts.get('uncertain', 0)} | {counts.get('no_wild_type_copy', 0)} |"
        )
    lines += ["", str(report["caveat"]), ""]
    if failed:
        lines += [f"Skipped {len(failed)} input(s): " + "; ".join(failed[:12]), ""]
    (args.out / "buffered_prevalence.md").write_text("\n".join(lines), encoding="utf-8")

    print(f"{total} observations from {len(per_isolate)} isolates ({len(vcfs)} VCFs)")
    if n_strong:
        share = strong.get("wild_type_copy_remains", 0) / n_strong
        print(
            f"  strong evidence only (strength <= 2): {n_strong} observations, "
            f"wild_type_copy_remains {share:.1%}"
        )
    if n_unsel and n_unsel != total:
        share = unselected.get("wild_type_copy_remains", 0) / n_unsel
        print(
            f"  excluding the zygosity-selected set: {n_unsel} observations, "
            f"wild_type_copy_remains {share:.1%}"
        )
    for state in ("wild_type_copy_remains", "uncertain", "no_wild_type_copy"):
        n = states.get(state, 0)
        print(f"  {state}: {n}" + (f" ({n / total:.1%})" if total else ""))
    if failed:
        print(f"  skipped: {len(failed)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
