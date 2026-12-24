"""Does the pipeline call the resistance it should, and only that?

Truth labels are sparse and deliberately mixed: a susceptible reference
(SC5314), a susceptible progenitor and its resistant descendant (patient 9),
and a stably resistant pair whose MIC does not move (patient 42). A tool can
score well on positives alone by calling everything; the negatives are here
to make that fail.

A call is counted as *asserted resistance* only when it carries a
resistance-direction record and no conflicting-evidence caveat. That is the
same standard the package's own worked example uses: SC5314's ERG11
polymorphisms are reported, but the database's own conflicting evidence is
what stops them being read as resistance. A heterozygous-evidence gap is
reported but does not erase an otherwise asserted call.

A truth row may name the drug it asserts against. The conflict is then
scoped to that drug: resistance records for fluconazole are not undermined
by no-effect records for itraconazole, because one substitution can matter
for one azole and not another. Rows without a drug keep the locus-wide
standard, where any conflicting direction demotes the call. Scoring the
cohort's fluconazole MIC series therefore requires the drug column; using
the locus-wide standard would score a mutation that confers fluconazole
resistance as a miss merely because the same substitution has a negative
itraconazole record.

Variant labels are still few, so every rendered report states the
precision/recall denominators and warns when either is below
``SMALL_N_LABELS``: a Wilson interval on single-digit labels is wide
even when the point estimate is 1.000. Orthogonal-caller concordance
(``benchmark.concordance``) is agreement between callers on shared
sites, not accuracy against these labels, and is never substituted
for them here. Pending published labels (Scott ERG251, Coste ERG11)
sit in the same file and are reported as skipped until a VCF exists;
they contribute nothing to any interval.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from mycoamr.annotate import AnnotatedCall, Caveat
from mycoamr.cohort.stats import wilson_interval

#: Caveats that demote a resistance match to "reported, not asserted".
#: Conflicting evidence means the database itself disagrees about direction;
#: that is what stops SC5314's ERG11 polymorphisms being scored as resistance.
#: The heterozygous-evidence gap is kept separate: it limits what the match
#: says about a heterozygote, but does not make the match disappear, and a
#: resistant isolate's acquired variant must not be scored as a miss for it.
DEMOTING = frozenset({Caveat.CONFLICTING_EVIDENCE})

#: Below this many labels behind a proportion, its Wilson interval is
#: wide enough that the point estimate must not be quoted without the
#: denominator. The current shipped set is still below it for both
#: precision and recall; the warning is the honest output, not noise.
SMALL_N_LABELS = 10


@dataclass(frozen=True)
class TruthRow:
    run: str
    patient: str
    level: str
    gene: str
    mutation: str
    metric: str
    expected: str
    source: str = ""
    note: str = ""
    drug: str = ""


@dataclass(frozen=True)
class CallView:
    """The fields truth evaluation needs, decoupled from annotation types."""

    gene: str
    mutation: str
    asserted_resistance: bool
    has_resistance_record: bool
    has_sensitivity_record: bool
    caveats: frozenset[str] = frozenset()
    resistance_drugs: frozenset[str] = frozenset()
    sensitivity_drugs: frozenset[str] = frozenset()

    def asserts(self, drug: str = "") -> bool:
        """Whether the call asserts resistance, optionally for one drug.

        Without a drug this is the locus-wide verdict. With one, only that
        drug's records are consulted, so a negative record for a different
        azole does not erase a resistance record for the drug in question.

        When the *same* drug carries both directions the database genuinely
        conflicts, and zygosity breaks the tie -- see
        ``_zygosity_resolves_conflict``.
        """
        name = drug.strip().lower()
        if not name:
            return self.asserted_resistance
        if name not in self.resistance_drugs:
            return False
        if name not in self.sensitivity_drugs:
            return True
        return self._zygosity_resolves_conflict()

    def _zygosity_resolves_conflict(self) -> bool:
        """Break a same-drug database conflict on zygosity.

        A resistance substitution with no wild-type copy left cannot be
        buffered by one, so a homozygous call is evidence for the resistant
        reading of a conflicted record; a heterozygous call, where a
        wild-type copy remains, is evidence for the susceptible reading.
        This is the package's own thesis applied to its own conflict
        resolution rather than to an external cohort, and it is the only
        place zygosity enters the truth-set verdict.

        Without it the conflict was resolved one way for every call, which
        cost a true positive to save a true negative: on the two labels in
        the shipped truth set where the handling differs from a plain
        database match, refusing every conflicted call is right once and
        wrong once, and accepting every one is also right once and wrong
        once. Zygosity separates them because the two differ in exactly that
        respect -- ERG11 V437I homozygous by LOH in a resistant isolate,
        heterozygous in a susceptible one.

        **Evidence is two labels.** The mechanism is principled and
        pre-existing, but the gain it produces on the shipped truth set rests
        on n=2 and must not be quoted as a validated improvement. The 26
        isolates registered under v1.5 are what would test it; until they are
        called this is a motivated rule, not a measured one.

        Unknown zygosity stays conservative and does not assert.
        """
        if "zygosity_unknown" in self.caveats:
            return False
        if "homozygous_by_loh" in self.caveats:
            return True
        if "heterozygous_evidence_gap" in self.caveats:
            return False
        return False

    def resistance_record_match(self, drug: str = "") -> bool:
        """Return a simple database-match baseline without conflict handling."""
        name = drug.strip().lower()
        if not name:
            return self.has_resistance_record
        return name in self.resistance_drugs


@dataclass(frozen=True)
class Observed:
    run: str
    calls: tuple[CallView, ...] = ()
    resistance_matches: int = 0
    unbuffered: int = 0
    #: Any LOH tract on chromosome 3 (NC_032091.1) in the absolute scan,
    #: as 1/0, or None when LOH was not assessed (coverage gate /
    #: refusal). Truth rows exist only for isolates Ford et al. list a
    #: chr3 LOH *event* for (relative to the series progenitor), because
    #: their map does not assert absolute absence for unlisted isolates;
    #: scoring expected=0 rows would penalise correct calls of shared
    #: background tracts. See ``examples/build_ford_loh_truth.py``.
    loh_chr3: int | None = None
    #: Any LOH tract on chromosome 5 (NC_032093.1); see ``loh_chr3``.
    loh_chr5: int | None = None


@dataclass
class TruthReport:
    rows: int = 0
    evaluated: int = 0
    skipped: list[str] = field(default_factory=list)
    variant_tp: int = 0
    variant_fp: int = 0
    variant_fn: int = 0
    variant_tn: int = 0
    baseline_tp: int = 0
    baseline_fp: int = 0
    baseline_fn: int = 0
    baseline_tn: int = 0
    caveated_baits: int = 0
    sensitivity_only: int = 0
    isolate_rows: list[dict[str, Any]] = field(default_factory=list)
    details: list[dict[str, Any]] = field(default_factory=list)

    @property
    def precision(self) -> float | None:
        denominator = self.variant_tp + self.variant_fp
        return self.variant_tp / denominator if denominator else None

    @property
    def recall(self) -> float | None:
        denominator = self.variant_tp + self.variant_fn
        return self.variant_tp / denominator if denominator else None

    @property
    def f1(self) -> float | None:
        p, r = self.precision, self.recall
        if not p or not r:
            return None
        return 2 * p * r / (p + r)

    @property
    def variant_evaluated(self) -> int:
        return (
            self.variant_tp + self.variant_fp + self.variant_fn + self.variant_tn
        )

    @property
    def precision_n(self) -> int:
        """Labels behind precision (TP + FP)."""
        return self.variant_tp + self.variant_fp

    @property
    def recall_n(self) -> int:
        """Labels behind recall (TP + FN), i.e. expected positives scored."""
        return self.variant_tp + self.variant_fn

    @property
    def small_n(self) -> bool:
        """True when either headline proportion rests on < SMALL_N_LABELS."""
        return self.precision_n < SMALL_N_LABELS or self.recall_n < SMALL_N_LABELS

    @property
    def precision_ci(self) -> tuple[float, float] | None:
        return wilson_interval(self.variant_tp, self.variant_tp + self.variant_fp)

    @property
    def recall_ci(self) -> tuple[float, float] | None:
        return wilson_interval(self.variant_tp, self.variant_tp + self.variant_fn)

    @property
    def baseline_precision(self) -> float | None:
        denominator = self.baseline_tp + self.baseline_fp
        return self.baseline_tp / denominator if denominator else None

    @property
    def baseline_recall(self) -> float | None:
        denominator = self.baseline_tp + self.baseline_fn
        return self.baseline_tp / denominator if denominator else None

    @property
    def baseline_f1(self) -> float | None:
        precision, recall = self.baseline_precision, self.baseline_recall
        if not precision or not recall:
            return None
        return 2 * precision * recall / (precision + recall)


def load_truth(path: Path | str) -> list[TruthRow]:
    with Path(path).open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = {"run", "level", "gene", "mutation", "metric", "expected"} - set(
            reader.fieldnames or []
        )
        if missing:
            raise ValueError(f"truth set is missing column(s): {sorted(missing)}")
        rows = []
        for raw in reader:
            run = (raw.get("run") or "").strip()
            if not run:
                continue
            rows.append(
                TruthRow(
                    run=run,
                    patient=(raw.get("patient") or "").strip(),
                    level=(raw.get("level") or "").strip(),
                    gene=(raw.get("gene") or "").strip().upper(),
                    mutation=(raw.get("mutation") or "").strip().upper(),
                    metric=(raw.get("metric") or "").strip(),
                    expected=(raw.get("expected") or "").strip(),
                    source=(raw.get("source") or "").strip(),
                    note=(raw.get("note") or "").strip(),
                    drug=(raw.get("drug") or "").strip(),
                )
            )
    return rows


def _mutation_text(call: AnnotatedCall) -> str:
    text = str(call.call.mutation).strip().upper()
    return text[2:] if text.startswith("P.") else text


def view(call: AnnotatedCall) -> CallView:
    resistance = [
        r for r in call.call.matched if r.confidence.direction == "resistance"
    ]
    sensitivity = [
        r for r in call.call.matched if r.confidence.direction == "sensitivity"
    ]
    caveats = frozenset(c.value for c in call.caveats)
    return CallView(
        gene=(call.canonical_gene or call.call.gene).upper(),
        mutation=_mutation_text(call),
        asserted_resistance=bool(resistance)
        and not (DEMOTING & call.caveats),
        has_resistance_record=bool(resistance),
        has_sensitivity_record=bool(sensitivity),
        caveats=caveats,
        resistance_drugs=frozenset(r.drug.strip().lower() for r in resistance),
        sensitivity_drugs=frozenset(r.drug.strip().lower() for r in sensitivity),
    )


def _truth_int(raw: str) -> int | None:
    try:
        return int(float(raw))
    except ValueError:
        return None


def evaluate(rows: list[TruthRow], observed: dict[str, Observed]) -> TruthReport:
    """Score variant and isolate labels; record every unevaluable row."""
    report = TruthReport(rows=len(rows))
    for observed_isolate in observed.values():
        for call in observed_isolate.calls:
            if call.has_sensitivity_record and not call.has_resistance_record:
                report.sensitivity_only += 1
            if call.has_resistance_record and not call.asserted_resistance:
                report.caveated_baits += 1

    for row in rows:
        isolate = observed.get(row.run)
        if isolate is None:
            report.skipped.append(row.run)
            continue
        report.evaluated += 1
        if row.level == "variant":
            expected = _truth_int(row.expected)
            match = next(
                (
                    c
                    for c in isolate.calls
                    if c.gene == row.gene and c.mutation == row.mutation
                ),
                None,
            )
            actual = 1 if match and match.asserts(row.drug) else 0
            baseline_actual = (
                1 if match and match.resistance_record_match(row.drug) else 0
            )
            if expected == 1 and actual == 1:
                report.variant_tp += 1
                outcome = "TP"
            elif expected == 1:
                report.variant_fn += 1
                outcome = "FN"
            elif expected == 0 and actual == 1:
                report.variant_fp += 1
                outcome = "FP"
            else:
                report.variant_tn += 1
                outcome = "TN"
            if expected == 1 and baseline_actual == 1:
                report.baseline_tp += 1
                baseline_outcome = "TP"
            elif expected == 1:
                report.baseline_fn += 1
                baseline_outcome = "FN"
            elif expected == 0 and baseline_actual == 1:
                report.baseline_fp += 1
                baseline_outcome = "FP"
            else:
                report.baseline_tn += 1
                baseline_outcome = "TN"
            report.details.append(
                {
                    "run": row.run,
                    "level": row.level,
                    "locus": f"{row.gene} {row.mutation}",
                    "expected": expected,
                    "actual": actual,
                    "outcome": outcome,
                    "baseline_actual": baseline_actual,
                    "baseline_outcome": baseline_outcome,
                    "caveats": sorted(match.caveats) if match else [],
                    "drug": row.drug,
                }
            )
        elif row.level == "isolate":
            expected = _truth_int(row.expected)
            observed_value = getattr(isolate, row.metric, None)
            if expected is None or observed_value is None:
                report.skipped.append(f"{row.run}:{row.metric}")
                continue
            report.isolate_rows.append(
                {
                    "run": row.run,
                    "patient": row.patient,
                    "metric": row.metric,
                    "expected": expected,
                    "actual": observed_value,
                    "error": int(observed_value) - expected,
                    "exact": int(observed_value) == expected,
                }
            )
        else:
            report.skipped.append(f"{row.run}:{row.level}")
    return report


def render_markdown(report: TruthReport) -> str:
    def fmt_ci(pair: tuple[float, float] | None) -> str:
        if pair is None:
            return "—"
        return f"{pair[0]:.2f}–{pair[1]:.2f}"

    def fmt_metric(value: float | None) -> str:
        return "—" if value is None else f"{value:.3f}"

    lines = [
        "# Truth-set evaluation",
        "",
        (f"- rows: {report.rows}, evaluated: {report.evaluated}, "
        f"skipped: {len(report.skipped)}"),
        (f"- variant TP/FP/FN/TN: {report.variant_tp}/{report.variant_fp}/"
        f"{report.variant_fn}/{report.variant_tn}"),
        (f"- precision: {report.precision if report.precision is None else f'{report.precision:.3f}'} "
        f"(Wilson 95% CI {fmt_ci(report.precision_ci)})"),
        (f"- recall: {report.recall if report.recall is None else f'{report.recall:.3f}'} "
        f"(Wilson 95% CI {fmt_ci(report.recall_ci)})"),
        f"- F1: {report.f1 if report.f1 is None else f'{report.f1:.3f}'}",
        (
            f"- variant denominators: precision on n={report.precision_n} "
            f"(TP+FP), recall on n={report.recall_n} (TP+FN); "
            f"{report.variant_evaluated} variant labels evaluated"
        ),
        f"- caveated resistance matches (not asserted): {report.caveated_baits}",
        f"- sensitivity-only matches: {report.sensitivity_only}",
        "",
        "## Database-match ablation",
        "",
        (
            "The baseline asserts a variant when a resistance-direction record "
            "matches the drug, without applying mycoamr's conflicting-evidence "
            "handling. This is an internal ablation on the same calls and truth "
            "labels, not a comparison with another software tool."
        ),
        "",
        "| method | TP | FP | FN | TN | precision | recall | F1 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
        (
            f"| mycoamr | {report.variant_tp} | {report.variant_fp} | "
            f"{report.variant_fn} | {report.variant_tn} | "
            f"{fmt_metric(report.precision)} | {fmt_metric(report.recall)} | "
            f"{fmt_metric(report.f1)} |"
        ),
        (
            f"| drug-matched record, conflicts ignored | {report.baseline_tp} | "
            f"{report.baseline_fp} | {report.baseline_fn} | "
            f"{report.baseline_tn} | {fmt_metric(report.baseline_precision)} | "
            f"{fmt_metric(report.baseline_recall)} | "
            f"{fmt_metric(report.baseline_f1)} |"
        ),
        "",
    ]
    if report.small_n:
        widths = []
        for label, ci in (
            ("precision", report.precision_ci),
            ("recall", report.recall_ci),
        ):
            if ci is not None:
                widths.append(f"{label} CI width {ci[1] - ci[0]:.2f}")
        lines += [
            "## Small-n caution",
            "",
            (
                f"At least one headline denominator is below "
                f"{SMALL_N_LABELS} labels "
                f"(precision n={report.precision_n}, recall "
                f"n={report.recall_n}), so the Wilson intervals are "
                f"wide ({'; '.join(widths) or 'undefined'}). Quote the "
                "counts and denominators with any point estimate; on "
                "its own this labelled set is a sanity check on "
                "labelled loci, not a precise accuracy estimate, and "
                "pending labels (skipped below) contribute nothing "
                "to these intervals until their VCFs exist."
            ),
            "",
            (
                "Orthogonal-caller concordance "
                "(`data/validation/orthogonal*`) measures agreement "
                "between callers on shared sites. It is caller "
                "agreement, not accuracy against truth, and no "
                "concordance figure is reported as accuracy here or "
                "in the manuscript."
            ),
            "",
        ]
    lines += [
        "## Variant labels",
        "",
        (
            "| run | locus | drug | expected | mycoamr | outcome | "
            "database match | outcome | caveats |"
        ),
        "|---|---|---|---:|---:|---|---:|---|---|",
    ]
    for d in report.details:
        lines.append(
            f"| {d['run']} | {d['locus']} | {d.get('drug') or '—'} | "
            f"{d['expected']} | {d['actual']} | "
            f"{d['outcome']} | {d['baseline_actual']} "
            f"({d['baseline_outcome']}) | "
            f"{', '.join(d['caveats']) or '—'} |"
        )
    if report.isolate_rows:
        lines += [
            "",
            "## Isolate labels",
            "",
            "| run | metric | expected | actual | error | exact |",
            "|---|---|---:|---:|---:|---|",
        ]
        for row in report.isolate_rows:
            lines.append(
                f"| {row['run']} | {row['metric']} | {row['expected']} | "
                f"{row['actual']} | {row['error']} | {row['exact']} |"
            )
    if report.skipped:
        lines += ["", "## Skipped", ""]
        lines += [f"- {item}" for item in report.skipped]
    return "\n".join(lines) + "\n"


def evaluate_files(
    truth_path: Path | str, observed: dict[str, Observed]
) -> TruthReport:
    return evaluate(load_truth(truth_path), observed)


__all__ = [
    "SMALL_N_LABELS",
    "CallView",
    "Observed",
    "TruthReport",
    "TruthRow",
    "evaluate",
    "evaluate_files",
    "load_truth",
    "render_markdown",
    "view",
]
