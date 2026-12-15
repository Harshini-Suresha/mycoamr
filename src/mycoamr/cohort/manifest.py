"""The cohort manifest, and the rule that picks a series' endpoints.

The endpoint rule is part of the pre-registration, not a convenience: with
many isolates tied at the same MIC, choosing "the later one" by eye after
seeing its LOH would bias the result. The rule here is fixed and mechanical.
"""

from __future__ import annotations

import csv
import itertools
from dataclasses import dataclass
from pathlib import Path

#: Columns the manifest must provide. Extra columns are ignored.
REQUIRED = ("run_accession", "isolate", "patient", "fluconazole_mic_ug_ml")


@dataclass(frozen=True)
class Isolate:
    """One sequenced isolate and its phenotype."""

    run: str
    isolate: str
    patient: str
    mic: float | None
    mic_raw: str = ""
    mic_source: str = ""
    caution: str = ""

    @property
    def isolate_number(self) -> int:
        """Numeric isolate id for the tie-break, or a large sentinel."""
        try:
            return int(self.isolate)
        except ValueError:
            return 10**9


@dataclass(frozen=True)
class Series:
    """A patient's isolates, with the two pre-specified endpoints."""

    patient: str
    isolates: tuple[Isolate, ...]

    @property
    def with_mic(self) -> tuple[Isolate, ...]:
        return tuple(i for i in self.isolates if i.mic is not None)

    @property
    def baseline(self) -> Isolate | None:
        """Lowest MIC; ties broken by the lowest isolate number."""
        usable = self.with_mic
        if len(usable) < 2:
            return None
        return min(usable, key=lambda i: (i.mic, i.isolate_number))

    @property
    def endpoint(self) -> Isolate | None:
        """Highest MIC; ties broken by the highest isolate number."""
        usable = self.with_mic
        if len(usable) < 2:
            return None
        return max(usable, key=lambda i: (i.mic, i.isolate_number))

    @property
    def mic_fold_change(self) -> float | None:
        before, after = self.baseline, self.endpoint
        if before is None or after is None:
            return None
        if not before.mic or not after.mic:
            return None
        return after.mic / before.mic

    @property
    def in_mic_order(self) -> tuple[Isolate, ...]:
        """Isolates with a numeric MIC, in MIC order (ties: isolate number).

        This is the only ordering the manifest supports: it has no
        collection dates. It is the order behind :meth:`mic_rank`, the
        mixed-model timepoint and the post hoc consecutive-pair
        sensitivity, so all three stay on the same axis.
        """
        return tuple(
            sorted(self.with_mic, key=lambda i: (i.mic, i.isolate_number))
        )

    def consecutive_pairs(self) -> tuple[tuple[Isolate, Isolate], ...]:
        """Adjacent isolates in MIC order: ``(first, second), (second, third)``.

        Adjacency is defined on the isolates with a numeric MIC. An
        isolate without an MIC is not in the chain (its fold change
        cannot be formed), and a pair is still a pair of neighbours in
        this order even when a VCF is later found missing — the caller
        decides completeness, this method only fixes the ordering.
        """
        return tuple(itertools.pairwise(self.in_mic_order))

    def mic_rank(self, isolate: Isolate) -> int | None:
        """0-based rank of an isolate's MIC within the series.

        The manifest has no collection dates, so the pre-registered
        "collection/MIC order" reduces to this: MIC order, ties by isolate
        number. The analysis report says so; it is not a substitute for a
        real time axis and is not used to choose endpoints.
        """
        for rank, candidate in enumerate(self.in_mic_order):
            if candidate.run == isolate.run:
                return rank
        return None


def _mic(raw: str) -> float | None:
    text = (raw or "").strip()
    if not text:
        return None
    text = text.replace(",", ".")
    if text[0] in "<>=":
        text = text[1:]
    try:
        return float(text)
    except ValueError:
        return None


def load_manifest(path: Path | str) -> list[Isolate]:
    """Read the cohort TSV, refusing duplicate runs and missing columns."""
    with Path(path).open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = reader.fieldnames or []
        missing = [c for c in REQUIRED if c not in fields]
        if missing:
            raise ValueError(f"manifest is missing column(s): {', '.join(missing)}")
        isolates: list[Isolate] = []
        seen: set[str] = set()
        for row in reader:
            run = (row.get("run_accession") or "").strip()
            if not run:
                continue
            if run in seen:
                raise ValueError(f"duplicate run accession: {run}")
            seen.add(run)
            isolated = Isolate(
                run=run,
                isolate=(row.get("isolate") or "").strip(),
                patient=(row.get("patient") or "").strip(),
                mic=_mic(row.get("fluconazole_mic_ug_ml") or ""),
                mic_raw=(row.get("fluconazole_mic_ug_ml") or "").strip(),
                mic_source=(row.get("mic_source") or "").strip(),
                caution=(row.get("caution") or "").strip(),
            )
            isolates.append(isolated)
    return isolates


def series(isolates: list[Isolate], min_isolates: int = 2) -> list[Series]:
    """Group by patient, returning only patients with enough isolates.

    A patient with one isolate has no within-patient change and cannot enter
    a paired analysis; they are returned by :func:`singletons` instead of
    being silently discarded.
    """
    by_patient: dict[str, list[Isolate]] = {}
    for isolate in isolates:
        by_patient.setdefault(isolate.patient, []).append(isolate)
    return [
        Series(patient=patient, isolates=tuple(members))
        for patient, members in sorted(by_patient.items())
        if len(members) >= min_isolates
    ]


def singletons(isolates: list[Isolate]) -> list[Isolate]:
    """Isolates whose patient contributes only one genome."""
    counts: dict[str, int] = {}
    for isolate in isolates:
        counts[isolate.patient] = counts.get(isolate.patient, 0) + 1
    return [i for i in isolates if counts[i.patient] == 1]
