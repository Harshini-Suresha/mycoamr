"""FungAMR adapter.

Bédard et al. 2025, *Nature Microbiology*, doi:10.1038/s41564-025-02084-7.
Distributed from ``github.com/Landrylab/FungAMR``.

**Licensing shapes this module.** FungAMR is CC BY-NC-ND 4.0. The
NoDerivatives term means a transformed copy must not be redistributed, so
nothing here writes a normalised dump into the package or into any shared
location. The file is fetched once into the user's own cache directory,
unmodified, and all normalisation happens in memory at load time.
"""

from __future__ import annotations

import csv
import urllib.request
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

from platformdirs import user_cache_dir

from mycoamr.databases.notation import parse_mutation_field
from mycoamr.model import Confidence, MutationType, ResistanceRecord

#: Pinned release. FungAMR ships dated files; pinning keeps results
#: reproducible and makes a database update an explicit, visible change.
RELEASE = "FungAMR_070425"

SOURCE_URL = (
    f"https://raw.githubusercontent.com/Landrylab/FungAMR/main/{RELEASE}.tsv"
)

CITATION = (
    "Bédard et al. 2025, Nature Microbiology, doi:10.1038/s41564-025-02084-7"
)

LICENSE = "CC BY-NC-ND 4.0"

#: The file's column names, verbatim. They are inconsistently styled — some
#: spaced, some snake_case, one carrying a conditional phrase — so the mapping
#: is written out rather than derived.
COLUMNS = {
    "species": "species",
    "gene": "gene or protein name",
    "drug": "drug",
    "mutation": "mutation",
    "confidence": "confidence score",
    "mutation_type": "mutation_type",
    "composition": "mutation_composition",
    "pubmed_id": "pubmedid",
    "mic": "MIC",
    "clinical_outcome": "clinical_outcome",
    "species_synonyms": "species_synonyms",
    "record_id": "ID",
}


@dataclass(frozen=True)
class LoadReport:
    """What happened during a load. Returned alongside the records.

    Skipped rows are counted rather than silently dropped: a loader that
    quietly discards 3% of its input while reporting success is exactly the
    kind of invisible analytical choice this package exists to surface.
    """

    total_rows: int
    loaded: int
    skipped_no_confidence: int
    skipped_unparseable: int

    @property
    def skipped(self) -> int:
        return self.skipped_no_confidence + self.skipped_unparseable


def cache_path(release: str = RELEASE) -> Path:
    """Where the unmodified upstream file is kept, in the user's own cache."""
    return Path(user_cache_dir("mycoamr")) / f"{release}.tsv"


def fetch(release: str = RELEASE, force: bool = False) -> Path:
    """Download the upstream file if it is not already cached.

    The file is stored byte-for-byte as published. No derived copy is created
    on disk, which is what CC BY-NC-ND requires.
    """
    dest = cache_path(release)
    if dest.exists() and not force:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    url = SOURCE_URL if release == RELEASE else SOURCE_URL.replace(RELEASE, release)
    with urllib.request.urlopen(url) as resp, dest.open("wb") as fh:  # noqa: S310
        fh.write(resp.read())
    return dest


def _parse_confidence(raw: str) -> Confidence | None:
    """Parse the signed confidence score.

    Returns ``None`` for the single ``nan`` row rather than guessing a value.
    """
    raw = (raw or "").strip()
    if not raw or raw.lower() == "nan":
        return None
    try:
        score = int(float(raw))
    except ValueError:
        return None
    try:
        return Confidence(score)
    except ValueError:
        return None


def _parse_mutation_type(raw: str) -> MutationType:
    try:
        return MutationType(raw.strip())
    except ValueError:
        return MutationType.OTHER


def iter_records(
    path: Path | str | None = None,
    release: str = RELEASE,
) -> Iterator[tuple[ResistanceRecord, ...]]:
    """Yield one tuple of records per source row.

    A row describing mutations in several genes produces several records —
    one per gene — which is why this yields tuples rather than single records.
    """
    path = Path(path) if path is not None else fetch(release)
    csv.field_size_limit(10_000_000)

    with Path(path).open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            confidence = _parse_confidence(row.get(COLUMNS["confidence"], ""))
            if confidence is None:
                continue
            try:
                groups = parse_mutation_field(
                    row.get(COLUMNS["mutation"], ""),
                    row.get(COLUMNS["gene"], ""),
                    row.get(COLUMNS["composition"]),
                )
            except ValueError:
                continue

            species = (row.get(COLUMNS["species"]) or "").strip()
            drug = (row.get(COLUMNS["drug"]) or "").strip()
            mut_type = _parse_mutation_type(row.get(COLUMNS["mutation_type"], ""))

            yield tuple(
                ResistanceRecord(
                    species=species,
                    gene=group.gene,
                    drug=drug,
                    mutation=mutation,
                    co_mutations=tuple(
                        str(m) for m in group.mutations if m is not mutation
                    ),
                    mutation_type=mut_type,
                    confidence=confidence,
                    source_db="fungamr",
                    pubmed_id=(row.get(COLUMNS["pubmed_id"]) or "").strip() or None,
                    mic=(row.get(COLUMNS["mic"]) or "").strip() or None,
                    clinical_outcome=(
                        row.get(COLUMNS["clinical_outcome"]) or ""
                    ).strip()
                    or None,
                    record_id=(row.get(COLUMNS["record_id"]) or "").strip() or None,
                )
                for group in groups
                for mutation in group.mutations
            )


def load(
    path: Path | str | None = None,
    release: str = RELEASE,
) -> tuple[list[ResistanceRecord], LoadReport]:
    """Load FungAMR into normalised records.

    Returns:
        The records, and a :class:`LoadReport` describing what was skipped.
    """
    path = Path(path) if path is not None else fetch(release)
    csv.field_size_limit(10_000_000)

    records: list[ResistanceRecord] = []
    total = loaded = no_conf = unparseable = 0

    with Path(path).open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            total += 1
            confidence = _parse_confidence(row.get(COLUMNS["confidence"], ""))
            if confidence is None:
                no_conf += 1
                continue
            try:
                groups = parse_mutation_field(
                    row.get(COLUMNS["mutation"], ""),
                    row.get(COLUMNS["gene"], ""),
                    row.get(COLUMNS["composition"]),
                )
            except ValueError:
                unparseable += 1
                continue

            species = (row.get(COLUMNS["species"]) or "").strip()
            drug = (row.get(COLUMNS["drug"]) or "").strip()
            mut_type = _parse_mutation_type(row.get(COLUMNS["mutation_type"], ""))
            loaded += 1

            for group in groups:
                for mutation in group.mutations:
                    records.append(
                        ResistanceRecord(
                            species=species,
                            gene=group.gene,
                            drug=drug,
                            mutation=mutation,
                            co_mutations=tuple(
                                str(m) for m in group.mutations if m is not mutation
                            ),
                            mutation_type=mut_type,
                            confidence=confidence,
                            source_db="fungamr",
                            pubmed_id=(row.get(COLUMNS["pubmed_id"]) or "").strip()
                            or None,
                            mic=(row.get(COLUMNS["mic"]) or "").strip() or None,
                            clinical_outcome=(
                                row.get(COLUMNS["clinical_outcome"]) or ""
                            ).strip()
                            or None,
                            record_id=(row.get(COLUMNS["record_id"]) or "").strip()
                            or None,
                        )
                    )

    return records, LoadReport(total, loaded, no_conf, unparseable)
