"""Mine one more cohort by joining FungAMR to ENA (improvement item 5).

``STRATEGY.md`` §4a sized this route in words: 31,300 FungAMR rows carry a
numeric MIC, 6,031 of those also carry a strain identifier, 1,093 are
*C. albicans* across 49 papers and 290 distinct strains, and joining those
strains to ENA *C. albicans* WGS runs matched only about 30 strains — most
of the archive being SC5314. This script performs that join for real,
classifies every match, and tests the only property that would make the
result usable as a cohort for the serial-isolate design: a matched strain
with **two or more runs and two or more distinct MICs for the same drug**
(a series), as opposed to a singleton isolate with one MIC (cross-sectional,
confounded by strain background — the design §4a rejects).

Runs are matched on the ENA run's ``strain`` field **and** its
``sample_alias`` field (`match_route` per row). The alias route matters:
Gong et al. 2023 (PRJNA689765, 370 runs) and the Sanglard-lab GWAS
(PRJNA1264048) store the paper's isolate codes only in ``sample_alias`` —
the strain-field-only join misses them entirely. Conversely, the GWAS
study labels its runs' strain field ``SC5314`` even where the alias is a
clinical DSY code; the alias, when it matches the FungAMR token, wins.

Classifications, assigned in this order:

- ``placeholder`` — the FungAMR strain token is not an identifier at all
  (``ND``, ``Variable``, ``Various``, ``.``, ``6 isolates``, …). Never matched.
- ``reference_sc5314`` — the normalised token is SC5314 or an SC5314
  derivative (``SC5314 (RRMH2)``, ``SC5314 + Mutant allele``). Excluded: the
  reference strain is the mapping target, not an isolate.
- ``ford_overlap`` — the matched ENA run is already in
  ``data/ford2015_cohort.tsv``. Not new data.
- ``ambiguous_numeric_label`` — a ≤2-digit pure-numeric token (``8``,
  ``14``, …), a pure-numeric token matched only via ``sample_alias``, or a
  generic one-letter-one-digit token (``P4``). Such labels collide across
  unrelated studies — Goldman 2004's Brazilian/AIDS isolates (``8``,
  ``14``, ``19``, …) are not PRJNA991137's vulvovaginal isolates numbered
  1–24 — so a string match is not evidence the same isolate was sequenced.
- ``candidate_new`` — a distinctive token matching an ENA WGS run and not
  already in the Ford cohort.

This script also writes ``data/coste2007_cohort.tsv``: Coste et al. 2007
(PMC2043391, Tables 1–2) describe five groups of *related* clinical
isolates (susceptible progenitor + azole-resistant derivatives, TAC1 LOH
mechanisms). Their DSY codes are transcribed there with fluconazole MICs
and joined to ENA runs by ``sample_alias`` — a group-level series that
the per-token test above cannot see (each isolate is its own token).

Licensing: FungAMR is CC BY-NC-ND 4.0 (see
``mycoamr.databases.fungamr``). The raw file is read from the user's own
cache, unmodified. The manifest written here contains only the join facts
needed to audit it (run accessions, strain labels, record IDs, PubMed IDs,
drugs, MIC values) — not a normalised redistributable copy of FungAMR.
Cite Bédard et al. 2025, doi:10.1038/s41564-025-02084-7, for any use.

ENA is queried live (taxon 5476, ``library_strategy="WGS"``, the same
filter behind §4a's "4,729 WGS runs") unless ``--ena-tsv`` supplies a
previously fetched ENA report with the same columns, which is how the
tests run offline.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

from mycoamr.databases import fungamr

ENA_BASE = "https://www.ebi.ac.uk/ena/portal/api/search"
ENA_QUERY = 'tax_eq(5476) AND library_strategy="WGS"'
ENA_FIELDS = [
    "run_accession",
    "strain",
    "sample_accession",
    "sample_alias",
    "study_accession",
    "scientific_name",
    "library_layout",
    "read_count",
    "base_count",
    "instrument_platform",
]

_NUMBER_RE = re.compile(r"[0-9]+(?:\.[0-9]+)?")
_MIC_RE = re.compile(
    r"^\s*(?P<censor>[><≥≤]+)?\s*(?P<value>[0-9]+(?:\.[0-9]+)?)\s*(?P<unit>\S+)?"
)
_PLACEHOLDER_RE = re.compile(
    r"^(?:\.|nd|nan|n/a|na|unknown|variable|various|not indicated|patient"
    r"|\d+\s+isolates|transformant\s+\d+)$",
    re.IGNORECASE,
)


def has_numeric_mic(raw: str) -> bool:
    """True if the MIC field contains a number anywhere.

    This is the §4a counting rule, reproduced exactly: it counts
    ``16 µg/mL``, ``>32 µg/mL`` and ``1 µg/mL (in RPMI), 0.5 …`` alike,
    which is how 31,300 is obtained from ``FungAMR_070425.tsv``.
    """
    return _NUMBER_RE.search(raw or "") is not None


def parse_mic(raw: str) -> dict[str, object]:
    """Parse the first MIC value, its censoring prefix and unit."""
    match = _MIC_RE.match(raw or "")
    if match is None:
        return {"value": None, "censor": "", "unit": "", "multi_value": False}
    values = _NUMBER_RE.findall(raw)
    return {
        "value": float(match.group("value")),
        "censor": match.group("censor") or "",
        "unit": (match.group("unit") or "").strip("(),"),
        "multi_value": len(values) > 1,
    }


def strain_key(token: str) -> str:
    """Normalised join key: uppercase, alphanumerics only.

    ``ATCC90029`` and ENA's ``ATCC 90029`` therefore share a key, as do
    the case-variant FungAMR tokens ``CA10`` and ``Ca10``.
    """
    return re.sub(r"[^A-Z0-9]", "", token.upper())


def split_strain_tokens(raw: str) -> list[str]:
    """Split a FungAMR ``strain_ID`` cell into individual strain tokens."""
    return [t.strip() for t in (raw or "").split(",") if t.strip()]


def is_placeholder(token: str) -> bool:
    return bool(_PLACEHOLDER_RE.match(token.strip()))


def is_sc5314_family(token: str) -> bool:
    return strain_key(token).startswith("SC5314")


def is_ambiguous_numeric(token: str) -> bool:
    """≤2-digit all-numeric labels collide across studies."""
    stripped = token.strip()
    return stripped.isdigit() and len(stripped) <= 2


def is_pure_numeric(token: str) -> bool:
    return token.strip().isdigit()


def is_generic_short(token: str) -> bool:
    """One letter + one digit after normalisation (``P 4`` → ``P4``)."""
    return re.fullmatch(r"[A-Z][0-9]", strain_key(token)) is not None


def load_fungamr_c_albicans(path: Path) -> dict:
    """Load the §4a FungAMR subset: numeric MIC + strain id, *C. albicans*.

    Returns sizing counters (reproducing §4a's 31,300 / 6,031 / 1,093 /
    290 / 49 on the pinned release) and, per normalised strain key, the
    raw tokens and source rows contributing to it.
    """
    total = numeric_mic = with_strain = 0
    ca_rows: list[dict[str, str]] = []
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            total += 1
            if not has_numeric_mic(row.get("MIC", "")):
                continue
            numeric_mic += 1
            strain = (row.get("strain_ID") or "").strip()
            if not strain or strain.lower() == "nan":
                continue
            with_strain += 1
            if (row.get("species") or "").strip().lower() == "candida albicans":
                ca_rows.append(row)

    by_key: dict[str, dict[str, object]] = {}
    for row in ca_rows:
        for token in split_strain_tokens(row.get("strain_ID", "")):
            entry = by_key.setdefault(
                strain_key(token),
                {"tokens": set(), "rows": []},
            )
            entry["tokens"].add(token)  # type: ignore[attr-defined]
            entry["rows"].append(row)  # type: ignore[attr-defined]

    return {
        "total_rows": total,
        "numeric_mic_rows": numeric_mic,
        "numeric_mic_with_strain_rows": with_strain,
        "c_albicans_rows": len(ca_rows),
        "c_albicans_raw_strain_ids": len({r["strain_ID"].strip() for r in ca_rows}),
        "c_albicans_pubmed_ids": len({r["pubmedid"].strip() for r in ca_rows}),
        "c_albicans_split_tokens": len(
            {t for r in ca_rows for t in split_strain_tokens(r["strain_ID"])}
        ),
        "by_key": by_key,
    }


def load_ena_runs(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fetch_ena_runs() -> tuple[list[dict[str, str]], str]:
    """Fetch *C. albicans* WGS read runs from ENA. Returns (rows, URL)."""
    params = {
        "result": "read_run",
        "query": ENA_QUERY,
        "fields": ",".join(ENA_FIELDS),
        "limit": "10000",
        "format": "tsv",
    }
    url = f"{ENA_BASE}?{urllib.parse.urlencode(params)}"
    with urllib.request.urlopen(url) as resp:
        text = resp.read().decode("utf-8")
    rows = list(csv.DictReader(text.splitlines(), delimiter="\t"))
    return rows, url


def load_run_accessions(path: Path, column: str = "run_accession") -> set[str]:
    if not path.exists():
        return set()
    with path.open(newline="", encoding="utf-8") as fh:
        return {row[column].strip() for row in csv.DictReader(fh, delimiter="\t")}


def _mic_summary(rows: list[dict[str, str]]) -> str:
    """Compact per-drug MIC list, e.g. ``Fluconazole:>64 µg/mL``."""
    parts: dict[str, list[str]] = defaultdict(list)
    for row in rows:
        parsed = parse_mic(row.get("MIC", ""))
        if parsed["value"] is None:
            # e.g. "Selection coefficient = -0.01": numeric (§4a counting
            # rule) but not an MIC value; keep it visible, don't invent one.
            label = f"unparsed:{row.get('MIC', '').strip()}"
        else:
            label = f"{parsed['censor']}{parsed['value']:g} {parsed['unit']}".strip()
        if parsed["multi_value"]:
            label += " (multi-value in source)"
        parts[row.get("drug", "").strip()].append(label)
    return "; ".join(
        f"{drug}:" + ",".join(sorted(set(labels)))
        for drug, labels in sorted(parts.items())
    )


def _distinct_mics_per_drug(rows: list[dict[str, str]]) -> dict[str, set[float]]:
    per_drug: dict[str, set[float]] = defaultdict(set)
    for row in rows:
        parsed = parse_mic(row.get("MIC", ""))
        if parsed["value"] is not None:
            per_drug[row.get("drug", "").strip()].add(parsed["value"])  # type: ignore[arg-type]
    return per_drug


def build_manifest(
    fungamr_path: Path,
    ena_runs: list[dict[str, str]],
    *,
    ford_runs: set[str],
) -> tuple[list[dict[str, str]], dict[str, object]]:
    """Join FungAMR *C. albicans* strains to ENA WGS runs by normalised key."""
    fung = load_fungamr_c_albicans(fungamr_path)
    by_key: dict[str, dict[str, object]] = fung.pop("by_key")  # type: ignore[assignment]

    # Index runs by normalised strain field and by normalised sample
    # alias separately; a run matching both is reported once (route=both).
    ena_by_key: dict[str, dict[str, list[dict[str, str]]]] = defaultdict(
        lambda: {"strain": [], "sample_alias": []}
    )
    for run in ena_runs:
        label = (run.get("strain") or "").strip()
        if label:
            ena_by_key[strain_key(label)]["strain"].append(run)
        alias = (run.get("sample_alias") or "").strip()
        if alias:
            ena_by_key[strain_key(alias)]["sample_alias"].append(run)

    manifest: list[dict[str, str]] = []
    matched_keys: set[str] = set()
    placeholder_keys = {
        k for k in by_key if all(is_placeholder(t) for t in by_key[k]["tokens"])
    }  # type: ignore[arg-type]

    # A run whose sample_alias matches a non-SC5314 FungAMR token is
    # claimed by that identity — even if its strain field says SC5314
    # (the Sanglard GWAS study does exactly this). Claimed runs must not
    # also appear as reference_sc5314 rows under the SC5314 key.
    alias_claimed: set[str] = set()
    for key, routes in ena_by_key.items():
        if key in by_key and key not in placeholder_keys and not is_sc5314_family(key):
            alias_claimed.update(
                r["run_accession"].strip() for r in routes["sample_alias"]
            )

    for key in sorted(by_key):
        if key in placeholder_keys or key not in ena_by_key:
            continue
        matched_keys.add(key)
        entry = by_key[key]
        rows: list[dict[str, str]] = entry["rows"]  # type: ignore[assignment]
        tokens = sorted(entry["tokens"])  # type: ignore[arg-type]
        per_drug = _distinct_mics_per_drug(rows)
        # The reference strain trivially has many runs and MICs; it is the
        # mapping target, never a serial candidate.
        # merge the two routes, remembering which matched
        runs_by_accession: dict[str, tuple[dict[str, str], set[str]]] = {}
        for route in ("strain", "sample_alias"):
            for run in ena_by_key[key][route]:
                acc = run["run_accession"].strip()
                if is_sc5314_family(key) and acc in alias_claimed:
                    continue
                if acc in runs_by_accession:
                    runs_by_accession[acc][1].add(route)
                else:
                    runs_by_accession[acc] = (run, {route})
        serial_candidate = (
            not is_sc5314_family(tokens[0])
            and len(runs_by_accession) >= 2
            and any(len(values) >= 2 for values in per_drug.values())
        )
        for run, routes in runs_by_accession.values():
            match_route = "+".join(sorted(routes))
            cautions: list[str] = []
            if is_sc5314_family(tokens[0]):
                classification = "reference_sc5314"
                cautions.append("sc5314_reference_family_excluded")
            elif run["run_accession"].strip() in ford_runs:
                classification = "ford_overlap"
                cautions.append("run_already_in_ford2015_cohort")
            elif (
                all(is_ambiguous_numeric(t) for t in tokens)
                or all(is_generic_short(t) for t in tokens)
                or (
                    routes == {"sample_alias"}
                    and all(is_pure_numeric(t) for t in tokens)
                )
            ):
                classification = "ambiguous_numeric_label"
                cautions.append(
                    "numeric_or_generic_label_collides_across_studies_unverified"
                )
            else:
                classification = "candidate_new"
            if routes == {"sample_alias"}:
                cautions.append("matched_via_sample_alias_not_strain_field")
            if is_sc5314_family(run.get("strain", "")) and not is_sc5314_family(
                tokens[0]
            ):
                cautions.append(
                    "ena_strain_field_is_sc5314_but_sample_alias_matches_token"
                )
            if (
                classification == "reference_sc5314"
                and (run.get("sample_alias") or "").strip()
                and strain_key(run["sample_alias"]) != key
            ):
                cautions.append("sample_alias_differs_from_strain_field")
            if len(tokens) > 1:
                cautions.append("multiple_fungamr_token_spellings_same_key")
            if run.get("library_layout", "").strip() != "PAIRED":
                cautions.append("not_paired_layout")
            if run.get("instrument_platform", "").strip() != "ILLUMINA":
                cautions.append("not_illumina_platform")
            if any(parse_mic(r.get("MIC", ""))["multi_value"] for r in rows):
                cautions.append("mic_multi_value_in_source")
            manifest.append(
                {
                    "run_accession": run["run_accession"].strip(),
                    "ena_strain_label": run.get("strain", "").strip(),
                    "ena_sample_alias": run.get("sample_alias", "").strip(),
                    "match_route": match_route,
                    "strain_key": key,
                    "fungamr_strain_tokens": ";".join(tokens),
                    "classification": classification,
                    "caution": ";".join(cautions),
                    "study_accession": run.get("study_accession", "").strip(),
                    "library_layout": run.get("library_layout", "").strip(),
                    "instrument_platform": run.get("instrument_platform", "").strip(),
                    "base_count": run.get("base_count", "").strip(),
                    "fungamr_record_ids": ";".join(
                        sorted({r.get("ID", "").strip() for r in rows})
                    ),
                    "pubmed_ids": ";".join(
                        sorted({r.get("pubmedid", "").strip() for r in rows})
                    ),
                    "drugs": ";".join(
                        sorted({r.get("drug", "").strip() for r in rows})
                    ),
                    "mic_summary": _mic_summary(rows),
                    "serial_series_candidate": "true" if serial_candidate else "false",
                }
            )

    manifest.sort(
        key=lambda r: (r["classification"], r["strain_key"], r["run_accession"])
    )
    fung["ena_wgs_runs"] = len(ena_runs)
    fung["ena_wgs_sc5314_exact_runs"] = sum(
        1 for r in ena_runs if (r.get("strain") or "").strip() == "SC5314"
    )
    fung["fungamr_placeholder_keys"] = len(placeholder_keys)
    fung["matched_strain_keys"] = len(matched_keys)
    fung["matched_runs"] = len(manifest)
    counts = Counter(r["classification"] for r in manifest)
    fung["classification_run_counts"] = dict(sorted(counts.items()))
    fung["classification_key_counts"] = {
        cls: len({r["strain_key"] for r in manifest if r["classification"] == cls})
        for cls in sorted(counts)
    }
    fung["serial_series_candidates"] = sorted(
        {r["strain_key"] for r in manifest if r["serial_series_candidate"] == "true"}
    )
    fung["candidate_new_studies"] = sorted(
        {
            r["study_accession"]
            for r in manifest
            if r["classification"] == "candidate_new"
        }
    )
    fung["match_route_counts"] = dict(
        sorted(Counter(r["match_route"] for r in manifest).items())
    )
    return manifest, fung


# Coste et al. 2007 (Eukaryot Cell, doi:10.1128/ec.00151-07; PMC2043391),
# Tables 1-2: five groups of related clinical isolates. Within each
# group the first strain listed is the azole-susceptible progenitor and
# the others are resistant derivatives. TAC1/ERG11 columns are the
# paper's stated mechanisms, transcribed only where the table is explicit.
COSTE_GROUPS: list[dict[str, str]] = [
    # group, dsy, alternate label, FLC MIC (µg/mL) as printed, role, origin/ref, TAC1, ERG11
    {
        "group": "A",
        "strain": "DSY731",
        "alt": "",
        "mic": "0.125",
        "role": "susceptible",
        "origin": "CHUV",
        "tac1": "wild_type",
        "erg11": "",
    },
    {
        "group": "A",
        "strain": "DSY732",
        "alt": "",
        "mic": "16",
        "role": "resistant",
        "origin": "CHUV",
        "tac1": "hyperactive_dM677",
        "erg11": "",
    },
    {
        "group": "A",
        "strain": "DSY735",
        "alt": "",
        "mic": "32",
        "role": "resistant",
        "origin": "CHUV",
        "tac1": "hyperactive_dM677",
        "erg11": "",
    },
    {
        "group": "B",
        "strain": "DSY347",
        "alt": "C33",
        "mic": "0.25",
        "role": "susceptible",
        "origin": "CHUV",
        "tac1": "wild_type",
        "erg11": "",
    },
    {
        "group": "B",
        "strain": "DSY348",
        "alt": "C82",
        "mic": "16",
        "role": "resistant",
        "origin": "CHUV",
        "tac1": "hyperactive_A736V",
        "erg11": "S405F",
    },
    {
        "group": "B",
        "strain": "DSY289",
        "alt": "C26",
        "mic": ">128",
        "role": "resistant",
        "origin": "CHUV",
        "tac1": "hyperactive_A736V",
        "erg11": "S405F,Y132H",
    },
    {
        "group": "C",
        "strain": "DSY2321",
        "alt": "",
        "mic": "0.25",
        "role": "susceptible",
        "origin": "CHUV",
        "tac1": "wild_type",
        "erg11": "S405F",
    },
    {
        "group": "C",
        "strain": "DSY2322",
        "alt": "",
        "mic": "16",
        "role": "resistant",
        "origin": "CHUV",
        "tac1": "hyperactive_G980E",
        "erg11": "S405F",
    },
    {
        "group": "C",
        "strain": "DSY2323",
        "alt": "",
        "mic": "32",
        "role": "resistant",
        "origin": "CHUV",
        "tac1": "hyperactive_G980E",
        "erg11": "S405F",
    },
    {
        "group": "D",
        "strain": "DSY3534",
        "alt": "isolate1",
        "mic": "0.125",
        "role": "susceptible",
        "origin": "ref56",
        "tac1": "wild_type",
        "erg11": "",
    },
    {
        "group": "D",
        "strain": "DSY3548",
        "alt": "isolate16",
        "mic": "64",
        "role": "resistant",
        "origin": "ref56",
        "tac1": "hyperactive_A736V+_dL962-N969",
        "erg11": "R467K",
    },
    {
        "group": "D",
        "strain": "DSY3549",
        "alt": "isolate17",
        "mic": "64",
        "role": "resistant",
        "origin": "ref56",
        "tac1": "hyperactive_A736V+_dL962-N969",
        "erg11": "R467K",
    },
    {
        "group": "E",
        "strain": "DSY3553",
        "alt": "T118",
        "mic": "0.125",
        "role": "susceptible",
        "origin": "ref12",
        "tac1": "wild_type",
        "erg11": "",
    },
    {
        "group": "E",
        "strain": "DSY3565",
        "alt": "D8-168",
        "mic": "4",
        "role": "resistant",
        "origin": "ref12",
        "tac1": "hyperactive_T225A",
        "erg11": "",
    },
    {
        "group": "E",
        "strain": "DSY3554",
        "alt": "D8-330",
        "mic": "4",
        "role": "resistant",
        "origin": "ref12",
        "tac1": "hyperactive_T225A",
        "erg11": "",
    },
]

COSTE_FIELDS = [
    "group",
    "strain_dsy",
    "alternate_label",
    "role",
    "fluconazole_mic_ug_ml",
    "mic_source",
    "origin_or_reference",
    "tac1",
    "erg11_mutation",
    "run_accession",
    "study_accession",
    "ena_sample_alias",
    "library_layout",
    "instrument_platform",
    "base_count",
    "caution",
]


def build_coste_manifest(ena_runs: list[dict[str, str]]) -> list[dict[str, str]]:
    """Coste 2007 groups joined to ENA WGS runs by ``sample_alias``."""
    by_alias: dict[str, dict[str, str]] = {}
    for run in ena_runs:
        alias = (run.get("sample_alias") or "").strip()
        if alias:
            by_alias[strain_key(alias)] = run

    rows: list[dict[str, str]] = []
    for entry in COSTE_GROUPS:
        run = by_alias.get(strain_key(entry["strain"]))
        cautions: list[str] = []
        if run is None:
            cautions.append("no_ena_wgs_run_found_by_sample_alias_2026-12-15")
        row = {
            "group": entry["group"],
            "strain_dsy": entry["strain"],
            "alternate_label": entry["alt"],
            "role": entry["role"],
            "fluconazole_mic_ug_ml": entry["mic"],
            "mic_source": "Coste et al. 2007 Table 2 (PMC2043391)",
            "origin_or_reference": entry["origin"],
            "tac1": entry["tac1"],
            "erg11_mutation": entry["erg11"],
            "run_accession": run["run_accession"].strip() if run else "",
            "study_accession": run.get("study_accession", "").strip() if run else "",
            "ena_sample_alias": run.get("sample_alias", "").strip() if run else "",
            "library_layout": run.get("library_layout", "").strip() if run else "",
            "instrument_platform": run.get("instrument_platform", "").strip()
            if run
            else "",
            "base_count": run.get("base_count", "").strip() if run else "",
            "caution": ";".join(cautions),
        }
        rows.append(row)
    return rows


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


MANIFEST_FIELDS = [
    "run_accession",
    "ena_strain_label",
    "ena_sample_alias",
    "match_route",
    "strain_key",
    "fungamr_strain_tokens",
    "classification",
    "caution",
    "study_accession",
    "library_layout",
    "instrument_platform",
    "base_count",
    "fungamr_record_ids",
    "pubmed_ids",
    "drugs",
    "mic_summary",
    "serial_series_candidate",
]


def render_markdown(summary: dict[str, object]) -> str:
    counts = summary["classification_run_counts"]  # type: ignore[assignment]
    keys = summary["classification_key_counts"]  # type: ignore[assignment]
    serial = summary["serial_series_candidates"]
    new_studies = ", ".join(summary["candidate_new_studies"])  # type: ignore[arg-type]
    coste_complete = summary.get("coste_complete_groups", [])
    coste_with_runs = summary.get("coste_isolates_with_runs", 0)
    verdict = (
        "At the per-token level no strain is a serial candidate (≥2 runs "
        "and ≥2 distinct MICs for one drug): each matched isolate has one "
        "run and one MIC per drug. **At the group level the route is "
        "positive.** Coste et al. 2007 describe five groups of related "
        "clinical isolates; "
        f"{coste_with_runs} of their 15 isolates have ENA WGS runs "
        f"(complete groups: {', '.join(coste_complete) if coste_complete else 'none'}), "
        "in PRJNA1264048 under their DSY sample aliases (the runs' ENA "
        "strain field misleadingly reads SC5314). Groups A–C are usable "
        "susceptible→resistant related-isolate series with fluconazole "
        "MICs from the paper (Table 2) — see `data/coste2007_cohort.tsv`. "
        "Groups D and E have no ENA WGS run under their DSY codes. "
        "The remaining genuinely new matches (Gong 2023 F-codes in "
        "PRJNA689765; AMS/ATCC singletons) are cross-sectional."
        if not serial
        else f"Serial-series candidates found: {', '.join(serial)}."
    )
    return (
        f"""# FungAMR↔ENA cohort mining (improvement item 5)

Source: FungAMR `{fungamr.RELEASE}` (Bédard et al. 2025,
doi:10.1038/s41564-025-02084-7; CC BY-NC-ND 4.0 — this report and the
manifest contain only join facts: run accessions, strain labels, record
IDs, PubMed IDs, drugs and MIC values) joined to ENA
*Candida albicans* (taxon 5476) `library_strategy="WGS"` read runs.
Fetched {summary["fetched_at"]}.

## §4a sizing, reproduced on the pinned release

| quantity | §4a (Dec 2026) | this run |
|---|---:|---:|
| FungAMR rows | 35,792 | {summary["total_rows"]:,} |
| rows with a numeric MIC (any number in field) | 31,300 | {summary["numeric_mic_rows"]:,} |
| … also with a strain identifier | 6,031 | {summary["numeric_mic_with_strain_rows"]:,} |
| … *C. albicans* | 1,093 | {summary["c_albicans_rows"]:,} |
| distinct raw `strain_ID` values (*C. albicans*) | 290 | {summary["c_albicans_raw_strain_ids"]:,} |
| distinct papers (*C. albicans*) | 49 | {summary["c_albicans_pubmed_ids"]:,} |
| ENA *C. albicans* WGS runs | 4,729 | {summary["ena_wgs_runs"]:,} |
| … with ENA strain exactly `SC5314` | 1,259 | {summary["ena_wgs_sc5314_exact_runs"]:,} |

ENA counts drift between snapshots (reclassified/submitted runs); the
FungAMR side reproduces exactly because the release is pinned.

## Join result

{summary["matched_runs"]:,} ENA runs matched {summary["matched_strain_keys"]:,}
normalised strain keys ({summary["fungamr_placeholder_keys"]} placeholder
keys such as `ND`/`Variable` were never candidates):

| classification | strain keys | runs |
|---|---:|---:|
"""
        + "".join(
            f"| {cls} | {keys.get(cls, 0)} | {counts.get(cls, 0)} |\n"
            for cls in sorted(counts)
        )
        + f"""
- `reference_sc5314` — excluded; the mapping reference, not an isolate.
- `ford_overlap` — runs already in `data/ford2015_cohort.tsv` (the FungAMR
  rows for these strains come from Perea et al. 2001, whose isolate
  numbers Ford et al. later sequenced). Not new data.
- `ambiguous_numeric_label` — ≤2-digit numeric tokens, pure-numeric
  tokens matched only via `sample_alias`, or generic `P4`-style tokens.
  Verified as collisions, not matches: Goldman 2004's isolates are from
  Brazilian AIDS patients and Desnos-Ollivier 2008's from the French
  reference centre, whereas PRJNA991137's numbered isolates are from a
  vulvovaginal-recurrence study. Excluded.
- `candidate_new` — distinctive tokens with an ENA WGS run, not in Ford
  (studies: {new_studies or "none"}). Includes `sample_alias`-only
  matches such as Gong 2023's F-codes (PRJNA689765 — the same paper as
  the FungAMR rows) and Coste 2007's DSY732/DSY735.

## Serial-series assessment

A serial candidate needs ≥2 ENA runs for one strain key **and** ≥2
distinct MICs for the same drug in FungAMR. Candidates:
{", ".join(serial) if serial else "none"}.

{verdict}

Also note Siikala et al. 2010 (PMID 20876623): FungAMR itself encodes a
serial cohort (`Patient1_2001`→`Patient1_2004`, Patient2/4/5/6/7/8
series with MICs), but no ENA runs exist under those labels — serial in
the database, unsequenced in the archive. The Coste groups below are
the sequenced counterpart.

Per-run detail, cautions (non-paired/non-Illumina, multi-value MICs,
strain-field/sample-alias disagreements) and FungAMR provenance are in
`data/fungamr_ena_cohort.tsv`; Coste et al. 2007 groups with MICs are
in `data/coste2007_cohort.tsv`.

## Reproduce

```bash
python examples/build_fungamr_ena_cohort.py
# offline, from a saved ENA report:
python examples/build_fungamr_ena_cohort.py --ena-tsv PATH
```

FungAMR SHA-256: `{summary["fungamr_sha256"]}`
ENA query: `{summary["ena_query"]}` ({summary["ena_source"]})
"""
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fungamr", type=Path, default=None)
    parser.add_argument("--ena-tsv", type=Path, default=None)
    parser.add_argument(
        "--ford-manifest",
        type=Path,
        default=Path("data/ford2015_cohort.tsv"),
    )
    parser.add_argument("--out", type=Path, default=Path("data/fungamr_ena_cohort.tsv"))
    parser.add_argument(
        "--report",
        type=Path,
        default=Path("data/validation/fungamr_ena_cohort.md"),
    )
    parser.add_argument(
        "--summary-json",
        type=Path,
        default=Path("data/validation/fungamr_ena_cohort.json"),
    )
    parser.add_argument(
        "--coste-out", type=Path, default=Path("data/coste2007_cohort.tsv")
    )
    args = parser.parse_args()

    fungamr_path = args.fungamr or fungamr.fetch()
    if args.ena_tsv:
        ena_runs = load_ena_runs(args.ena_tsv)
        ena_source = f"--ena-tsv {args.ena_tsv} (sha256 {_sha256(args.ena_tsv)[:16]}…)"
        ena_url = ENA_QUERY
    else:
        ena_runs, ena_url = fetch_ena_runs()
        ena_source = "fetched live from ENA portal API"

    ford_runs = load_run_accessions(args.ford_manifest)
    manifest, summary = build_manifest(fungamr_path, ena_runs, ford_runs=ford_runs)
    coste_rows = build_coste_manifest(ena_runs)
    coste_by_group: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in coste_rows:
        coste_by_group[row["group"]].append(row)
    summary["coste_isolates_with_runs"] = sum(
        1 for r in coste_rows if r["run_accession"]
    )
    summary["coste_complete_groups"] = sorted(
        g for g, rows in coste_by_group.items() if all(r["run_accession"] for r in rows)
    )
    summary.update(
        {
            "fetched_at": datetime.now(timezone.utc).date().isoformat(),
            "fungamr_sha256": _sha256(fungamr_path),
            "fungamr_release": fungamr.RELEASE,
            "ena_query": ena_url,
            "ena_source": ena_source,
            "ford_manifest": args.ford_manifest.as_posix(),
            "ford_runs_indexed": len(ford_runs),
        }
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=MANIFEST_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest)
    args.coste_out.parent.mkdir(parents=True, exist_ok=True)
    with args.coste_out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=COSTE_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(coste_rows)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(render_markdown(summary), encoding="utf-8")
    args.summary_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(render_markdown(summary))
    print(f"wrote {args.out}, {args.coste_out}, {args.report} and {args.summary_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
