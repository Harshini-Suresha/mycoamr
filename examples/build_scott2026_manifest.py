"""Build the Scott et al. 2026 cohort manifest from Supplementary Table S1.

Source: ``data/scott2026/supplementary/media-1.xlsx`` (Supplement 1 of the
Scott et al. bioRxiv preprint, PMC12636581, downloaded from Europe PMC;
the published version is *Microbial Genomics* 2026, doi:10.1099/mgen.0.001659,
BioProject PRJNA1068683). Table S1 joins each SRA run to its isolate/case
label, fluconazole MIC50, supra-MIC growth (SMG), coverage and
heterozygosity, so no manual transcription is needed. Values are copied
as recorded, with two recorded cautions: a trailing ``#`` in some MIC
cells (kept numeric here, flagged), and isolate 120's SMG value (556,
on a different scale from every other row; rank-based analyses are
unaffected, the value itself is not interpreted).

The XLSX is parsed with the standard library only (zip + XML), so this
script adds no dependency.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import pathlib
import re
import xml.etree.ElementTree as ET
import zipfile

NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def _col_index(cell_ref: str) -> int:
    letters = re.match(r"[A-Z]+", cell_ref)
    assert letters is not None
    idx = 0
    for ch in letters.group(0):
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


def read_xlsx_sheet(path: pathlib.Path, sheet: str = "Table S1") -> list[list[str]]:
    with zipfile.ZipFile(path) as zf:
        shared: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", NS):
                shared.append("".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")))

        workbook = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rel_map = {
            r.get("Id"): r.get("Target")
            for r in rels
            if r.get("Id") and r.get("Target")
        }
        target = None
        for sh in workbook.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}sheet"):
            if sh.get("name") == sheet:
                rid = sh.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
                target = rel_map[rid]
                break
        if target is None:
            raise ValueError(f"sheet {sheet!r} not found in {path}")
        if not target.startswith("xl/"):
            target = "xl/" + target.lstrip("/").removeprefix("xl/")
        sheet_root = ET.fromstring(zf.read(target))

    rows: list[list[str]] = []
    for row_el in sheet_root.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}row"):
        values: dict[int, str] = {}
        for cell in row_el.findall("m:c", NS):
            ref = cell.get("r", "")
            if not ref:
                continue
            idx = _col_index(ref)
            kind = cell.get("t")
            value_el = cell.find("m:v", NS)
            if kind == "inlineStr":
                value = "".join(
                    t.text or ""
                    for t in cell.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")
                )
            elif value_el is None or value_el.text is None:
                value = ""
            elif kind == "s":
                value = shared[int(value_el.text)]
            else:
                value = value_el.text
            values[idx] = value
        if values:
            width = max(values) + 1
            rows.append([values.get(i, "") for i in range(width)])
    return rows


def clean_number(raw: str) -> tuple[str, bool]:
    """Return (numeric text without trailing '#', had_hash)."""
    text = raw.strip()
    had_hash = text.endswith("#")
    return text.rstrip("#").strip(), had_hash


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--xlsx",
        type=pathlib.Path,
        default=pathlib.Path("data/scott2026/supplementary/media-1.xlsx"),
    )
    parser.add_argument(
        "--out",
        type=pathlib.Path,
        default=pathlib.Path("data/scott2026_cohort.tsv"),
    )
    args = parser.parse_args()

    digest = hashlib.sha256(args.xlsx.read_bytes()).hexdigest()
    rows = read_xlsx_sheet(args.xlsx)
    header = rows[1]
    idx = {name: header.index(name) for name in header if name}

    fields = [
        "run_accession",
        "isolate_label",
        "case",
        "relative_day",
        "study_code",
        "fluconazole_mic50_mg_l",
        "caution",
        "mean_flc_smg",
        "smg_caution",
        "mean_coverage_x",
        "genome_heterozygosity_pct",
        "chr1_heterozygosity_pct",
        "chr3_heterozygosity_pct",
        "chr4_heterozygosity_pct",
        "bioproject",
        "source",
        "source_xlsx_sha256",
    ]
    out_rows = []
    for row in rows[2:]:
        run = row[idx["SRA Run Accession"]].strip() if len(row) > idx["SRA Run Accession"] else ""
        if not run.startswith("SRR"):
            continue
        isolate = row[idx["Isolate*"]].strip()
        case = isolate.split("-")[0]
        mic, mic_hash = clean_number(row[idx["FLC MIC50, mg/L*"]])
        smg_raw = row[idx["Mean FLC SMG*"]].strip()
        smg = "" if smg_raw == "NA" else smg_raw
        cautions = []
        if mic_hash:
            cautions.append("mic_cell_trailing_hash_in_source")
        if isolate == "120":
            cautions.append("smg_scale_anomaly_see_manifest_builder")
        if smg_raw == "NA":
            cautions.append("smg_not_assayed_in_source")
        out_rows.append(
            {
                "run_accession": run,
                "isolate_label": isolate,
                "case": case,
                "relative_day": row[idx["Relative day of collection*"]].strip(),
                "study_code": row[idx["Study code*"]].strip(),
                "fluconazole_mic50_mg_l": mic,
                "caution": ";".join(cautions),
                "mean_flc_smg": smg,
                "smg_caution": "scale_anomaly" if isolate == "120" else "",
                "mean_coverage_x": row[idx["Mean sequencing coverage (x)"]].strip(),
                "genome_heterozygosity_pct": row[idx["Genome heterozygosity, %"]].strip(),
                "chr1_heterozygosity_pct": row[idx["Chr1 heterozygosity, %"]].strip(),
                "chr3_heterozygosity_pct": row[idx["Chr3 heterozygosity, %"]].strip(),
                "chr4_heterozygosity_pct": row[idx["Chr4 heterozygosity, %"]].strip(),
                "bioproject": "PRJNA1068683",
                "source": "Scott et al. 2026 Suppl Table S1 (PMC12636581 media-1.xlsx; doi:10.1099/mgen.0.001659)",
                "source_xlsx_sha256": digest,
            }
        )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)
    print(f"wrote {len(out_rows)} rows to {args.out} (xlsx sha256 {digest[:16]}...)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
