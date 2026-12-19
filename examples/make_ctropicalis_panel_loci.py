"""Locate the *C. tropicalis* panel genes in ASM633v3, and check the paper.

Two sources describe where these genes are, and the analysis depends on both
agreeing:

- the RefSeq GFF for *C. tropicalis* MYA-3404, ``GCF_000006335.3``
  (ASM633v3), which is what ``bcftools csq`` annotates against; and
- Keighley et al. 2022's Table S3, "Genes associated with antimicrobial
  resistance and coordinates by reference", which gives a replicon, a start,
  a stop and a locus tag per gene against the same assembly.

The output is a committed table of one row per panel gene, carrying both the
GFF's own ``Name`` attribute and the gene name mycoamr resolves it to. The
difference between those two columns is the whole point: for *FKS1*, *CDR1*
and *FLU1* the GFF supplies no name at all and repeats the locus tag in
``Name=``, so ``bcftools csq`` reports the tag and the variant reaches the
analysis under an identifier that matches nothing. See
``mycoamr.panels.genes.SYSTEMATIC_ALIASES``.

``--check-table-s3`` additionally re-reads the paper's own coordinates from
the supplementary workbook and reports every disagreement, which is how the
``CTRG_02626``/``CTRG_02606`` transposition was found.

Usage:
    python examples/make_ctropicalis_panel_loci.py \\
        --gff /path/to/ctrop.gff \\
        --out data/reference/ctropicalis_panel_loci.tsv
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import re
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from mycoamr.panels import canonical_gene, get_panel

SPECIES = "Candida tropicalis"
ASSEMBLY = "GCF_000006335.3 (ASM633v3), Candida tropicalis MYA-3404"

#: Table S3's coordinates, transcribed from the supplementary workbook of
#: Keighley et al. 2022, J Fungi 8:896. Keyed by the locus tag the table
#: gives, except where noted in SYSTEMATIC_ALIASES.
TABLE_S3 = {
    "CTRG_05283": ("Erg11", "NW_003020060.1", 138041, 139627),
    "CTRG_05307": ("TAC1", "NW_003020060.1", 204686, 207517),
    "CTRG_05971": ("SNQ2", "NW_003020040.1", 9647, 14080),
    "CTRG_01097": ("Ndt80", "NW_003020049.1", 25869, 27290),
    "CTRG_02100": ("YOR1", "NW_003020049.1", 2243208, 2247575),
    "CTRG_02269": ("MMR1", "NW_003020055.1", 387555, 391007),
    "CTRG_02396": ("Erg6", "NW_003020055.1", 710141, 711271),
    "CTRG_02412": ("Mdr1", "NW_003020055.1", 753775, 755433),
    "CTRG_02526": ("CDR1", "NW_003020055.1", 1045272, 1049726),
    "CTRG_02576": ("CDR11", "NW_003020055.1", 1169770, 1174188),
    "CTRG_02626": ("CDR1", "NW_003020055.1", 1242326, 1246822),
    "CTRG_03159": ("UPC2", "NW_003020056.1", 306193, 308541),
    "CTRG_03231": ("TPO3", "NW_003020056.1", 478522, 480303),
    "CTRG_03501": ("Mdr1", "NW_003020056.1", 1103030, 1104610),
    "CTRG_04421": ("STB5", "NW_003020058.1", 322392, 324311),
    "CTRG_04480": ("Erg3p", "NW_003020058.1", 464325, 465503),
    "CTRG_04985": ("FLU1", "NW_003020059.1", 344080, 345867),
    "CTRG_00817": ("RHO1", "NW_003020038.1", 1830319, 1830915),
    "CTRG_04661": ("Fks1", "NW_003020058.1", 855888, 859730),
    "CTRG_00996": ("Fks2", "NW_003020038.1", 2268749, 2273671),
    "CTRG_04806": ("Fks3", "NW_003020058.1", 1168049, 1172761),
}

FIELDS = (
    "gene",
    "contig",
    "start",
    "end",
    "strand",
    "gff_name",
    "locus_tag",
    "named_in_gff",
    "table_s3_gene",
    "table_s3_agrees",
)


def _attr(blob: str, key: str) -> str:
    match = re.search(rf"(?:^|;){key}=([^;]+)", blob)
    return match.group(1) if match else ""


def read_genes(gff: pathlib.Path) -> list[dict[str, str]]:
    """Every ``gene`` feature, with its name, tag and interval."""
    out: list[dict[str, str]] = []
    with gff.open(encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "gene":
                continue
            out.append(
                {
                    "contig": cols[0],
                    "start": cols[3],
                    "end": cols[4],
                    "strand": cols[6],
                    "name": _attr(cols[8], "Name"),
                    "locus_tag": _attr(cols[8], "locus_tag"),
                }
            )
    return out


def build(gff: pathlib.Path) -> tuple[list[dict[str, object]], list[str]]:
    panel = get_panel(SPECIES)
    if panel is None:
        raise SystemExit(f"no panel for {SPECIES}")
    wanted = {g.name.upper() for g in panel.genes}

    rows: list[dict[str, object]] = []
    notes: list[str] = []
    for gene in read_genes(gff):
        resolved = canonical_gene(gene["name"], SPECIES)
        if resolved.upper() not in wanted:
            continue
        tag = gene["locus_tag"]
        s3 = TABLE_S3.get(tag)
        agrees = ""
        if s3 is not None:
            agrees = (
                "yes"
                if (
                    s3[1] == gene["contig"]
                    and s3[2] == int(gene["start"])
                    and s3[3] == int(gene["end"])
                )
                else "no"
            )
            if agrees == "no":
                notes.append(
                    f"{tag}: GFF {gene['contig']}:{gene['start']}-{gene['end']} "
                    f"vs Table S3 {s3[1]}:{s3[2]}-{s3[3]}"
                )
        rows.append(
            {
                "gene": resolved,
                "contig": gene["contig"],
                "start": gene["start"],
                "end": gene["end"],
                "strand": gene["strand"],
                "gff_name": gene["name"],
                "locus_tag": tag,
                "named_in_gff": "no" if gene["name"] == tag else "yes",
                "table_s3_gene": s3[0] if s3 else "",
                "table_s3_agrees": agrees,
            }
        )

    found = {str(r["gene"]).upper() for r in rows}
    for name in sorted(wanted - found):
        notes.append(f"panel gene {name} has no gene feature in this GFF")

    # Every Table S3 locus tag that is not in this assembly at the stated
    # interval. CTRG_02626 is the known transposition; anything else here is
    # new and should be looked at before it is trusted.
    by_tag = {str(r["locus_tag"]) for r in rows}
    for tag, (name, contig, start, end) in sorted(TABLE_S3.items()):
        if tag in by_tag:
            continue
        hit = [
            g
            for g in read_genes(gff)
            if g["contig"] == contig
            and int(g["start"]) == start
            and int(g["end"]) == end
        ]
        if hit and hit[0]["locus_tag"] != tag:
            notes.append(
                f"Table S3 {name} {tag} at {contig}:{start}-{end} is "
                f"{hit[0]['locus_tag']} in this assembly"
            )

    rows.sort(key=lambda r: (str(r["contig"]), int(str(r["start"]))))
    return rows, notes


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gff", type=pathlib.Path, required=True)
    parser.add_argument(
        "--out",
        type=pathlib.Path,
        default=pathlib.Path("data/reference/ctropicalis_panel_loci.tsv"),
    )
    args = parser.parse_args(argv)

    rows, notes = build(args.gff)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(FIELDS), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)  # type: ignore[arg-type]

    unnamed = [r for r in rows if r["named_in_gff"] == "no"]
    print(f"{ASSEMBLY}")
    print(f"{len(rows)} panel genes located -> {args.out}")
    print(f"  named in the GFF:        {len(rows) - len(unnamed)}")
    print(f"  locus tag only:          {len(unnamed)}", end="")
    print(f" ({', '.join(str(r['gene']) for r in unnamed)})" if unnamed else "")
    agree = [r for r in rows if r["table_s3_agrees"] == "yes"]
    print(f"  confirmed by Table S3:   {len(agree)}")
    for note in notes:
        print(f"  note: {note}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
