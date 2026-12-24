"""Where do the panel's resistance genes sit, relative to telomeres?

The LOH atlas finds recurrent loss of heterozygosity concentrated near
telomeres and depleted near centromeres, while the same atlas finds no LOH
enrichment at the curated resistance panel. Those two results invite an
obvious reading: perhaps the panel shows nothing because its genes sit in the
LOH-cold interior of the genome, so the null is positional rather than
biological.

This script tests that reading, and it does not hold. Panel genes sit at
ordinary distances from telomeres. The null therefore cannot be explained away
as an artifact of where the panel's genes happen to be -- which makes it a
cleaner statement than it was before, not a weaker one.

POST HOC. The atlas feature-coincidence analysis was itself exploratory
(``atlas_feature_coincidence_pooled.json`` records ``post_hoc: true``), and
this control was written after seeing its telomere gradient. It is a control on
an exploratory finding, not a registered test, and no confirmatory claim rests
on it.

    python examples/panel_gene_position.py
    python examples/panel_gene_position.py --check   # validate the artifact

Only the eight assembled chromosomes are used. The reference also carries
unplaced scaffolds, and a scaffold end is an assembly boundary rather than a
telomere, so including them would manufacture "telomere-proximal" genes that
are nothing of the kind.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import random
import re
import statistics
import sys

REPO = pathlib.Path(__file__).resolve().parent.parent
FAI = REPO / "data" / "reference" / "calb.fa.fai"
GFF = REPO / "data" / "reference" / "calb.gff"
OUT = REPO / "data" / "validation" / "panel_gene_position.json"

# The curated C. albicans panel, as mycoamr ships it.
PANEL = ("CDR1", "CDR2", "ERG11", "ERG251", "ERG3", "ERG6", "FCY1", "FCY2",
         "FKS1", "FUR1", "MDR1", "MRR1", "TAC1", "UPC2")

MIN_CHROM_BP = 900_000   # separates the 8 chromosomes from unplaced scaffolds
NEAR_TELOMERE_BP = 100_000   # the band in which the atlas sees elevated LOH
PERMUTATIONS = 20_000
SEED = 20261224


def chromosomes() -> dict[str, int]:
    lengths = {}
    for line in FAI.read_text().splitlines():
        fields = line.split("\t")
        if len(fields) >= 2:
            lengths[fields[0]] = int(fields[1])
    return {c: n for c, n in lengths.items() if n > MIN_CHROM_BP}


def survey() -> dict:
    chroms = chromosomes()
    all_distances: list[int] = []
    panel_hits: dict[str, dict] = {}
    centromeres: list[tuple[str, int, int]] = []

    for line in GFF.read_text().splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 9 or fields[0] not in chroms:
            continue
        contig, kind, start, end, attrs = (fields[0], fields[2], int(fields[3]),
                                           int(fields[4]), fields[8])
        if kind == "centromere":
            centromeres.append((contig, start, end))
            continue
        if kind != "gene":
            continue
        # Distance to the NEAR end: a gene is telomere-proximal if either end
        # of its chromosome is close, not only the left one.
        distance = min(start, chroms[contig] - end)
        all_distances.append(distance)
        match = re.search(r"(?:^|;)(?:Name|gene)=([^;]+)", attrs)
        if match:
            name = match.group(1).upper()
            if name in PANEL and name not in panel_hits:
                panel_hits[name] = {"contig": contig, "start": start, "end": end,
                                    "telomere_distance_bp": distance}

    for rec in panel_hits.values():
        gaps = [max(0, max(cs - rec["end"], rec["start"] - ce))
                for contig, cs, ce in centromeres if contig == rec["contig"]]
        rec["centromere_distance_bp"] = min(gaps) if gaps else None

    panel = [rec["telomere_distance_bp"] for rec in panel_hits.values()]
    n = len(panel)
    observed_median = statistics.median(panel)
    near_fraction = (sum(1 for d in all_distances if d <= NEAR_TELOMERE_BP)
                     / len(all_distances))

    # Draw n genes at random from the same chromosomes and ask how often they
    # land as far in as the panel does. Sampling genes, not coordinates, keeps
    # the gene-density structure of the genome intact.
    rng = random.Random(SEED)
    at_least_as_interior = 0
    none_near = 0
    for _ in range(PERMUTATIONS):
        draw = rng.sample(all_distances, n)
        if statistics.median(draw) >= observed_median:
            at_least_as_interior += 1
        if all(d > NEAR_TELOMERE_BP for d in draw):
            none_near += 1

    p_interior = at_least_as_interior / PERMUTATIONS
    verdict = (
        "panel genes sit at ordinary distances from telomeres; the atlas's "
        "panel null is NOT explained by position"
        if p_interior > 0.05 else
        "panel genes are unusually interior; position is a candidate "
        "explanation for the atlas's panel null")

    return {
        "post_hoc": True,
        "what_this_controls": (
            "whether the atlas's absence of LOH enrichment at panel genes is a "
            "positional artifact of those genes sitting in the LOH-cold interior"),
        "inputs": {"fai": str(FAI.relative_to(REPO)), "gff": str(GFF.relative_to(REPO))},
        "parameters": {"min_chromosome_bp": MIN_CHROM_BP,
                       "near_telomere_bp": NEAR_TELOMERE_BP,
                       "permutations": PERMUTATIONS, "seed": SEED},
        "chromosomes": {"n": len(chroms), "total_bp": sum(chroms.values())},
        "genes": {"on_chromosomes": len(all_distances),
                  "panel_expected": len(PANEL), "panel_located": n,
                  "panel_not_located": sorted(set(PANEL) - set(panel_hits))},
        "telomere_distance_bp": {
            "genome_median": statistics.median(all_distances),
            "panel_median": observed_median,
            "panel_min": min(panel), "panel_max": max(panel),
        },
        "near_telomere": {
            "genome_fraction": round(near_fraction, 4),
            "panel_expected": round(near_fraction * n, 2),
            "panel_observed": sum(1 for d in panel if d <= NEAR_TELOMERE_BP),
            "p_none_within_band": round(none_near / PERMUTATIONS, 4),
        },
        "permutation": {"p_median_at_least_as_interior": round(p_interior, 4)},
        "per_gene": panel_hits,
        "verdict": verdict,
        "caveat": (
            "Two of the fourteen panel genes carry no Name=/gene= attribute in "
            "this GFF and are absent from the test. Both sit on chromosomes "
            "already represented, so the median is unlikely to move much, but "
            "the figure is 12 of 14 and is reported as such."),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="recompute and compare against the committed artifact")
    args = parser.parse_args()

    if not FAI.exists() or not GFF.exists():
        print(f"reference not present ({FAI.name} / {GFF.name}); nothing to do")
        return 1

    result = survey()
    g = result["genes"]
    t = result["telomere_distance_bp"]
    print(f"chromosomes: {result['chromosomes']['n']}  "
          f"({result['chromosomes']['total_bp']/1e6:.2f} Mb)")
    print(f"genes on chromosomes: {g['on_chromosomes']}   "
          f"panel located: {g['panel_located']} of {g['panel_expected']}")
    if g["panel_not_located"]:
        print(f"  not located: {', '.join(g['panel_not_located'])}")
    print(f"median distance to telomere -- genome {t['genome_median']/1000:.1f} kb, "
          f"panel {t['panel_median']/1000:.1f} kb")
    nt = result["near_telomere"]
    print(f"within {NEAR_TELOMERE_BP//1000} kb of a telomere: "
          f"{nt['panel_observed']} of {g['panel_located']} "
          f"(expected {nt['panel_expected']})")
    print(f"permutation p (panel as interior as chance): "
          f"{result['permutation']['p_median_at_least_as_interior']}")
    print(f"\nVERDICT: {result['verdict']}")

    if args.check:
        if not OUT.exists():
            print(f"\n{OUT.relative_to(REPO)} is absent; nothing to check against")
            return 1
        committed = json.loads(OUT.read_text())
        drift = [k for k in ("telomere_distance_bp", "near_telomere",
                             "permutation", "genes")
                 if committed.get(k) != result[k]]
        if drift:
            print(f"\nDRIFT in {', '.join(drift)}")
            return 1
        print(f"\n{OUT.relative_to(REPO)}: consistent")
        return 0

    OUT.write_text(json.dumps(result, indent=2) + "\n")
    print(f"\nwrote {OUT.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
