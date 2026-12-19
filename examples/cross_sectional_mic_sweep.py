"""Can the cross-sectional MIC endpoint be replicated on public data?

The serial primary needs *paired* isolates from one patient, which is why
it is data-starved: the v1.9 ceiling put the public supply at roughly 15
usable series against the ~36 the power calculation asks for. The
secondary endpoint that actually survives its interval -- unbuffered
variant count against log2 fluconazole MIC, rho = 0.587, 95% CI 0.295 to
0.806 -- is cross-sectional. It needs only isolates with variable MICs,
not pairs. That is a weaker requirement by design, so it was worth asking
whether an independent replication cohort exists.

It does not, and the reason is not a shortage of sequenced isolates. It
is that the two requirements are anti-correlated in the public record:

SCOPE, added 2026-12-19. This sweep searched *Candida albicans* only, took
studies with >=40 isolates only, and adjudicated from archive metadata and
full texts rather than from supplementary tables, which is where per-isolate
MICs usually live. Its conclusion is therefore narrower than "no public
cross-sectional cohort exists": it is "none in C. albicans at this size, by
these means". Widening the species found one. See
``examples/cross_sectional_candidate_ctropicalis.py`` and plan v1.13.

1. ENA carries no susceptibility field at all. Of 196 returnable fields
   for ``read_run`` none is an MIC, antifungal or susceptibility column
   (``host_phenotype`` describes the host, not the isolate), so MICs exist
   only inside publications and must be mined paper by paper.
2. Among the 192 C. albicans WGS studies in the frozen 2026-12-18 sweep,
   28 hold 40 or more isolates. Every one of those large studies fails on
   one of four grounds, recorded in VERDICTS below: laboratory-evolved or
   engineered panels, which have MIC spread but are not independent
   clinical isolates; unselected clinical surveys, which are ~100%
   fluconazole-susceptible and so have no spread to correlate against;
   genotype-only collections with no susceptibility testing; and
   unpublished depositions whose phenotypes were never released.
3. Studies that do enrich for azole resistance, and therefore have real
   MIC spread, sequence only a handful of isolates.

The underlying cause is biological rather than archival. Fluconazole
resistance is rare in unselected C. albicans, so a survey large enough to
sequence widely finds every isolate susceptible, while a study built
around resistant isolates is both small and selected on the outcome. The
hypothesis that a weaker design requirement would be easier to satisfy was
wrong, and wrong for a reason worth recording.

Usage::

    python examples/cross_sectional_mic_sweep.py
    python examples/cross_sectional_mic_sweep.py --check
"""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path

FROZEN_SWEEP = Path(
    "data/validation/serial_cohort_sweep/ena_calbicans_wgs_2026-12-18.tsv"
)
OUT_DIR = Path("data/validation/cross_sectional_mic_sweep")

#: Why each study with >=40 isolates cannot supply a replication cohort.
#: Grounds are curated from each study's title and, where one exists, its
#: publication; isolate counts are computed from the frozen sweep.
VERDICTS: dict[str, tuple[str, str]] = {
    "PRJNA1264048": (
        "unpublished",
        (
            "Institut Pasteur 'Candida albicans GWAS', registered 2025-05-17, "
            "described only as 'genome-wide association study of Candida "
            "albicans drug responses'. No linked publication, and the BioSample "
            "records carry no phenotype attribute of any kind (checked: only "
            "collection, host, isolate and geography tags), so the drug-response "
            "phenotypes a GWAS must have were never deposited. The largest "
            "single candidate in the archive and the most frustrating."
        ),
    ),
    "PRJNA689765": (
        "no metadata",
        (
            "Titled only 'Candida albicans Raw sequence reads'. At 370 "
            "isolates this is the second-largest study in the archive, so it "
            "was checked directly: its BioSample records carry no attributes "
            "whatsoever beyond ENA housekeeping tags (no host, no isolation "
            "source, no collection date), and every sample title is the "
            "generic 'Microbe sample from Candida albicans'. There is no "
            "phenotype to recover and no provenance to reconstruct."
        ),
    ),
    "PRJNA926612": (
        "no MIC spread",
        (
            "Alkhars et al. 2023 (doi:10.3390/jof9050580): fluconazole MIC "
            "0.25-1 ug/mL and 100% susceptible across all 114 isolates, reported "
            "in aggregate with no isolate-to-accession mapping. Already ruled out "
            "for the serial endpoint under v1.9."
        ),
    ),
    "PRJNA432884": (
        "no susceptibility testing",
        (
            "Ropars et al. 2018 Nat Commun (PMC5993739). The full text contains "
            "no occurrence of 'fluconazole' and no word-boundary 'MIC'; every "
            "mention of antifungals or susceptibility is background prose or a "
            "reference title. No susceptibility testing was done."
        ),
    ),
    "PRJEB44567": (
        "laboratory-evolved",
        "Flucytosine/aureobasidin A/amphotericin B adaptors.",
    ),
    "PRJNA592373": ("wrong species", "Candida auris, not C. albicans."),
    "PRJNA973218": ("engineered", "Chr3/Chr5 BFPGFP reporter strains."),
    "PRJNA1068683": (
        "genotype only",
        (
            "Clinical bloodstream isolates, reanalysed in PMC12904577 (Cap1, "
            "PLoS Biol 2026) as part of '300 clinical isolates' = 101 bloodstream "
            "plus 199 public from PRJNA193498 and PRJNA432884. That paper's MIC "
            "assays are on engineered SC5314-background CAP1 mutants, not on the "
            "clinical isolates, and PRJNA432884 has no MICs at all."
        ),
    ),
    "PRJNA741683": ("laboratory-evolved", "'Evolved isolates'."),
    "PRJNA1122128": (
        "no per-isolate MIC",
        "Bloodstream vs gut/skin metagenome diversity.",
    ),
    "PRJEB56404": (
        "laboratory-evolved",
        "Fluconazole resistant and tolerant adaptors.",
    ),
    "PRJNA991137": ("no per-isolate MIC", "Recurrent vulvovaginal isolate diversity."),
    "PRJEB60042": ("engineered", "VMA11 deletion-strain derived fluconazole adaptors."),
    "PRJEB44292": ("laboratory-evolved", "Tunicamycin adaptors."),
    "PRJNA659611": ("engineered", "57 laboratory engineered isolates."),
    "PRJEB55985": (
        "laboratory-evolved",
        "YJB-T490 derived fluconazole adaptors at 30C.",
    ),
    "PRJEB56030": ("laboratory-evolved", "SC5314-derived fluconazole adaptors."),
    "PRJNA836884": ("engineered", "ddRAD-Seq of laboratory crosses."),
    "PRJNA674870": ("engineered", "51 laboratory engineered isolates (BIR/MCO)."),
    "PRJNA1071177": (
        "laboratory-evolved",
        (
            "Step-wise evolution of azole resistance by CNV then KSR1 LOH "
            "(PMC11392398). Mechanistically the closest work to this manuscript's "
            "hypothesis, and evidence that the mechanism is real, but an evolution "
            "experiment rather than an independent clinical cohort."
        ),
    ),
    "PRJNA394762": ("reference strain", "SC5314 genome sequencing."),
    "PRJNA210804": ("unclear", "No informative title."),
    "PRJEB58197": (
        "laboratory-evolved",
        "Fluconazole-tolerant adaptors from echinocandin exposure.",
    ),
    "PRJEB11905": ("engineered", "Chimeric tRNA effect."),
    "PRJNA1118730": (
        "within-host populations",
        (
            "Blood cultures at baseline and during persistent candidemia "
            "(PMC13017712). The isolates are multiple colonies drawn from the "
            "same bloodstream population per patient, not independent isolates, "
            "and the phenotype reported is echinocandin tolerance rather than a "
            "per-isolate fluconazole MIC. Treating sibling colonies as "
            "independent is the exact clustering error the interval work above "
            "exists to avoid."
        ),
    ),
    "PRJNA257929": (
        "serial, not cross-sectional",
        (
            "'The evolution of gradual acquisition of drug resistance in clinical "
            "isolates'. A serial design, so it speaks to the v1.9 serial ceiling "
            "rather than to this question; it cannot serve as an independent "
            "cross-sectional cohort."
        ),
    ),
    "PRJNA635460": (
        "unclear",
        "Titled only 'Whole genome sequencing of Candida albicans'.",
    ),
    "PRJNA848263": (
        "no MIC spread",
        (
            "Genomic epidemiology of candidaemia, PMC10438824. Etest fluconazole "
            "MICs were determined, but 'C. albicans was found to be completely "
            "susceptible to both azole and echinocandins' -- 100% across all 44 "
            "(18/18, 7/7, 4/4 by year). The >256 mg/L MICs in that paper belong "
            "to non-albicans species; the PDR1 mutations cited are C. glabrata."
        ),
    ),
}

#: Resistance-enriched studies: real MIC spread, too few genomes.
ENRICHED_BUT_SMALL: tuple[tuple[str, str], ...] = (
    (
        "PRJNA1423459",
        (
            "PMC12925357, azole resistance in ICU and HIV oropharyngeal isolates "
            "from Taiwan. Per-isolate fluconazole MICs are tabulated and do span "
            "16 to >256 mg/L, but only 27 isolates were phenotyped and just seven "
            "representatives were sequenced. It is also selected on the outcome: "
            "every isolate is azole-resistant, so the MIC range is truncated at "
            "the top and the susceptible half of the axis is missing."
        ),
    ),
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def isolates_per_study(path: Path) -> dict[str, int]:
    """Distinct samples per study.

    ``newline=""`` matters: sample_title holds embedded newlines, and a
    naive reader silently splits rows and undercounts.
    """
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    seen: dict[str, set[str]] = collections.defaultdict(set)
    for row in rows:
        seen[row["study_accession"]].add(row["sample_accession"])
    return {study: len(samples) for study, samples in seen.items()}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT_DIR)
    parser.add_argument(
        "--check",
        action="store_true",
        help="exit non-zero if any large study lacks a recorded verdict",
    )
    args = parser.parse_args()

    if not FROZEN_SWEEP.exists():
        print(f"missing frozen sweep: {FROZEN_SWEEP}")
        return 1

    counts = isolates_per_study(FROZEN_SWEEP)
    large = {s: n for s, n in counts.items() if n >= 40}
    missing = sorted(set(large) - set(VERDICTS))

    grounds: dict[str, list[str]] = collections.defaultdict(list)
    for study in large:
        if study in VERDICTS:
            grounds[VERDICTS[study][0]].append(study)

    report = {
        "question": (
            "Is there a public cohort that could independently replicate the "
            "cross-sectional endpoint (unbuffered count vs log2 fluconazole "
            "MIC)?"
        ),
        "answer": "No.",
        "frozen_sweep": {
            "path": str(FROZEN_SWEEP),
            "sha256": sha256(FROZEN_SWEEP),
            "studies": len(counts),
            "isolates": sum(counts.values()),
        },
        "ena_has_susceptibility_field": False,
        "studies_with_40_plus_isolates": len(large),
        "verdicts_by_ground": {k: sorted(v) for k, v in sorted(grounds.items())},
        "studies_without_a_verdict": missing,
        "enriched_but_too_small": [
            {"accession": a, "note": n} for a, n in ENRICHED_BUT_SMALL
        ],
        "conclusion": (
            "The two requirements are anti-correlated in the public record. "
            "Fluconazole resistance is rare in unselected C. albicans, so "
            "studies large enough to sequence widely report ~100% "
            "susceptibility and have no MIC spread to correlate against, "
            "while studies with real spread are enriched for resistance and "
            "sequence only a handful of isolates. The cross-sectional "
            "endpoint is therefore not independently replicable on public "
            "data today, despite needing no paired isolates."
        ),
    }

    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "verdict.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )

    lines = [
        "# Cross-sectional MIC replication: no usable public cohort",
        "",
        f"Generated by `examples/cross_sectional_mic_sweep.py`. {report['question']}",
        "",
        f"**{report['answer']}**",
        "",
        f"- Studies in the frozen sweep: {len(counts)} ({sum(counts.values())} isolates)",
        f"- Studies with >=40 isolates: {len(large)}",
        "- ENA susceptibility field: none exists for `read_run`",
        "",
        "## Why each large study fails",
        "",
        "| ground | studies |",
        "|---|---|",
    ]
    for ground, studies in sorted(grounds.items(), key=lambda kv: -len(kv[1])):
        lines.append(f"| {ground} | {len(studies)}: {', '.join(sorted(studies))} |")
    lines += ["", "## Detail", ""]
    for study, count in sorted(large.items(), key=lambda kv: -kv[1]):
        ground, note = VERDICTS.get(study, ("UNRECORDED", "no verdict"))
        lines += [f"### {study} ({count} isolates) -- {ground}", "", note, ""]
    lines += ["## Enriched for resistance, but too few genomes", ""]
    for accession, note in ENRICHED_BUT_SMALL:
        lines += [f"### {accession}", "", note, ""]
    lines += ["## Conclusion", "", str(report["conclusion"]), ""]
    (args.out / "verdict.md").write_text("\n".join(lines), encoding="utf-8")

    print(f"{len(large)} studies with >=40 isolates; none usable")
    for ground, studies in sorted(grounds.items(), key=lambda kv: -len(kv[1])):
        print(f"  {len(studies):2d}  {ground}")
    if missing:
        print(f"  no verdict recorded for: {', '.join(missing)}")
        if args.check:
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
