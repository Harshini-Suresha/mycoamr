"""Build the concrete capability-case evidence for the manuscript.

    python examples/capability_cases.py

Uses the two Ford et al. 2015 patient pairs already analysed in
data/validation/: patient 9 (1002 -> 3795; MIC 0.125 -> 128) and patient 42
(3731 -> 3733; MIC 256 -> 256). Writes JSON so the case-study note does not
have to re-derive the numbers by hand.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

from mycoamr.annotate import ResistanceIndex, annotate
from mycoamr.databases import fungamr
from mycoamr.model import Zygosity
from mycoamr.panels import canonical_gene, get_panel
from mycoamr.variants import read_vcf
from mycoamr.zygosity import LOHMap
from mycoamr.zygosity import analyse as phase_analyse
from mycoamr.zygosity import scan as loh_scan
from mycoamr.zygosity.phase import CompoundHet, Phase, PhaseReport, is_phased
from mycoamr.zygosity.transitions import compare

SPECIES = "Candida albicans"
OUT = Path("data/validation/capability_cases.json")

LOCI = {
    "MRR1": ("NC_032091.1", 1_329_263),
    "CDR1": ("NC_032091.1", 1_146_045),
    "CDR2": ("NC_032091.1", 1_047_887),
    "ERG11": ("NC_032093.1", 148_115),
    "TAC1": ("NC_032093.1", 416_400),
}
CONTIG_LEN = {"NC_032091.1": 1_799_298, "NC_032093.1": 1_190_845}

PAIRS = {
    "patient9": {
        "early": "1002",
        "late": "3795",
        "mic_early": 0.125,
        "mic_late": 128.0,
        "early_raw": "data/batch4/vcf/SRR1542425.csq.vcf.gz",
        "late_raw": "data/batch4/vcf/SRR1544621.csq.vcf.gz",
        "early_phased": "data/validation/phased/SRR1542425.phased.vcf",
        "late_phased": "data/validation/phased/SRR1544621.phased.vcf",
    },
    "patient42": {
        "early": "3731",
        "late": "3733",
        "mic_early": 256.0,
        "mic_late": 256.0,
        "early_raw": "data/batch4/vcf/SRR1544598.csq.vcf.gz",
        "late_raw": "data/batch4/vcf/SRR1544616.csq.vcf.gz",
        "early_phased": "data/validation/phased/SRR1544598.phased.vcf",
        "late_phased": "data/validation/phased/SRR1544616.phased.vcf",
    },
}

INTERESTING = {
    ("ERG11", "K143R"),
    ("ERG11", "F126L"),
    ("MRR1", "Q350L"),
    ("MRR1", "S757P"),
}


def load_raw(path: str):
    variants, header = read_vcf(path)
    report = loh_scan(
        variants,
        SPECIES,
        contig_lengths=header.contig_lengths or None,
        ploidy=2,
    )
    loh = LOHMap.from_report(report)
    calls, _ = annotate(variants, INDEX, loh=loh)
    return variants, loh, calls


def phase_summary(original: str, phased: str) -> dict:
    before, _ = read_vcf(original)
    after, _ = read_vcf(phased)
    report = phase_analyse(after, GENES, resolver)
    phased_before = {
        (v.chrom, v.pos, v.alt)
        for v in before
        if v.zygosity is Zygosity.HETEROZYGOUS and is_phased(v.genotype)
    }
    newly_phased = sum(
        1
        for v in after
        if v.zygosity is Zygosity.HETEROZYGOUS
        and is_phased(v.genotype)
        and (v.chrom, v.pos, v.alt) not in phased_before
    )
    return {
        "phased_input": report.phased_input,
        "genotypes_phased": newly_phased,
        "genes": [
            {
                "gene": c.gene,
                "n_variants": c.n_variants,
                "phase": c.phase.value,
                "wild_type_copy_remains": c.wild_type_copy_remains,
            }
            for c in report.compound_genes
        ],
    }


def interesting(calls) -> list[dict]:
    out = []
    for c in calls:
        gene = c.canonical_gene or c.call.gene
        mutation = str(c.call.mutation)
        if (gene, mutation) not in INTERESTING:
            continue
        out.append(
            {
                "gene": gene,
                "mutation": mutation,
                "zygosity": c.zygosity.value,
                "allele_fraction": c.call.allele_fraction,
                "genotype": c.variant.genotype,
                "in_loh": c.call.in_known_loh_region,
                "matched": bool(c.call.matched),
                "caveats": sorted(x.value for x in c.caveats),
            }
        )
    return out


def locus_states(loh: LOHMap) -> dict:
    out = {}
    for gene, (contig, pos) in LOCI.items():
        state = loh.contains(contig, pos)
        arm = "R" if pos >= CONTIG_LEN[contig] / 2 else "L"
        out[gene] = {"in_loh": state, "arm": arm}
    return out


def transition_dict(t) -> dict:
    return {
        "gene": t.gene,
        "mutation": t.mutation,
        "zygosity_before": t.zygosity_before.value if t.zygosity_before else None,
        "zygosity_after": t.zygosity_after.value if t.zygosity_after else None,
        "buffered_before": t.buffered_before,
        "buffered_after": t.buffered_after,
        "change": t.change.value,
        "mechanism": t.mechanism,
        "in_loh_before": t.in_loh_before,
        "in_loh_after": t.in_loh_after,
        "phase_before": t.phase_before.value if t.phase_before else None,
        "phase_after": t.phase_after.value if t.phase_after else None,
    }


@dataclass
class _FakeCall:
    gene: str
    mutation: str
    zygosity: Zygosity
    matched: tuple = ("record",)
    in_known_loh_region: bool = False


@dataclass
class _FakeAnnotated:
    call: _FakeCall
    canonical_gene: str


def synthetic_trans() -> dict:
    # Built from the library's own PhaseReport/CompoundHet rather than a
    # SimpleNamespace. The previous stub set ``compound=``, a name PhaseReport
    # has never had: transitions.phase_for reads ``compound_genes``, so this
    # function raised AttributeError and the constructed trans case could not be
    # regenerated at all. It went unnoticed because examples sit outside the
    # gate and the artifact was already on disk. Using the real dataclasses
    # means a future rename breaks this loudly instead of silently.
    before = PhaseReport(
        genes_examined=1,
        compound_genes=[CompoundHet(gene="ERG11", phase=Phase.CIS)],
        phased_input=True,
    )
    after = PhaseReport(
        genes_examined=1,
        compound_genes=[CompoundHet(gene="ERG11", phase=Phase.TRANS)],
        phased_input=True,
    )
    report = compare(
        [_FakeAnnotated(_FakeCall("ERG11", "Y132F", Zygosity.HETEROZYGOUS), "ERG11")],
        [_FakeAnnotated(_FakeCall("ERG11", "Y132F", Zygosity.HETEROZYGOUS), "ERG11")],
        phase_before=before,
        phase_after=after,
    )
    return {
        "description": (
            "Constructed control: identical het->het variant lists, but the "
            "second isolate puts the two ERG11 variants in trans. VCF, FUNGAR "
            "and ChroQueTas see no change; mycoamr reports one buffer lost."
        ),
        "variants_before": ["ERG11 Y132F het"],
        "variants_after": ["ERG11 Y132F het"],
        "phase_before": "cis",
        "phase_after": "trans",
        "buffer_losses": report.buffer_losses,
        "summary": report.summary(),
        "transition": transition_dict(report.transitions[0]),
    }


RECORDS, _ = fungamr.load()
INDEX = ResistanceIndex(RECORDS, SPECIES)
PANEL = get_panel(SPECIES)
GENES = {g.name for g in PANEL.genes}
def resolver(name):
    return canonical_gene(name, SPECIES)


def input_provenance(meta: dict[str, str]) -> dict[str, object]:
    """Path, size and digest of every file a case was derived from.

    These inputs are deliberately not carried in the repository -- they run 21
    to 94 MB per directory -- so a digest here cannot reproduce them. What it
    does is let someone who regenerates them from the recorded accessions check
    that they rebuilt the same bytes these numbers came from, which is the part
    that was previously unrecorded: the artifact named its outputs and its
    database versions but never the four files behind each pair.
    """
    files: dict[str, object] = {}
    for role, rel in meta.items():
        if not role.endswith(("_raw", "_phased")):
            continue
        path = Path(rel)
        if not path.exists():
            files[role] = {"path": rel, "status": "absent when generated"}
            continue
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                digest.update(chunk)
        files[role] = {
            "path": rel,
            "bytes": path.stat().st_size,
            "sha256": digest.hexdigest(),
        }
    return files


def main() -> int:
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "species": SPECIES,
        "note": (
            "Case studies are illustrative, not accuracy estimates. "
            "Patient 42 is a no-MIC-change control. The trans example is "
            "constructed because no natural trans pair was resolved in the "
            "four BAMs."
        ),
        "inputs_note": (
            "Per-pair input files are listed under pairs.<name>.inputs with a "
            "sha256 of each. They are not tracked in the repository; the digest "
            "lets a regenerated copy be checked against the bytes these numbers "
            "were computed from."
        ),
        "pairs": {},
        "synthetic_trans": synthetic_trans(),
    }

    for name, meta in PAIRS.items():
        _, loh_e, calls_e = load_raw(meta["early_raw"])
        _, loh_l, calls_l = load_raw(meta["late_raw"])
        phase_e = phase_analyse(
            read_vcf(meta["early_phased"])[0], GENES, resolver
        )
        phase_l = phase_analyse(
            read_vcf(meta["late_phased"])[0], GENES, resolver
        )
        report = compare(
            calls_e,
            calls_l,
            loh_before=loh_e,
            loh_after=loh_l,
            phase_before=phase_e,
            phase_after=phase_l,
            ploidy=PANEL.ploidy,
        )
        out["pairs"][name] = {
            "early": meta["early"],
            "late": meta["late"],
            # The four files these numbers were computed from. Previously the
            # artifact named the isolates but not the inputs, so a reader could
            # not tell which VCFs produced them.
            "inputs": input_provenance(meta),
            "mic_early": meta["mic_early"],
            "mic_late": meta["mic_late"],
            "summary": report.summary(),
            "caveat": report.caveat,
            "unbuffered_before": report.unbuffered_before,
            "unbuffered_after": report.unbuffered_after,
            "buffer_losses": report.buffer_losses,
            "acquired_unbuffered": report.acquired_unbuffered,
            "transitions": [transition_dict(t) for t in report.transitions],
            "early_calls": interesting(calls_e),
            "late_calls": interesting(calls_l),
            "early_loci": locus_states(loh_e),
            "late_loci": locus_states(loh_l),
            "early_phase": phase_summary(meta["early_raw"], meta["early_phased"]),
            "late_phase": phase_summary(meta["late_raw"], meta["late_phased"]),
        }

    OUT.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {OUT}")
    for name, case in out["pairs"].items():
        print(f"\n{name}: MIC {case['mic_early']} -> {case['mic_late']}")
        print(f"  {case['summary']}")
        for t in case["transitions"]:
            print(
                f"  {t['gene']} {t['mutation']}: "
                f"{t['zygosity_before']} -> {t['zygosity_after']}; "
                f"buffered {t['buffered_before']} -> {t['buffered_after']}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
