"""Compare saved FUNGAR calls with mycoamr calls on the same isolates.

    python compare_fungar.py
    python compare_fungar.py --fungar-dir data/validation/fungar/summaries

FUNGAR reports the presence of protein substitutions in a targeted database.
mycoamr reports substitutions plus zygosity, allele fraction, caveats and
database matches. This script intersects the two at gene + substitution and
scores the labelled truth rows that both tools cover. It does not run either
tool; the FUNGAR summaries are small committed artifacts copied from the
runs described in data/validation/fungar/provenance.json.

Only substitutions are compared. Structural changes, LOH, allele fraction and
zygosity have no FUNGAR counterpart, so a call present in one output and not
the other is a scope difference unless it is one of the labelled loci.
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass, field
from pathlib import Path

from mycoamr.annotate import ResistanceIndex, annotate
from mycoamr.databases import fungamr
from mycoamr.model import Substitution
from mycoamr.panels import canonical_gene
from mycoamr.variants import read_vcf

SPECIES = "Candida albicans"
SENSITIVITY_SUFFIXES = {"_code1": "genetic code 1 instead of 12"}


@dataclass(frozen=True, order=True)
class Locus:
    """A substitution key that is comparable across the two outputs."""

    gene: str
    substitution: str

    def __str__(self) -> str:
        return f"{self.gene} {self.substitution}"


@dataclass
class FungarCall:
    reads: int = 0
    pairs: int = 0
    drugs: set[str] = field(default_factory=set)
    genes: set[str] = field(default_factory=set)


@dataclass
class MycoamrCall:
    zygosity: str
    allele_fraction: float | None
    matched: int
    resistance_drugs: set[str]
    sensitivity_drugs: set[str]
    caveats: tuple[str, ...]


@dataclass
class TruthRow:
    run: str
    locus: Locus
    drug: str
    expected: bool


def normalise_gene(raw: str) -> str:
    base = raw.split("_")[0]
    return (canonical_gene(base, SPECIES) or base).upper()


def load_fungar(path: Path) -> dict[Locus, FungarCall]:
    calls: dict[Locus, FungarCall] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if "," in row["Gene"]:
                continue
            locus = Locus(
                normalise_gene(row["Gene"]),
                f"{row['Reference']}{row['Position']}{row['Mutation']}".upper(),
            )
            call = calls.setdefault(locus, FungarCall())
            call.reads = max(call.reads, int(row["Support_Reads"]))
            call.pairs = max(call.pairs, int(row["Support_Pairs"]))
            call.drugs.add(row["Fungicide"].strip())
            call.genes.add(row["Gene"])
    return calls


def load_mycoamr(path: Path, index: ResistanceIndex) -> dict[Locus, MycoamrCall]:
    variants, _ = read_vcf(str(path))
    calls, _ = annotate(variants, index)
    out: dict[Locus, MycoamrCall] = {}
    for annotated in calls:
        mutation = annotated.call.mutation
        if not isinstance(mutation, Substitution):
            continue
        gene = (annotated.canonical_gene or annotated.call.gene).upper()
        substitution = str(mutation).upper()
        if substitution.startswith("P."):
            substitution = substitution[2:]
        resistance = {
            record.drug.strip()
            for record in annotated.call.matched
            if record.confidence.direction == "resistance"
        }
        sensitivity = {
            record.drug.strip()
            for record in annotated.call.matched
            if record.confidence.direction != "resistance"
        }
        out[Locus(gene, substitution)] = MycoamrCall(
            zygosity=annotated.call.zygosity.value,
            allele_fraction=annotated.call.allele_fraction,
            matched=len(annotated.call.matched),
            resistance_drugs=resistance,
            sensitivity_drugs=sensitivity,
            caveats=tuple(sorted(caveat.value for caveat in annotated.caveats)),
        )
    return out


def load_truth(path: Path, samples: set[str]) -> list[TruthRow]:
    rows: list[TruthRow] = []
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["level"] != "variant" or row["run"] not in samples:
                continue
            rows.append(
                TruthRow(
                    run=row["run"],
                    locus=Locus(row["gene"].upper(), row["mutation"].upper()),
                    drug=row["drug"],
                    expected=row["expected"].strip() == "1",
                )
            )
    return rows


def fungar_detects(call: FungarCall, drug: str) -> bool:
    return drug.casefold() in {name.casefold() for name in call.drugs}


def mycoamr_asserts(call: MycoamrCall, drug: str) -> bool:
    name = drug.casefold()
    return name in {d.casefold() for d in call.resistance_drugs} and name not in {
        d.casefold() for d in call.sensitivity_drugs
    }


def score(
    truth: list[TruthRow],
    fungar: dict[str, dict[Locus, FungarCall]],
    mycoamr: dict[str, dict[Locus, MycoamrCall]],
) -> dict:
    counts = {
        tool: {"tp": 0, "fp": 0, "fn": 0, "tn": 0} for tool in ("FUNGAR", "mycoamr")
    }
    entries = []
    for row in truth:
        f_call = fungar.get(row.run, {}).get(row.locus)
        m_call = mycoamr.get(row.run, {}).get(row.locus)
        detected = {
            "FUNGAR": f_call is not None and fungar_detects(f_call, row.drug),
            "mycoamr": m_call is not None and mycoamr_asserts(m_call, row.drug),
        }
        for tool, hit in detected.items():
            if row.expected:
                counts[tool]["tp" if hit else "fn"] += 1
            else:
                counts[tool]["fp" if hit else "tn"] += 1
        entries.append(
            {
                "run": row.run,
                "locus": str(row.locus),
                "drug": row.drug,
                "expected": row.expected,
                "fungar": detected["FUNGAR"],
                "mycoamr": detected["mycoamr"],
            }
        )
    for values in counts.values():
        tp, fp, fn = values["tp"], values["fp"], values["fn"]
        values["precision"] = tp / (tp + fp) if tp + fp else None
        values["recall"] = tp / (tp + fn) if tp + fn else None
    return {"counts": counts, "rows": entries}


def compare_sample(
    fungar: dict[Locus, FungarCall],
    mycoamr: dict[Locus, MycoamrCall],
) -> dict:
    fungar_loci = set(fungar)
    mycoamr_loci = set(mycoamr)
    shared = sorted(fungar_loci & mycoamr_loci)
    fungar_only = sorted(fungar_loci - mycoamr_loci)
    mycoamr_only = sorted(mycoamr_loci - fungar_loci)
    focus = {locus.gene for locus in fungar_loci}
    return {
        "fungar": {
            str(locus): {
                "support_reads": fungar[locus].reads,
                "support_pairs": fungar[locus].pairs,
                "drugs": sorted(fungar[locus].drugs),
                "database_genes": sorted(fungar[locus].genes),
            }
            for locus in sorted(fungar)
        },
        "mycoamr": {
            str(locus): {
                "zygosity": mycoamr[locus].zygosity,
                "allele_fraction": mycoamr[locus].allele_fraction,
                "matched": mycoamr[locus].matched,
                "resistance_drugs": sorted(mycoamr[locus].resistance_drugs),
                "sensitivity_drugs": sorted(mycoamr[locus].sensitivity_drugs),
                "caveats": list(mycoamr[locus].caveats),
            }
            for locus in sorted(mycoamr)
        },
        "shared": [str(locus) for locus in shared],
        "fungar_only": [str(locus) for locus in fungar_only],
        "mycoamr_only_in_fungar_genes": [
            str(locus) for locus in mycoamr_only if locus.gene in focus
        ],
        "counts": {
            "fungar_loci": len(fungar_loci),
            "mycoamr_substitutions": len(mycoamr_loci),
            "shared": len(shared),
            "fungar_only": len(fungar_only),
            "mycoamr_only": len(mycoamr_only),
        },
    }


def render_markdown(
    samples: dict[str, dict],
    truth: dict,
    provenance: dict | None,
    sensitivity: dict[str, dict],
) -> str:
    lines = [
        "# FUNGAR task-matched comparison",
        "",
        (
            "FUNGAR v2.0.3 and mycoamr were run on the same paired FASTQs "
            "derived from the four retained BAMs. The comparison is limited to "
            "protein substitutions in FUNGAR's *Candida albicans* database. "
            "It is a small, locus-level check, not a precision or recall claim."
        ),
        "",
    ]
    if provenance:
        tool = provenance["tool"]
        db = provenance["database"]
        params = provenance["parameters"]
        lines += [
            "## Provenance",
            "",
            (
                f"- FUNGAR {tool['version']} (`{tool['commit'][:12]}`), "
                f"DIAMOND {provenance['environment']['diamond']}, "
                f"Python {provenance['environment']['python']}, "
                f"pandas {provenance['environment']['pandas']}."
            ),
            (
                f"- Protein database SHA-256 `{db['protein_db_sha256']}`; "
                f"mutation CSV SHA-256 `{db['mutations_csv_sha256']}` "
                f"({db['mutation_rows']:,} rows)."
            ),
            (
                f"- Effective settings: min support {params['min_support']}, "
                f"genetic code {params['genetic_code']}, min ORF "
                f"{params['min_orf']} aa, query cover "
                f"{params['min_query_cover']}%, identity "
                f"{params['min_pident']}%, require both mates "
                f"{str(params['require_both_mates']).lower()}."
            ),
            (
                "- The v2.0.3 help text lists different ORF and query-cover "
                "defaults, and passes the ORF value to DIAMOND in amino acids; "
                "the values above are the effective ones recorded in the "
                "generated report footer."
            ),
            (
                f"- Reads were {provenance['input']['read_length_bp']} bp on "
                "average; BAMs were collated before paired FASTQ extraction."
            ),
            (
                "- FUNGAR expands one substitution into one row per drug and, for "
                "ERG11 K143R, carries both Cyp51 and Erg11 database entries. "
                "Loci here are deduplicated to gene + substitution."
            ),
        ]
        mine = provenance.get("mycoamr")
        if mine:
            lines.append(
                f"- mycoamr {mine['version']}, FungAMR release "
                f"`{mine['fungamr_release']}`."
            )
        lines.append("")

    lines += [
        "## Labelled loci",
        "",
        (
            "Only variant-level truth rows covered by both tools are scored. "
            "The SC5314 truth rows are not evaluable because that isolate has "
            "no retained BAM and was not run through FUNGAR. Four labels remain; "
            "this is a concordance check, not an estimate of operating "
            "characteristics. Both labelled loci are in FUNGAR's database, "
            "since it calls them in SRR1544621, so their absence in SRR1542425 "
            "is a database-aware negative. Detection is drug-aware: the "
            "labelled drug must appear in FUNGAR's row, and mycoamr must have a "
            "resistance record for that drug without a conflicting sensitivity "
            "record."
        ),
        "",
        "| Isolate | Locus | Drug | Expected | FUNGAR | mycoamr |",
        "|---|---|---|---:|---|---|",
    ]
    for row in truth["rows"]:
        lines.append(
            f"| {row['run']} | {row['locus']} | {row['drug']} | "
            f"{'present' if row['expected'] else 'absent'} | "
            f"{'called' if row['fungar'] else 'not called'} | "
            f"{'called' if row['mycoamr'] else 'not called'} |"
        )
    lines += [
        "",
        "| Tool | TP | FP | FN | TN | Precision | Recall |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for tool, c in truth["counts"].items():
        precision = "n/a" if c["precision"] is None else f"{c['precision']:.2f}"
        recall = "n/a" if c["recall"] is None else f"{c['recall']:.2f}"
        lines.append(
            f"| {tool} | {c['tp']} | {c['fp']} | {c['fn']} | {c['tn']} | "
            f"{precision} | {recall} |"
        )

    for name, sample in samples.items():
        lines += [
            "",
            f"## {name}",
            "",
            (
                f"FUNGAR's normalized locus set has "
                f"{sample['counts']['fungar_loci']} entries; mycoamr "
                f"annotated {sample['counts']['mycoamr_substitutions']} "
                f"protein substitutions across all genes; "
                f"{sample['counts']['shared']} are shared."
            ),
            "",
        ]
        if sample["shared"]:
            lines += [
                "| Shared locus | FUNGAR reads/pairs | mycoamr zygosity | AF | mycoamr matched |",
                "|---|---:|---|---:|---:|",
            ]
            for locus in sample["shared"]:
                f = sample["fungar"][locus]
                m = sample["mycoamr"][locus]
                af = (
                    "n/a"
                    if m["allele_fraction"] is None
                    else f"{m['allele_fraction']:.2f}"
                )
                lines.append(
                    f"| {locus} | {f['support_reads']}/{f['support_pairs']} | "
                    f"{m['zygosity']} | {af} | {m['matched']} |"
                )
        if sample["fungar_only"]:
            lines += [
                "",
                (
                    "FUNGAR-only keys (mycoamr has no call with the same "
                    "reference and alternate amino acids):"
                ),
                "",
                "| Locus | FUNGAR reads | Drugs |",
                "|---|---:|---|",
            ]
            for locus in sample["fungar_only"]:
                f = sample["fungar"][locus]
                lines.append(
                    f"| {locus} | {f['support_reads']} | {', '.join(f['drugs'])} |"
                )
        if sample["mycoamr_only_in_fungar_genes"]:
            lines += [
                "",
                "mycoamr-only substitutions in genes FUNGAR reported:",
                "",
                "| Locus | Zygosity | AF | Matched |",
                "|---|---|---:|---:|",
            ]
            for locus in sample["mycoamr_only_in_fungar_genes"]:
                m = sample["mycoamr"][locus]
                af = (
                    "n/a"
                    if m["allele_fraction"] is None
                    else f"{m['allele_fraction']:.2f}"
                )
                lines.append(f"| {locus} | {m['zygosity']} | {af} | {m['matched']} |")

    if sensitivity:
        lines += ["", "## Sensitivity", ""]
        for name, result in sensitivity.items():
            changed = result["changed"]
            detail = (
                "no change in the FUNGAR locus set"
                if not changed
                else "changed loci: " + ", ".join(changed)
            )
            lines.append(f"- {name}, {result['reason']}: {detail}.")

    lines += [
        "",
        "## Limits",
        "",
        (
            "- Two isolates carry variant-level truth labels; the other two "
            "resistant isolates have isolate-level labels only, so their ERG11 "
            "agreement is reported but not scored."
        ),
        (
            "- FUNGAR reports mutation presence. It does not report zygosity, "
            "allele fraction, loss of heterozygosity or compound heterozygosity, "
            "so this comparison cannot test mycoamr's distinguishing features."
        ),
        (
            "- A locus called by one tool and not the other is a scope or "
            "database difference unless it is one of the labelled loci. "
            "Unlabelled calls are not counted as errors."
        ),
        (
            "- mycoamr's substitution count covers all annotated genes, not "
            "only FUNGAR's database. The raw counts are therefore not "
            "comparable as false-positive rates; only the labelled loci are "
            "scored."
        ),
        (
            "- The truth rows are drug-specific assertion labels. This "
            "comparison scores drug-aware detection; on these four rows "
            "detection and mycoamr's drug-specific assertion agree. "
            "Caveat-aware locus-wide assertion is covered in "
            "truth_report_complete."
        ),
        (
            "- FUNGAR's database can disagree with mycoamr's reference at the "
            "same codon. MRR1 position 171 is reported as S171P by FUNGAR and "
            "L171P by mycoamr; the position agrees, the reference amino acid "
            "does not, so this is not independent evidence of two variants."
        ),
        (
            "- ChroQueTas is not run: it requires assemblies or proteomes, and "
            "this comparison starts from reads. Its absence is an input "
            "incompatibility, not a negative result."
        ),
        "",
    ]
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fungar-dir",
        type=Path,
        default=Path("data/validation/fungar/summaries"),
    )
    parser.add_argument("--vcf-dir", type=Path, default=Path("data/batch4/vcf"))
    parser.add_argument("--truth", type=Path, default=Path("data/truth_set.tsv"))
    parser.add_argument(
        "--provenance",
        type=Path,
        default=Path("data/validation/fungar/provenance.json"),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/validation/fungar/comparison.md"),
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=Path("data/validation/fungar/comparison.json"),
    )
    args = parser.parse_args()

    records, _ = fungamr.load()
    index = ResistanceIndex(records, SPECIES)

    fungar: dict[str, dict[Locus, FungarCall]] = {}
    sensitivity: dict[str, dict] = {}
    for path in sorted(args.fungar_dir.glob("*_summary.csv")):
        stem = path.stem.removesuffix("_summary")
        reason = next(
            (
                why
                for suffix, why in SENSITIVITY_SUFFIXES.items()
                if stem.endswith(suffix)
            ),
            None,
        )
        if reason is not None:
            base = stem.removesuffix(
                next(s for s in SENSITIVITY_SUFFIXES if stem.endswith(s))
            )
            sensitivity[base] = {
                "reason": reason,
                "loci": set(load_fungar(path)),
            }
            continue
        fungar[stem] = load_fungar(path)

    mycoamr: dict[str, dict[Locus, MycoamrCall]] = {}
    skipped = []
    for name in fungar:
        vcf = args.vcf_dir / f"{name}.csq.vcf.gz"
        if not vcf.exists():
            skipped.append(name)
            continue
        mycoamr[name] = load_mycoamr(vcf, index)

    for name in skipped:
        del fungar[name]

    samples = {
        name: compare_sample(fungar[name], mycoamr[name]) for name in sorted(fungar)
    }
    truth = score(load_truth(args.truth, set(fungar)), fungar, mycoamr)

    for name, result in sensitivity.items():
        if name in fungar:
            result["changed"] = sorted(
                str(locus) for locus in result["loci"] ^ set(fungar[name])
            )
        else:
            result["changed"] = []
        result["loci"] = [str(locus) for locus in sorted(result["loci"])]

    provenance = None
    if args.provenance.exists():
        provenance = json.loads(args.provenance.read_text(encoding="utf-8"))

    payload = {
        "provenance": provenance,
        "samples": samples,
        "truth": truth,
        "sensitivity": sensitivity,
        "skipped": skipped,
    }
    args.out.write_text(
        render_markdown(samples, truth, provenance, sensitivity), encoding="utf-8"
    )
    args.json.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"wrote {args.out} and {args.json}")
    for name, counts in truth["counts"].items():
        print(
            f"{name}: TP={counts['tp']} FP={counts['fp']} "
            f"FN={counts['fn']} TN={counts['tn']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
