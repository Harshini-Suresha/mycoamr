"""Ploidy-aware annotation of fungal antimicrobial resistance variants."""

__version__ = "0.1.0"

from mycoamr.model import (
    Call,
    Confidence,
    MutationType,
    Phenotype,
    ResistanceRecord,
    Sample,
    StructuralChange,
    Substitution,
    Zygosity,
)

__all__ = [
    "Call",
    "Confidence",
    "MutationType",
    "Phenotype",
    "ResistanceRecord",
    "Sample",
    "StructuralChange",
    "Substitution",
    "Zygosity",
    "annotate_vcf",
]


def annotate_vcf(
    vcf_path: str,
    *,
    species: str,
    declared_ploidy: int = 2,
    database_path: str | None = None,
    database_name: str = "fungamr",
    database_release: str | None = None,
    sample: str | None = None,
    isolate: str | None = None,
    thresholds: str | None = None,
    pass_only: bool = False,
    allow_info_af: bool = False,
    all_genes: bool = False,
    loh: bool = False,
    coverage_path: str | None = None,
    coverage_format: str = "auto",
    loh_window: int | None = None,
    phase: bool = False,
) -> dict:
    """Analyze one VCF and return one structured, provenance-carrying result.

    The operation covers annotation and optionally LOH scanning and compound
    heterozygosity analysis. It does not perform alignment or variant calling;
    those steps must precede it.

    ``declared_ploidy`` is recorded as provenance only. It does not change
    genotype or allele-fraction interpretation; those remain derived from the
    VCF. When a local database file is supplied without an explicit release
    label, its SHA-256 digest is recorded instead of claiming a FungAMR release.
    LOH ploidy comes from the species panel when available, otherwise from
    ``declared_ploidy``. Coverage is optional but recommended for distinguishing
    LOH from regions with no mapped reads.
    """
    import hashlib
    import json
    from pathlib import Path

    from mycoamr.annotate import ResistanceIndex, annotate
    from mycoamr.databases import fungamr
    from mycoamr.panels import canonical_gene, get_panel
    from mycoamr.report.render import ReportContext, to_dict
    from mycoamr.variants import load_coverage, read_vcf
    from mycoamr.zygosity import DEFAULT_WINDOW, LOHMap
    from mycoamr.zygosity import analyse as analyse_phase
    from mycoamr.zygosity import scan as scan_loh
    from mycoamr.zygosity.thresholds import DEFAULT, get_preset

    if (
        not isinstance(declared_ploidy, int)
        or isinstance(declared_ploidy, bool)
        or declared_ploidy not in (1, 2)
    ):
        raise ValueError("declared_ploidy must be 1 (haploid) or 2 (diploid)")
    if database_release is not None and (
        not isinstance(database_release, str) or not database_release.strip()
    ):
        raise ValueError("database_release must be non-empty when provided")
    if thresholds is not None and (
        not isinstance(thresholds, str) or not thresholds.strip()
    ):
        raise ValueError("thresholds must be a non-empty preset name")
    for name, value in (
        ("pass_only", pass_only),
        ("allow_info_af", allow_info_af),
        ("all_genes", all_genes),
        ("loh", loh),
        ("phase", phase),
    ):
        if not isinstance(value, bool):
            raise ValueError(f"{name} must be a bool")
    if coverage_format not in ("auto", "bed", "depth"):
        raise ValueError("coverage_format must be 'auto', 'bed', or 'depth'")
    if coverage_path is not None and not loh:
        raise ValueError("coverage_path requires loh=True")
    if loh_window is not None and (
        not isinstance(loh_window, int)
        or isinstance(loh_window, bool)
        or loh_window <= 0
    ):
        raise ValueError("loh_window must be a positive integer")
    if loh_window is not None and not loh:
        raise ValueError("loh_window requires loh=True")

    zygosity_thresholds = (
        get_preset(thresholds) if thresholds is not None else DEFAULT
    )
    variants, read_report = read_vcf(
        Path(vcf_path),
        sample=sample,
        thresholds=zygosity_thresholds,
        pass_only=pass_only,
        allow_info_af=allow_info_af,
    )
    if database_path is None:
        records, _ = fungamr.load()
        resolved_database_release = database_release or fungamr.RELEASE
    else:
        database_file = Path(database_path)
        records, _ = fungamr.load(database_file)
        if database_release is None:
            digest = hashlib.sha256()
            with database_file.open("rb") as handle:
                for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                    digest.update(chunk)
            resolved_database_release = f"sha256:{digest.hexdigest()}"
        else:
            resolved_database_release = database_release

    panel = get_panel(species)
    covered_regions = None
    if coverage_path is not None:
        with Path(coverage_path).open(encoding="utf-8") as handle:
            covered_regions, _ = load_coverage(
                handle.readlines(),
                fmt=coverage_format,
                window_size=loh_window or DEFAULT_WINDOW,
                contig_lengths=read_report.contig_lengths or None,
            )

    loh_report = None
    loh_map = None
    if loh:
        analysis_ploidy = (
            panel.ploidy if panel is not None else declared_ploidy
        )
        loh_report = scan_loh(
            variants,
            species,
            contig_lengths=read_report.contig_lengths or None,
            ploidy=analysis_ploidy,
            window_size=loh_window or DEFAULT_WINDOW,
            covered_regions=covered_regions,
        )
        loh_map = LOHMap.from_report(loh_report)

    phase_report = None
    if phase:
        genes_of_interest = (
            {gene.name for gene in panel.genes} if panel is not None else None
        )
        phase_report = analyse_phase(
            variants,
            genes_of_interest,
            lambda name: canonical_gene(name, species),
        )

    index = ResistanceIndex(records, species)
    calls, annotation_report = annotate(
        variants,
        index,
        restrict_to_genes_of_interest=not all_genes,
        loh=loh_map,
    )
    context = ReportContext(
        isolate_id=isolate or sample or read_report.sample or Path(vcf_path).stem,
        species=species,
        vcf_path=str(vcf_path),
        database=database_name,
        database_release=resolved_database_release,
        declared_ploidy=declared_ploidy,
        thresholds=zygosity_thresholds,
        coverage_path=(str(coverage_path) if coverage_path is not None else None),
    )
    return json.loads(
        json.dumps(
            to_dict(
                calls,
                context,
                read_report,
                annotation_report,
                loh_report,
                phase_report,
                loh_map=loh_map,
            )
        )
    )
