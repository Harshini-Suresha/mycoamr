"""Ploidy-aware annotation of fungal antimicrobial resistance variants."""

__version__ = "1.1.0"

from typing import Any

# Subpackages are imported here so that ``import mycoamr`` alone is enough to
# reach them: ``mycoamr.cohort.analyse(...)`` previously raised AttributeError
# because nothing bound the name. None of them imports this module (only
# ``mycoamr.cli`` does, and it is deliberately left out), and the heavy
# optional dependencies — pandas, statsmodels — are imported inside the
# functions that need them, so this stays cheap.
from mycoamr import (
    annotate,
    benchmark,
    cohort,
    databases,
    model,
    panels,
    report,
    variants,
    zygosity,
)
from mycoamr.annotate.match import AnnotatedCall, AnnotationReport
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
from mycoamr.panels.panel import Panel, get_panel
from mycoamr.variants.vcf import Variant, read_vcf
from mycoamr.zygosity.buffering import (
    DEFAULT_LOH_RESIDUAL_HET,
    DEFAULT_P_TRANS_UNRESOLVED,
    DEFAULT_TRANS_SWITCH_Q,
    MEASURED_P_TRANS_ON_UNRESOLVED_PAIRS,
    MEASURED_P_TRANS_UNRESOLVED,
    BufferingEstimate,
    BufferingPartner,
    p_no_wild_type_copy,
    p_trans_unresolved_at,
    p_trans_unresolved_for,
)
from mycoamr.zygosity.calibrate import (
    TransPriorCalibration,
    calibrate_trans_prior,
)
from mycoamr.zygosity.hmm import (
    DEFAULT_MEAN_TRACT,
    DEFAULT_RESIDUAL_RATE,
    MEASURED_MEAN_TRACT,
)
from mycoamr.zygosity.hmm import (
    DEFAULT_POSTERIOR as DEFAULT_LOH_POSTERIOR_THRESHOLD,
)
from mycoamr.zygosity.phase import Phase
from mycoamr.zygosity.posterior import (
    DEFAULT_CONCENTRATION,
    DEFAULT_ERROR_RATE,
    DEFAULT_PRIORS,
    DosagePosterior,
    DosageState,
    ZygosityPosterior,
    dosage_states,
    posterior_from_counts,
    posterior_from_counts_extended,
    validate_posterior_parameters,
)
from mycoamr.zygosity.thresholds import PRESETS, ZygosityThresholds, get_preset

#: Everything this package supports being imported from its top level: the
#: headline entry points, the types they hand back, the defaults a caller may
#: want to read or restate, and the nine subpackages.
#:
#: Names that collide across subpackages — ``analyse``, ``compare`` and
#: ``Call`` all mean different things in different ones — are deliberately
#: *not* flattened to this level. Reach them through the subpackage
#: (``mycoamr.cohort.analyse``, ``mycoamr.zygosity.analyse``) so the call site
#: still says which one it meant. Each subpackage carries its own ``__all__``.
__all__ = [
    "DEFAULT_CONCENTRATION",
    "DEFAULT_ERROR_RATE",
    "DEFAULT_LOH_POSTERIOR_THRESHOLD",
    "DEFAULT_LOH_RESIDUAL_HET",
    "DEFAULT_MEAN_TRACT",
    "DEFAULT_PRIORS",
    "DEFAULT_P_TRANS_UNRESOLVED",
    "DEFAULT_RESIDUAL_RATE",
    "DEFAULT_TRANS_SWITCH_Q",
    "MEASURED_MEAN_TRACT",
    "MEASURED_P_TRANS_ON_UNRESOLVED_PAIRS",
    "MEASURED_P_TRANS_UNRESOLVED",
    "PRESETS",
    "AnnotatedCall",
    "AnnotationReport",
    "BufferingEstimate",
    "BufferingPartner",
    "Call",
    "Confidence",
    "DosagePosterior",
    "DosageState",
    "MutationType",
    "Panel",
    "Phase",
    "Phenotype",
    "ResistanceRecord",
    "Sample",
    "StructuralChange",
    "Substitution",
    "TransPriorCalibration",
    "Variant",
    "Zygosity",
    "ZygosityPosterior",
    "ZygosityThresholds",
    "annotate",
    "annotate_vcf",
    "benchmark",
    "calibrate_trans_prior",
    "cohort",
    "databases",
    "dosage_states",
    "get_panel",
    "get_preset",
    "model",
    "p_no_wild_type_copy",
    "p_trans_unresolved_at",
    "p_trans_unresolved_for",
    "panels",
    "posterior_from_counts",
    "posterior_from_counts_extended",
    "read_vcf",
    "report",
    "validate_posterior_parameters",
    "variants",
    "zygosity",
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
    zygosity_posterior: bool = False,
    loh_posterior: bool = False,
    posterior_priors: tuple[float, float, float] = DEFAULT_PRIORS,
    posterior_error_rate: float = DEFAULT_ERROR_RATE,
    posterior_concentration: float = DEFAULT_CONCENTRATION,
    loh_hmm_mean_tract: int = DEFAULT_MEAN_TRACT,
    loh_hmm_residual_rate: float = DEFAULT_RESIDUAL_RATE,
    loh_hmm_posterior_threshold: float = DEFAULT_LOH_POSTERIOR_THRESHOLD,
    buffering: bool = False,
    buffering_loh_residual_het: float = DEFAULT_LOH_RESIDUAL_HET,
    buffering_p_trans_unresolved: float = DEFAULT_P_TRANS_UNRESOLVED,
    buffering_trans_q: float | None = DEFAULT_TRANS_SWITCH_Q,
    buffering_trans_block_bp: float | None = None,
) -> dict[str, Any]:
    """Analyze one VCF and return one structured, provenance-carrying result.

    The operation covers annotation and optionally LOH scanning and compound
    heterozygosity analysis. It does not perform alignment or variant calling;
    those steps must precede it.

    ``declared_ploidy`` is recorded as provenance only. It does not change
    genotype or allele-fraction interpretation; those remain derived from the
    VCF. When a local database file is supplied without an explicit release
    label, its SHA-256 digest is recorded instead of claiming a FungAMR release.
    ``database_name`` selects a built-in adapter and must be one of
    :data:`mycoamr.databases.ADAPTERS` (currently only ``"fungamr"``) when
    no ``database_path`` is given; MARDy/CanDRes adapters are explicitly
    not implemented in v1 (see :mod:`mycoamr.databases`). With a local
    file, ``database_name`` is only a provenance label for that file,
    which is parsed with the FungAMR schema.
    LOH ploidy comes from the species panel when available, otherwise from
    ``declared_ploidy``. Coverage is optional but recommended for distinguishing
    LOH from regions with no mapped reads.

    With ``zygosity_posterior=True`` each call carries
    ``zygosity_posterior`` — ``P(AA), P(Aa), P(aa)`` from the variant's
    actual retained read counts (``FORMAT/AD`` preferred; see
    :func:`mycoamr.zygosity.posterior_for_variant`) — and with
    ``loh_posterior=True`` each call carries ``loh_posterior``, the
    coverage-aware HMM's ``P(LOH)`` at its position. Both are ``None``
    per call when the evidence does not support them, and their
    parameters are recorded under ``provenance`` whenever enabled.
    ``loh_window``/``coverage_path`` apply to the HMM as well as to the
    window scan, so either may be supplied with ``loh_posterior=True``
    alone. Posterior parameters supplied without their switch are
    refused rather than silently ignored.

    With ``buffering=True`` each call additionally carries
    ``p_no_wild_type_copy`` — the joint probability that no wild-type
    copy of its gene remains, combining the zygosity posterior, the
    LOH posterior as a genotype prior, and phase with same-gene
    partners (see :mod:`mycoamr.zygosity.buffering`). It implies both
    posterior switches above; ``loh_window``/``coverage_path`` may be
    supplied with it alone.
    """
    import hashlib
    import json
    from pathlib import Path

    from mycoamr.annotate import ResistanceIndex, annotate
    from mycoamr.databases import ADAPTERS, fungamr
    from mycoamr.panels import canonical_gene, get_panel
    from mycoamr.report.render import ReportContext, to_dict
    from mycoamr.variants import load_coverage, read_vcf
    from mycoamr.zygosity import DEFAULT_WINDOW, LOHMap
    from mycoamr.zygosity import analyse as analyse_phase
    from mycoamr.zygosity import scan as scan_loh
    from mycoamr.zygosity import scan_hmm as scan_loh_hmm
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
    if database_path is None and database_name not in ADAPTERS:
        # No named MARDy/CanDRes adapter exists (see mycoamr.databases);
        # refuse rather than silently loading FungAMR under another name.
        # With a local file, database_name is a provenance label for that
        # file (parsed with the FungAMR schema) and is not validated.
        raise ValueError(
            f"unknown database {database_name!r}; available: "
            f"{sorted(ADAPTERS)} (MARDy/CanDRes adapters are not "
            "implemented; supply a local FungAMR-format file via "
            "database_path instead)"
        )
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
        ("zygosity_posterior", zygosity_posterior),
        ("loh_posterior", loh_posterior),
        ("buffering", buffering),
    ):
        if not isinstance(value, bool):
            raise ValueError(f"{name} must be a bool")
    if coverage_format not in ("auto", "bed", "depth"):
        raise ValueError("coverage_format must be 'auto', 'bed', or 'depth'")
    if coverage_path is not None and not loh and not loh_posterior and not buffering:
        raise ValueError(
            "coverage_path requires loh=True, loh_posterior=True, "
            "or buffering=True"
        )
    if loh_window is not None and (
        not isinstance(loh_window, int)
        or isinstance(loh_window, bool)
        or loh_window <= 0
    ):
        raise ValueError("loh_window must be a positive integer")
    if loh_window is not None and not loh and not loh_posterior and not buffering:
        raise ValueError(
            "loh_window requires loh=True, loh_posterior=True, "
            "or buffering=True"
        )
    if buffering:
        if not 0.0 <= buffering_loh_residual_het < 1.0:
            raise ValueError(
                "buffering_loh_residual_het must be in [0, 1), got "
                f"{buffering_loh_residual_het}"
            )
        if not 0.0 <= buffering_p_trans_unresolved <= 1.0:
            raise ValueError(
                "buffering_p_trans_unresolved must be in [0, 1], got "
                f"{buffering_p_trans_unresolved}"
            )
        if buffering_trans_q is not None and not (
            0.0 <= buffering_trans_q <= 0.5
        ):
            raise ValueError(
                "buffering_trans_q must be in [0, 0.5] or None, got "
                f"{buffering_trans_q}"
            )
        if buffering_trans_block_bp is not None and not (
            buffering_trans_block_bp > 0
        ):
            raise ValueError(
                "buffering_trans_block_bp must be positive or None, got "
                f"{buffering_trans_block_bp}"
            )
    else:
        if buffering_loh_residual_het != DEFAULT_LOH_RESIDUAL_HET:
            raise ValueError(
                "buffering_loh_residual_het requires buffering=True"
            )
        if buffering_p_trans_unresolved != DEFAULT_P_TRANS_UNRESOLVED:
            raise ValueError(
                "buffering_p_trans_unresolved requires buffering=True"
            )
        if buffering_trans_q != DEFAULT_TRANS_SWITCH_Q:
            raise ValueError("buffering_trans_q requires buffering=True")
        if buffering_trans_block_bp is not None:
            raise ValueError("buffering_trans_block_bp requires buffering=True")

    normalised_priors = DEFAULT_PRIORS
    if zygosity_posterior or buffering:
        normalised_priors = validate_posterior_parameters(
            posterior_priors, posterior_error_rate, posterior_concentration
        )
    else:
        try:
            priors_differ = tuple(posterior_priors) != DEFAULT_PRIORS
        except TypeError:
            priors_differ = True
        if priors_differ:
            raise ValueError(
                "posterior_priors requires zygosity_posterior=True or buffering=True"
            )
        if posterior_error_rate != DEFAULT_ERROR_RATE:
            raise ValueError(
                "posterior_error_rate requires zygosity_posterior=True or buffering=True"
            )
        if posterior_concentration != DEFAULT_CONCENTRATION:
            raise ValueError(
                "posterior_concentration requires zygosity_posterior=True or buffering=True"
            )
    if loh_posterior or buffering:
        if (
            not isinstance(loh_hmm_mean_tract, int)
            or isinstance(loh_hmm_mean_tract, bool)
            or loh_hmm_mean_tract <= 0
        ):
            raise ValueError("loh_hmm_mean_tract must be a positive integer")
        if not 0.0 <= loh_hmm_residual_rate < 1.0:
            raise ValueError(
                "loh_hmm_residual_rate must be in [0, 1), got "
                f"{loh_hmm_residual_rate}"
            )
        if not 0.0 < loh_hmm_posterior_threshold < 1.0:
            raise ValueError(
                "loh_hmm_posterior_threshold must be in (0, 1), got "
                f"{loh_hmm_posterior_threshold}"
            )
    else:
        if loh_hmm_mean_tract != DEFAULT_MEAN_TRACT:
            raise ValueError(
                "loh_hmm_mean_tract requires loh_posterior=True or buffering=True"
            )
        if loh_hmm_residual_rate != DEFAULT_RESIDUAL_RATE:
            raise ValueError(
                "loh_hmm_residual_rate requires loh_posterior=True or buffering=True"
            )
        if loh_hmm_posterior_threshold != DEFAULT_LOH_POSTERIOR_THRESHOLD:
            raise ValueError(
                "loh_hmm_posterior_threshold requires loh_posterior=True or buffering=True"
            )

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

    loh_hmm_report = None
    posterior_window = loh_window or DEFAULT_WINDOW
    if loh_posterior or buffering:
        analysis_ploidy = (
            panel.ploidy if panel is not None else declared_ploidy
        )
        loh_hmm_report = scan_loh_hmm(
            variants,
            species,
            contig_lengths=read_report.contig_lengths or None,
            ploidy=analysis_ploidy,
            window_size=posterior_window,
            covered_regions=covered_regions,
            mean_tract=loh_hmm_mean_tract,
            residual_rate=loh_hmm_residual_rate,
            posterior_threshold=loh_hmm_posterior_threshold,
        )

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
        zygosity_posterior=zygosity_posterior,
        loh_posterior=loh_posterior,
        posterior_priors=normalised_priors,
        posterior_error_rate=posterior_error_rate,
        posterior_concentration=posterior_concentration,
        loh_hmm_report=loh_hmm_report,
        buffering=buffering,
        buffering_loh_residual_het=buffering_loh_residual_het,
        buffering_p_trans_unresolved=buffering_p_trans_unresolved,
        buffering_trans_q=buffering_trans_q,
        buffering_trans_block_bp=buffering_trans_block_bp,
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
        zygosity_posterior=zygosity_posterior or buffering,
        loh_posterior=loh_posterior or buffering,
        posterior_priors=normalised_priors,
        posterior_error_rate=posterior_error_rate,
        posterior_concentration=posterior_concentration,
        loh_posterior_window=(
            posterior_window if (loh_posterior or buffering) else None
        ),
        loh_hmm_mean_tract=loh_hmm_mean_tract,
        loh_hmm_residual_rate=loh_hmm_residual_rate,
        loh_hmm_posterior_threshold=loh_hmm_posterior_threshold,
        buffering=buffering,
        buffering_loh_residual_het=buffering_loh_residual_het,
        buffering_p_trans_unresolved=buffering_p_trans_unresolved,
        buffering_trans_q=buffering_trans_q,
        buffering_trans_block_bp=buffering_trans_block_bp,
    )
    result: dict[str, Any] = json.loads(
        json.dumps(
            to_dict(
                calls,
                context,
                read_report,
                annotation_report,
                loh_report,
                phase_report,
                loh_map=loh_map,
                loh_hmm_report=loh_hmm_report,
            )
        )
    )
    return result
