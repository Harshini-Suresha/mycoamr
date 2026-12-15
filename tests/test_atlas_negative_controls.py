import csv
import gzip
from pathlib import Path

import pytest

from examples.atlas_negative_controls import (
    WindowFeatures,
    _holm,
    _unique_kmer_fractions_python,
    assign_coverage_quartiles,
    block_label_permutation_null,
    circular_shift_label_permutation_null,
    covariate_matched_label_permutation_null,
    label_permutation_null,
    panel_enrichment,
    panel_rates_by_quartile,
    polymorphic,
    read_panel_intervals,
    read_per_run,
    read_run_qc,
    render_markdown,
    run,
    stratified_label_permutation_null,
    unique_kmer_fractions,
    window_counts,
    window_features,
)


def _atlas_row(run_id: str, window: tuple[str, int, int], loh: bool) -> list[str]:
    return [
        run_id,
        "study",
        window[0],
        str(window[1]),
        str(window[2]),
        "10000",
        "0" if loh else "10",
        "10" if loh else "0",
        "1" if loh else "0",
    ]


def _write_atlas(path: Path, rows: list[list[str]], *, compress: bool = False) -> None:
    opener = gzip.open if compress else open
    with opener(path, "wt", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(
            ["run", "study", "contig", "start", "end", "covered_bp", "het", "hom", "loh"]
        )
        writer.writerows(rows)


def _gff_line(contig: str, start: int, end: int, attributes: str) -> str:
    return f"{contig}\tRefSeq\tgene\t{start}\t{end}\t.\t+\t.\t{attributes}"


def test_polymorphic_rule() -> None:
    assert polymorphic(4, 2, 2)
    assert not polymorphic(3, 2, 1)  # only one non-LOH run
    assert not polymorphic(2, 2, 0)  # too few assessed runs
    assert not polymorphic(4, 1, 3)


def test_label_permutation_is_deterministic_and_preserves_burden() -> None:
    runs = [f"r{index}" for index in range(6)]
    windows = {("chr", 0, 10): 0, ("chr", 10, 20): 1, ("chr", 20, 30): 2}
    per_run = {}
    for index, run_id in enumerate(runs):
        per_run[run_id] = {
            ("chr", 0, 10): index < 3,
            ("chr", 10, 20): index >= 3,
            ("chr", 20, 30): False,
        }
    observed = 2
    first = label_permutation_null(
        per_run, windows, observed, permutations=50, seed=7
    )
    second = label_permutation_null(
        per_run, windows, observed, permutations=50, seed=7
    )
    assert first == second
    assert 0.0 < first["p"] <= 1.0
    assert first["p"] <= 2 * first["p_lower"]
    assert first["p"] <= 2 * first["p_upper"]
    assert first["null_min"] <= first["null_mean"] <= first["null_max"]
    assert first["observed"] == observed


def test_panel_intervals_resolve_reference_synonyms(tmp_path: Path) -> None:
    gff = tmp_path / "test.gff"
    gff.write_text(
        "##gff-version 3\n"
        + _gff_line(
            "chr",
            101,
            200,
            "ID=gene-1;Name=GSC1;gene=GSC1;gbkey=Gene",
        )
        + "\n"
        + _gff_line(
            "chr",
            301,
            400,
            "ID=gene-2;Name=ERG11;gene=ERG11;gbkey=Gene",
        )
        + "\n"
        + _gff_line(
            "chr",
            501,
            600,
            "ID=gene-3;Name=CTA2;gene=CTA2;gbkey=Gene",
        )
        + "\n",
        encoding="utf-8",
    )
    intervals, found = read_panel_intervals(gff, frozenset({"FKS1", "ERG11"}))
    assert found == ["ERG11", "FKS1"]
    assert sorted(gene for _, _, gene in intervals["chr"]) == ["ERG11", "FKS1"]


def test_panel_enrichment_matches_same_chromosome_and_run_count() -> None:
    windows = [("chr", index * 10, index * 10 + 10) for index in range(6)]
    per_run = {}
    for run_index in range(6):
        per_run[f"r{run_index}"] = {
            window: window == windows[0] for window in windows
        }
    intervals = {"chr": [(1, 10, "FKS1")]}
    result = panel_enrichment(per_run, intervals, permutations=20, seed=3)
    assert result["panel_windows"] == 1
    assert result["matching"] == {
        "exact": 1,
        "adjacent_runs": 0,
        "same_contig": 0,
        "skipped": 0,
    }
    assert result["panel_loh_rate"] == 1.0
    assert result["non_panel_loh_rate"] == 0.0
    assert result["observed_rate_delta"] == 1.0
    assert result["p_rate_delta"] <= 0.1
    assert result["panel_polymorphic_windows"] == 0


def test_holm_adjustment() -> None:
    assert _holm([0.01, 0.04]) == [0.02, 0.04]
    assert _holm([0.04, 0.01]) == [0.04, 0.02]
    assert _holm([0.5]) == [0.5]


def test_run_reads_gzip_and_hashes_inputs(tmp_path: Path) -> None:
    atlas = tmp_path / "atlas.tsv.gz"
    rows = [
        _atlas_row(f"r{index}", ("chr", 0, 10), index < 3)
        for index in range(6)
    ]
    rows += [
        _atlas_row(f"r{index}", ("chr", 10, 20), index >= 3)
        for index in range(6)
    ]
    _write_atlas(atlas, rows, compress=True)
    gff = tmp_path / "test.gff"
    gff.write_text(
        _gff_line("chr", 1, 10, "ID=gene-1;Name=ERG11;gene=ERG11") + "\n",
        encoding="utf-8",
    )
    report = run(atlas, gff, permutations=20, seed=11, protocol_path=None)
    assert report["inputs"]["atlas_sha256"]
    assert report["window_universe"] == {
        "runs": 6,
        "windows": 2,
        "polymorphic_windows": 2,
    }
    assert report["recurrence_permutation"]["permutations"] == 20
    assert report["panel_enrichment"]["panel_windows"] == 1


def test_coverage_quartile_assignment_deterministic_counts_and_ties() -> None:
    # Insertion order must not matter; run id breaks coverage ties.
    coverage = {
        "h": 1.0,
        "a": 0.90,
        "g": 0.99,
        "c": 0.92,
        "b": 0.91,
        "f": 0.96,
        "d": 0.92,  # tie with c at the Q2 boundary region
        "e": 0.95,
        "below": 0.89,  # below the 0.90 gate: excluded
        "zero": 0.0,
    }
    first = assign_coverage_quartiles(coverage)
    second = assign_coverage_quartiles(dict(reversed(list(coverage.items()))))
    assert first == second
    assert first == {
        "Q1": ("a", "b"),
        "Q2": ("c", "d"),
        "Q3": ("e", "f"),
        "Q4": ("g", "h"),
    }
    # Uneven n: sizes differ by at most one, remainder to earlier quartiles.
    ten = {f"r{index}": 0.90 + 0.01 * index for index in range(10)}
    quartiles = assign_coverage_quartiles(ten)
    assert [len(quartiles[label]) for label in ("Q1", "Q2", "Q3", "Q4")] == [3, 3, 2, 2]
    assert quartiles["Q1"] == ("r0", "r1", "r2")
    assert quartiles["Q4"] == ("r8", "r9")
    with pytest.raises(ValueError, match="at least 4 usable"):
        assign_coverage_quartiles({"a": 0.95, "b": 0.96, "c": 0.97})


def test_read_run_qc_and_stratified_permutation_determinism(tmp_path: Path) -> None:
    qc = tmp_path / "run_qc.tsv"
    qc.write_text(
        "run\tstudy\tgenome_coverage\n"
        "r0\ts0\t0.90\n"
        "r1\ts1\t0.91\n"
        "r2\ts2\t0.92\n"
        "r3\ts3\t0.92\n"
        "r4\ts4\t0.95\n"
        "r5\ts5\t0.96\n"
        "r6\ts6\t0.99\n"
        "r7\ts7\t1.0\n"
        "rx\tsx\t0.50\n",
        encoding="utf-8",
    )
    coverage = read_run_qc(qc)
    assert coverage["r0"] == 0.90
    assert coverage["rx"] == 0.50
    quartiles = assign_coverage_quartiles(coverage, runs=[f"r{i}" for i in range(8)])
    assert quartiles["Q1"] == ("r0", "r1")

    runs = [f"r{index}" for index in range(6)]
    windows = {("chr", 0, 10): 0, ("chr", 10, 20): 1, ("chr", 20, 30): 2}
    per_run = {}
    for index, run_id in enumerate(runs):
        per_run[run_id] = {
            ("chr", 0, 10): index < 3,
            ("chr", 10, 20): index >= 3,
            ("chr", 20, 30): False,
        }
    # Quartiles need not be the coverage quartiles for this unit check; they
    # must partition the runs. Use a fixed partition and check determinism.
    partition = {
        "Q1": ("r0", "r1"),
        "Q2": ("r2", "r3"),
        "Q3": ("r4",),
        "Q4": ("r5",),
    }
    first = stratified_label_permutation_null(
        per_run, windows, 2, partition, permutations=50, seed=7
    )
    second = stratified_label_permutation_null(
        per_run, windows, 2, partition, permutations=50, seed=7
    )
    assert first == second
    assert first["observed"] == 2
    assert first["seed"] == 7
    assert first["stratified_by"] == "coverage_quartile"
    assert 0.0 < first["p"] <= 1.0
    with pytest.raises(ValueError, match="partition"):
        stratified_label_permutation_null(
            per_run, windows, 2, {"Q1": ("r0",)}, permutations=5, seed=7
        )


def _write_qc(path: Path, run_ids: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(["run", "study", "genome_coverage"])
        for index, run_id in enumerate(run_ids):
            # 16 runs climbing 0.90..1.0-ish; quartile blocks of 4 by rank.
            writer.writerow([run_id, "study", f"{0.90 + 0.005 * index:.4f}"])


def test_stratified_run_preserves_unstratified_primary(tmp_path: Path) -> None:
    run_ids = [f"r{index}" for index in range(16)]
    windows_list = [("chr", index * 10, index * 10 + 10) for index in range(3)]
    rows = []
    for index, run_id in enumerate(run_ids):
        for window_index, window in enumerate(windows_list):
            # First window LOH in half the runs, second in the other half,
            # third never: polymorphic windows exist in the full set.
            loh = (window_index == 0 and index < 8) or (
                window_index == 1 and index >= 8
            )
            rows.append(_atlas_row(run_id, window, loh))
    atlas = tmp_path / "atlas.tsv.gz"
    _write_atlas(atlas, rows, compress=True)
    gff = tmp_path / "test.gff"
    gff.write_text(
        _gff_line("chr", 1, 10, "ID=gene-1;Name=ERG11;gene=ERG11") + "\n",
        encoding="utf-8",
    )
    qc = tmp_path / "run_qc.tsv"
    _write_qc(qc, run_ids)

    plain = run(atlas, gff, permutations=20, seed=11, protocol_path=None)
    # Unstratified path is unchanged: no stratification section or QC inputs.
    assert "coverage_stratification" not in plain
    assert "qc" not in plain["inputs"]
    assert "stratify_coverage_quartiles" not in plain["parameters"]

    stratified = run(
        atlas,
        gff,
        permutations=20,
        seed=11,
        protocol_path=None,
        qc_path=qc,
        stratify_coverage_quartiles=True,
    )
    # Primary results identical to the unstratified run at the same seed.
    assert stratified["recurrence_permutation"] == plain["recurrence_permutation"]
    assert stratified["panel_enrichment"] == plain["panel_enrichment"]
    assert stratified["window_universe"] == plain["window_universe"]
    assert stratified["inputs"]["qc_sha256"]

    section = stratified["coverage_stratification"]
    assert [len(section["quartiles"][q]["runs"]) for q in ("Q1", "Q2", "Q3", "Q4")] == [4, 4, 4, 4]
    # First/last quartile coverage extremes follow the synthetic QC ladder.
    assert section["quartiles"]["Q1"]["runs"] == run_ids[:4]
    assert section["quartiles"]["Q4"]["runs"] == run_ids[12:]
    by_quartile = section["control1_by_quartile"]
    assert [entry["quartile"] for entry in by_quartile] == ["Q1", "Q2", "Q3", "Q4"]
    assert [entry["seed"] for entry in by_quartile] == [112, 113, 114, 115]
    assert all(entry["n_runs"] == 4 for entry in by_quartile)
    assert section["control1_stratified_combined"]["seed"] == 211
    assert section["control1_stratified_combined"]["observed"] == plain["recurrence_permutation"]["observed"]

    descriptive = section["control2_panel_rates_by_quartile_descriptive"]
    assert [entry["quartile"] for entry in descriptive] == ["Q1", "Q2", "Q3", "Q4"]
    for entry in descriptive:
        assert entry["descriptive_only"] is True
        assert "p_rate_delta" not in entry  # descriptive only, no new test
        assert entry["panel_loh_rate"] is not None
        assert entry["non_panel_loh_rate"] is not None

    # Re-running stratified is deterministic in the stratified section.
    again = run(
        atlas,
        gff,
        permutations=20,
        seed=11,
        protocol_path=None,
        qc_path=qc,
        stratify_coverage_quartiles=True,
    )
    assert again["coverage_stratification"] == section


def test_panel_rates_by_quartile_are_descriptive() -> None:
    per_run = {
        f"r{index}": {
            ("chr", 0, 10): index < 3,
            ("chr", 10, 20): False,
            ("chr", 20, 30): index >= 3,
        }
        for index in range(6)
    }
    quartiles = {"Q1": ("r0", "r1"), "Q2": ("r2", "r3"), "Q3": ("r4",), "Q4": ("r5",)}
    intervals = {"chr": [(1, 10, "ERG11")]}
    rates = panel_rates_by_quartile(per_run, intervals, quartiles)
    assert rates[0]["quartile"] == "Q1"
    assert rates[0]["panel_loh_rate"] == 1.0
    assert rates[0]["non_panel_loh_rate"] == 0.0
    assert rates[0]["observed_rate_delta"] == 1.0
    assert all(entry["descriptive_only"] for entry in rates)


def test_stratify_requires_qc(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="--qc is required"):
        run(
            tmp_path / "missing.tsv.gz",
            tmp_path / "missing.gff",
            permutations=5,
            seed=1,
            protocol_path=None,
            stratify_coverage_quartiles=True,
        )


def _feature(
    gc: float, *, genes: int = 1, kmer: float = 1.0, length: int = 10
) -> WindowFeatures:
    return WindowFeatures(
        length_bp=length,
        gc_fraction=gc,
        gene_count=genes,
        gene_bp_fraction=0.5,
        unique_kmer_fraction=kmer,
    )


def test_window_features_gc_gene_density_and_kmer_proxy(tmp_path: Path) -> None:
    import random

    rng = random.Random(42)
    unique_seq = "".join(rng.choice("ACGT") for _ in range(40))
    repeat_seq = "ACGTACGTAC" * 4
    fasta = tmp_path / "test.fa"
    fasta.write_text(f">chr\n{unique_seq}{repeat_seq}\n", encoding="utf-8")
    gff = tmp_path / "test.gff"
    gff.write_text(
        _gff_line("chr", 1, 10, "ID=g1") + "\n"
        + _gff_line("chr", 6, 15, "ID=g2") + "\n"
        + _gff_line("chr", 41, 80, "ID=g3") + "\n",
        encoding="utf-8",
    )
    windows = [("chr", 0, 40), ("chr", 40, 80), ("chr", 0, 10)]
    features = window_features(fasta, gff, windows, k=6)
    # Two genes overlap [0, 40); their merged span is 15 bp of 40.
    assert features[("chr", 0, 40)].gene_count == 2
    assert features[("chr", 0, 40)].gene_bp_fraction == 15 / 40
    assert features[("chr", 40, 80)].gene_count == 1
    assert features[("chr", 40, 80)].gene_bp_fraction == 1.0
    # Random sequence: every 6-mer is a singleton; the tandem repeat: none.
    assert features[("chr", 0, 40)].unique_kmer_fraction == 1.0
    assert features[("chr", 40, 80)].unique_kmer_fraction == 0.0

    gc_fasta = tmp_path / "gc.fa"
    gc_fasta.write_text(">chr\nGGGGCCCCAA" + "A" * 10 + "\n", encoding="utf-8")
    gc_features = window_features(
        gc_fasta, gff, [("chr", 0, 10), ("chr", 10, 20)], k=6
    )
    assert gc_features[("chr", 0, 10)].gc_fraction == 0.8
    assert gc_features[("chr", 10, 20)].gc_fraction == 0.0

    seqs = {"chr": unique_seq + repeat_seq}
    assert unique_kmer_fractions(seqs, windows[:2], k=6) == (
        _unique_kmer_fractions_python(seqs, windows[:2], k=6)
    )
    with pytest.raises(ValueError, match="outside FASTA"):
        window_features(fasta, gff, [("chr", 0, 10_000)], k=6)


def test_covariate_matched_permutation_keeps_labels_in_stratum() -> None:
    wins = [("chr", index * 10, index * 10 + 10) for index in range(6)]
    windows = {window: index for index, window in enumerate(wins)}
    per_run = {
        f"r{run_index}": {
            window: run_index < 3 and window in wins[:3] for window in wins
        }
        for run_index in range(6)
    }
    observed = sum(
        value.polymorphic for value in window_counts(per_run).values()
    )
    assert observed == 3
    features = {
        window: _feature(0.7 if index < 3 else 0.3)
        for index, window in enumerate(wins)
    }
    matched = covariate_matched_label_permutation_null(
        per_run, windows, observed, features, permutations=50, seed=7
    )
    # Every run's LOH labels sit in the high-GC stratum with k == stratum
    # size, so the matched null cannot move them: it is degenerate at the
    # observed count, unlike the primary permuter.
    assert matched["null_min"] == matched["null_max"] == observed
    assert matched["stratified_by"] == "gc_gene_density_mappability"
    unmatched = label_permutation_null(
        per_run, windows, observed, permutations=50, seed=7
    )
    assert unmatched["null_min"] < observed or unmatched["null_max"] > observed
    again = covariate_matched_label_permutation_null(
        per_run, windows, observed, features, permutations=50, seed=7
    )
    assert again == matched
    with pytest.raises(ValueError, match="features missing"):
        covariate_matched_label_permutation_null(
            per_run, windows, observed, {}, permutations=5, seed=7
        )


def test_block_permutation_preserves_full_tracts() -> None:
    wins = [("chr", index * 10, index * 10 + 10) for index in range(6)]
    windows = {window: index for index, window in enumerate(wins)}
    per_run = {
        f"r{run_index}": {window: run_index < 3 for window in wins}
        for run_index in range(6)
    }
    observed = sum(
        value.polymorphic for value in window_counts(per_run).values()
    )
    assert observed == 6
    # Blocks of 3 are entirely LOH or entirely non-LOH in every run, so
    # shuffling whole blocks cannot change the polymorphic count.
    blocked = block_label_permutation_null(
        per_run, windows, observed, permutations=20, seed=7, block_size=3
    )
    assert blocked["null_min"] == blocked["null_max"] == observed
    assert blocked["block_size"] == 3
    again = block_label_permutation_null(
        per_run, windows, observed, permutations=20, seed=7, block_size=3
    )
    assert again == blocked
    with pytest.raises(ValueError, match="block_size"):
        block_label_permutation_null(
            per_run, windows, observed, permutations=5, seed=7, block_size=0
        )


def test_panel_enrichment_covariate_tiers_and_fallback() -> None:
    wins = [("chr", index * 10, index * 10 + 10) for index in range(4)]
    per_run = {
        f"r{run_index}": {window: window == wins[0] for window in wins}
        for run_index in range(6)
    }
    intervals = {"chr": [(1, 10, "FKS1")]}
    features = {
        wins[0]: _feature(0.9),
        wins[1]: _feature(0.9),
        wins[2]: _feature(0.1),
        wins[3]: _feature(0.1),
    }
    result = panel_enrichment(
        per_run, intervals, permutations=20, seed=3, window_features=features
    )
    # Only wins[1] shares the panel window's GC quartile, so the donor
    # must come from the fully matched tier.
    assert result["matching"]["exact_covariates"] == 1
    assert sum(result["matching"].values()) == 1
    assert result["matching_covariates"]["gc_fraction"]["edges"] == [0.1, 0.5, 0.9]
    assert result["matching_includes_window_length"] is True

    features[wins[1]] = _feature(0.1)
    fallback = panel_enrichment(
        per_run, intervals, permutations=20, seed=3, window_features=features
    )
    # No donor shares the panel GC quartile: widen to the primary tier.
    assert fallback["matching"]["exact_covariates"] == 0
    assert fallback["matching"]["exact"] == 1

    legacy = panel_enrichment(per_run, intervals, permutations=20, seed=3)
    assert set(legacy["matching"]) == {
        "exact",
        "adjacent_runs",
        "same_contig",
        "skipped",
    }
    assert "matching_covariates" not in legacy


def test_gc_matched_run_preserves_primary(tmp_path: Path) -> None:
    run_ids = [f"r{index}" for index in range(16)]
    wins = [("chr", index * 10, index * 10 + 10) for index in range(3)]
    rows = []
    for index, run_id in enumerate(run_ids):
        for window_index, window in enumerate(wins):
            loh = (window_index == 0 and index < 8) or (
                window_index == 1 and index >= 8
            )
            rows.append(_atlas_row(run_id, window, loh))
    atlas = tmp_path / "atlas.tsv.gz"
    _write_atlas(atlas, rows, compress=True)
    gff = tmp_path / "test.gff"
    gff.write_text(
        _gff_line("chr", 1, 10, "ID=gene-1;Name=ERG11;gene=ERG11") + "\n",
        encoding="utf-8",
    )
    fasta = tmp_path / "test.fa"
    fasta.write_text(">chr\n" + "ACGT" * 8 + "\n", encoding="utf-8")

    plain = run(atlas, gff, permutations=20, seed=11, protocol_path=None)
    assert "gc_matched_sensitivity" not in plain
    assert "fasta" not in plain["inputs"]

    matched = run(
        atlas,
        gff,
        permutations=20,
        seed=11,
        protocol_path=None,
        fasta_path=fasta,
        gc_matched=True,
    )
    assert matched["recurrence_permutation"] == plain["recurrence_permutation"]
    assert matched["panel_enrichment"] == plain["panel_enrichment"]
    assert matched["window_universe"] == plain["window_universe"]
    assert matched["inputs"]["fasta_sha256"]
    assert matched["parameters"]["gc_matched"] is True

    section = matched["gc_matched_sensitivity"]
    assert section["control1_covariate_matched"]["seed"] == 311
    assert section["control1_block_permutation"]["seed"] == 411
    assert section["control1_circular_shift"]["seed"] == 511
    assert [
        entry["block_size"]
        for entry in section["control1_block_size_sensitivity"]
    ] == [3, 10]
    assert [
        entry["seed"] for entry in section["control1_block_size_sensitivity"]
    ] == [412, 413]
    diagnostics = section["control1_covariate_matched"]["strata_diagnostics"]
    assert 0.0 <= diagnostics["movable_fraction"] <= 1.0
    assert diagnostics["min_stratum_size"] >= 1
    assert "covariate_balance" in section["control2_panel_enrichment_gc_matched"]
    assert "smd_panel_vs_non_panel" in section["covariates"]["gc_fraction"]
    assert section["control2_panel_enrichment_gc_matched"]["seed"] == 312
    assert section["covariates"]["gc_fraction"]["panel_mean"] is not None
    assert len(section["window_features"]) == 3

    markdown = render_markdown(matched)
    assert "GC/gene-density/mappability-matched sensitivity" in markdown
    assert "sequence-mappability proxy" not in markdown  # wording guard
    assert "unique-kmer mappability (a sequence proxy" in markdown
    assert "but not GC, gene density" not in markdown


def test_circular_shift_preserves_full_and_empty_tracts() -> None:
    wins = [("chr", index * 10, index * 10 + 10) for index in range(6)]
    windows = {window: index for index, window in enumerate(wins)}
    per_run = {
        f"r{run_index}": {window: run_index < 3 for window in wins}
        for run_index in range(6)
    }
    observed = sum(
        value.polymorphic for value in window_counts(per_run).values()
    )
    assert observed == 6
    # Every run is entirely LOH or entirely non-LOH, so any rotation is
    # the identity on labels and the null is degenerate at observed.
    shifted = circular_shift_label_permutation_null(
        per_run, windows, observed, permutations=20, seed=7
    )
    assert shifted["null_min"] == shifted["null_max"] == observed
    assert shifted["stratified_by"] == "circular_shift"
    again = circular_shift_label_permutation_null(
        per_run, windows, observed, permutations=20, seed=7
    )
    assert again == shifted


def test_circular_shift_moves_single_labels_around_chromosome() -> None:
    wins = [("chr", index * 10, index * 10 + 10) for index in range(6)]
    windows = {window: index for index, window in enumerate(wins)}
    # One LOH window per run, at a different position in each run.
    per_run = {
        f"r{run_index}": {window: position == run_index for position, window in enumerate(wins)}
        for run_index in range(6)
    }
    observed = sum(
        value.polymorphic for value in window_counts(per_run).values()
    )
    assert observed == 0
    shifted = circular_shift_label_permutation_null(
        per_run, windows, observed, permutations=50, seed=7
    )
    assert shifted["observed"] == 0
    assert 0.0 < shifted["p"] <= 1.0
    # Random rotations scatter the six single labels, so some windows
    # accumulate >= 2 LOH runs in some permutations.
    assert shifted["null_max"] >= 1
    other = circular_shift_label_permutation_null(
        per_run, windows, observed, permutations=50, seed=8
    )
    assert other["null_mean"] != shifted["null_mean"] or (
        other["null_max"] != shifted["null_max"]
    )


def test_gc_matched_requires_fasta(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="--fasta is required"):
        run(
            tmp_path / "missing.tsv.gz",
            tmp_path / "missing.gff",
            permutations=5,
            seed=1,
            protocol_path=None,
            gc_matched=True,
        )


def test_read_per_run_rejects_duplicates(tmp_path: Path) -> None:
    atlas = tmp_path / "atlas.tsv"
    rows = [
        _atlas_row("r1", ("chr", 0, 10), True),
        _atlas_row("r1", ("chr", 0, 10), False),
    ]
    _write_atlas(atlas, rows)
    with pytest.raises(ValueError, match="duplicate window"):
        read_per_run(atlas)
