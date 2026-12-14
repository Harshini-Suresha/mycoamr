import csv
import gzip

import pytest

from examples.heldout_atlas_validation import analyze_fixed_split


def _write_partition(tmp_path, prefix):
    atlas_path = tmp_path / f"{prefix}_atlas.tsv.gz"
    qc_path = tmp_path / f"{prefix}_run_qc.tsv"
    assignments = {}
    with qc_path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(["run", "study", "genome_coverage"])
        for index in range(45):
            run = f"{prefix}R{index:02}"
            study = f"{prefix}S{index:02}"
            coverage = 1.0 if index < 4 else 0.89
            writer.writerow([run, study, coverage])
            assignments[run] = study

    with gzip.open(atlas_path, "wt", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(
            [
                "run",
                "study",
                "contig",
                "start",
                "end",
                "covered_bp",
                "het",
                "hom",
                "loh",
            ]
        )
        for index in range(4):
            writer.writerow(
                [
                    f"{prefix}R{index:02}",
                    f"{prefix}S{index:02}",
                    "C1",
                    0,
                    10_000,
                    10_000,
                    0,
                    0,
                    int(index < 2),
                ]
            )
    return atlas_path, qc_path, assignments


def _write_manifest(tmp_path, discovery, validation):
    manifest_path = tmp_path / "atlas_partition_manifest.tsv"
    with manifest_path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(["partition", "run", "study"])
        writer.writerows(("A", run, study) for run, study in discovery.items())
        writer.writerows(("B", run, study) for run, study in validation.items())
    return manifest_path


def test_fixed_split_uses_frozen_partitions_and_atlas_rule(tmp_path):
    discovery_atlas, discovery_qc, discovery = _write_partition(tmp_path, "A")
    validation_atlas, validation_qc, validation = _write_partition(tmp_path, "B")
    manifest = _write_manifest(tmp_path, discovery, validation)

    report = analyze_fixed_split(
        discovery_atlas,
        discovery_qc,
        validation_atlas,
        validation_qc,
        manifest,
    )

    assert report["split_mode"] == "frozen_a_b"
    assert report["candidate_count"] == 1
    assert report["replicated_count"] == 1
    assert report["candidates"][0]["training_assessed"] == 4
    assert report["discovery_usable_runs"] == 4
    assert len(report["discovery_excluded_runs"]) == 41


def test_fixed_split_rejects_qc_from_wrong_partition(tmp_path):
    discovery_atlas, discovery_qc, discovery = _write_partition(tmp_path, "A")
    _, _, validation = _write_partition(tmp_path, "B")
    manifest = _write_manifest(tmp_path, discovery, validation)

    with pytest.raises(ValueError, match="does not match the frozen partition"):
        analyze_fixed_split(
            discovery_atlas,
            discovery_qc,
            discovery_atlas,
            discovery_qc,
            manifest,
        )
