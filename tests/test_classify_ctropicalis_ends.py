import random
from pathlib import Path

from examples.classify_ctropicalis_ends import classify, locate_end, run


def _chromosomes(length: int = 30_000) -> dict[str, str]:
    rng = random.Random(7)
    return {"chr1": "".join(rng.choice("ACGT") for _ in range(length))}


def test_locate_end_maps_a_unique_anchor() -> None:
    chromosomes = _chromosomes()
    sequence = chromosomes["chr1"]
    found = locate_end(sequence[:8_000], "left", chromosomes)
    assert found is not None
    assert found["chromosome"] == "chr1"
    assert found["position"] == 100
    assert found["distance_to_end_bp"] == 100


def test_locate_end_returns_none_for_uninformative_sequence() -> None:
    assert locate_end("A" * 8_000, "left", _chromosomes()) is None


def test_classify_labels_terminal_interior_and_unmapped() -> None:
    chromosomes = _chromosomes()
    sequence = chromosomes["chr1"]
    scaffolds = {
        "scaf_terminal": sequence[:15_000],
        "scaf_unmapped": "A" * 9_000,
    }
    rows = classify(scaffolds, chromosomes, flank_bp=1_000)
    by_key = {(row["scaffold"], row["side"]): row for row in rows}
    assert by_key[("scaf_terminal", "left")]["class"] == "terminal"
    assert by_key[("scaf_terminal", "right")]["class"] == "interior"
    assert by_key[("scaf_unmapped", "left")]["class"] == "unmapped"
    assert by_key[("scaf_unmapped", "right")]["class"] == "unmapped"


def test_run_writes_counts_and_provenance(tmp_path: Path) -> None:
    scaffolds = tmp_path / "scaffolds.fa"
    scaffolds.write_text(">scaf1\n" + _chromosomes()["chr1"][:15_000] + "\n")
    chromosomes = tmp_path / "chromosomes.fa"
    chromosomes.write_text(">chr1\n" + _chromosomes()["chr1"] + "\n")
    report = run(scaffolds, chromosomes, flank_bp=1_000)
    assert report["counts"] == {"terminal": 1, "interior": 1}
    assert report["terminal_ends"] == ["scaf1:left"]
    assert report["parameters"]["flank_bp"] == 1_000
