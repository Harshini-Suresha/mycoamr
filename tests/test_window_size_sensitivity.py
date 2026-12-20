"""Re-binning rules for the window-size sensitivity script."""

from examples.window_size_sensitivity import COLUMNS, aggregate


def _row(run: str, contig: str, start: int, covered: int, het: int) -> dict[str, str]:
    return {
        "run": run,
        "study": "S",
        "contig": contig,
        "start": str(start),
        "end": str(start + 10_000),
        "covered_bp": str(covered),
        "het": str(het),
        "hom": "0",
        "loh": "1" if het == 0 else "0",
    }


def test_rebinning_sums_constituents_and_applies_the_80pct_rule():
    lengths = {"chr1": 40_000}
    rows = [
        _row("r1", "chr1", 0, 9_000, 3),
        _row("r1", "chr1", 10_000, 9_000, 0),
        _row("r1", "chr1", 20_000, 9_000, 0),
        _row("r1", "chr1", 30_000, 9_000, 0),
        # 8,000/10,000 covered each: the 20 kb window reaches exactly 80%.
        _row("r2", "chr1", 0, 8_000, 0),
        _row("r2", "chr1", 10_000, 8_000, 0),
    ]
    out, missing = aggregate(rows, 20_000, lengths)
    by_key = {(r["run"], int(r["start"])): r for r in out}
    assert by_key[("r1", 0)]["het"] == "3"
    assert by_key[("r1", 0)]["loh"] == "0"
    assert by_key[("r1", 20_000)]["loh"] == "1"
    assert by_key[("r2", 0)]["loh"] == "1"
    assert missing == 0
    for row in out:
        assert list(row) == COLUMNS


def test_window_below_80pct_coverage_is_not_emitted():
    rows = [_row("r1", "chr1", 0, 7_000, 0), _row("r1", "chr1", 10_000, 7_000, 0)]
    out, _ = aggregate(rows, 20_000, {"chr1": 40_000})
    assert out == []
