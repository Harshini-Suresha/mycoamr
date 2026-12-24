"""Step 1: aggregate per-step cis/trans counts from the full artifacts."""

import pickle

from phaselaw import ARTIFACTS, COUNTS, FILES, load_one


def main() -> None:
    out = {}
    for name, filename in FILES.items():
        path = ARTIFACTS / filename
        if not path.exists():
            print(f"  {name}: MISSING {filename}")
            continue
        by_step = load_one(path)
        out[name] = by_step
        cis = sum(c for c, _ in by_step.values())
        trans = sum(t for _, t in by_step.values())
        total = cis + trans
        print(
            f"  {name}: {len(by_step)} step bins, {total:,} resolved pairs "
            f"({trans:,} trans = {trans / total:.4f})"
        )
    with COUNTS.open("wb") as fh:
        pickle.dump(out, fh)
    print(f"\n  aggregated {len(out)} isolates -> {COUNTS.name}")


if __name__ == "__main__":
    main()
