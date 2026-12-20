# LOH concentration by window size (partition A)

Source: `data/atlas_merged/atlas_A.windows.tsv.gz` (SHA-256 `0b874ed34cb443ccef89cd7afea35ec40b310bd65cb929887aa133b4f3f3c482`), 10,000 permutations per null, seed 20261214.

10 kb re-aggregation sanity: {'rows': 59528, 'polymorphic_windows': 814, 'expected_committed': 814, 'matches': True}

| window | observed | null mean (primary) | fold | p | windows with missing constituent |
|---|---:|---:|---:|---:|---:|
| 10,000 bp | 814 | 1366.9 | 0.595 | 0.0002 | 0 (native) |
| 20,000 bp | 270 | 559.7 | 0.482 | 0.0002 | 6 |
| 50,000 bp | 40 | 69.0 | 0.580 | 0.0002 | 39 |

- 5 kb: not evaluable from committed 10 kb tables (see script docstring).
