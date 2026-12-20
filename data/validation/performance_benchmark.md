# Performance characterisation

Best of 3 runs per cell; RSS is the peak-resident delta over the cell (MB).
Machine-dependent absolute values; the committed baseline JSON is the regression reference.

| variants | parse (s) | posterior (s) | HMM decode (s) | parse s/1000 | posterior s/1000 |
|---:|---:|---:|---:|---:|---:|
| 1,000 | 0.004 | 0.003 | 0.001 | 0.0044 | 0.0032 |
| 10,000 | 0.046 | 0.032 | 0.008 | 0.0046 | 0.0032 |
| 100,000 | 0.478 | 0.333 | 0.035 | 0.0048 | 0.0033 |
