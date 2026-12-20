# Simulation-based calibration of the LOH HMM

Generative model (the HMM's own): 2,000,000 bp contig,
50 het/window buffered, residual 0.02 in tracts,
200 replicates, 20 refusals.

- Windows scored: 36,000
- Randomized PIT histogram (10 bins, uniform if calibrated): [3522, 3597, 3522, 3634, 3628, 3554, 3709, 3503, 3627, 3704]
- Chi-square uniformity: chi2 = 13.6 (9 df), p = 0.1361
- Calibration ECE (posterior deciles): 0.0021
- Model-averaged LOH length error (expected - true): mean -4,104 bp, SD 45,647 bp

This calibrates the posteriors under the model family they assume; it does
not validate the Poisson emission against real caller output.
