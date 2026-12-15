# Python scripts

- `rev_applications.py`: joint Wald test of common slopes in linear quantile
  regression of loglog(y) (Koenker and Bassett, 1982; Hendricks-Koenker sandwich,
  Hall-Sheather bandwidth) and its pairs-bootstrap version; other members of the
  class for the body fat data (log W normal, logistic, log-gamma, skew-normal);
  unit-Weibull log-log model with 1/lambda(x) linear (Proposition 9).
- `bias_coefficients.py`: Cox-Snell coefficient b0, b, bA and the Jeffreys terms
  bJ, bJ0 (high-precision moments).
- `jeff_sim.py`: Study B re-run with maximum likelihood, the adjusted likelihood
  ell_A, the Jeffreys penalty P_J and P_AJ, on profile grids in lambda.
  Run: `python jeff_sim.py 5 out_p5.csv` and `python jeff_sim.py 10 out_p10.csv`
  (needs `sjs_logaD_grid.npz`, made by `bias_coefficients.py --grid`; about 0.4 s per replicate).
- `jeff_summary.py`: Tables S1 and S2 from those outputs:
  `python jeff_summary.py out_p5.csv out_p10.csv` (writes `jeffreys_tables.csv`).
  The outputs used in the paper are stored in `../results/jeffreys_out_p5.csv`,
  `../results/jeffreys_out_p10.csv` and `../results/jeffreys_tables.csv`.

Run all scripts from this folder. Data are read from `../data/*.rda` with pyreadr.
