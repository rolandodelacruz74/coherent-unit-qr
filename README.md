# coherent-unit-qr

Code and numerical results for

> de la Cruz, R., Galarza, C. E., Ochoa, J. R. and Salinas, H. S. *Power-quantile regression for bounded responses: coherence, the log-log link and likelihood inference.* arXiv:2612.27838.

The scripts fit unit quantile regression models of the power-quantile class (unit truncated positive normal (UTPN), unit-Weibull, unit-gamma and others), check the theoretical results of the paper numerically, and reproduce the simulation studies, the applications and the tables of the Supplementary Material. Section, table and figure numbers below refer to the current version of the paper and its Supplementary Material (prefix S).

## Requirements

R (≥ 4.2) with the packages `quantreg`, `numDeriv`, `MASS`, `survival` and `parallel`; `unitquantreg` for `R/13_class_membership.R` and `R/34_coherent_links.R`. The scripts in `theory/` with extension `.py` use Python 3 with `mpmath` and `sympy`; those in `python/` use Python 3 with `numpy`, `scipy`, `pandas`, `pyreadr` and `mpmath`, and are run from the `python/` folder (see `python/README.md`).

## Usage

Run every R script from the repository root, for example

```
Rscript R/01_bodyfat_analysis.R
```

Outputs (tables as `.csv`, logs, figures as `.pdf`) are written to `results/`, which already contains the outputs used in the paper. The simulation studies are the slowest part (several hours on a few cores); the intermediate per-replicate results are stored in `results/*.rds`, so that the summary scripts can be run without repeating the simulations. Intermediate files that are not needed for the tables (the per-replicate fits of `R/09b_adjusted_ml.R`) are written to `results/scratch/`, which is not tracked; the per-replicate output of `R/16_recomp_B2B4.R`, read by `R/23_obsadj_likcrit.R`, is stored in `results/recomp/`. In `results/obsadj_likcrit.csv`, the column `check` compares these refits with the stored estimates of `results/simB_adj_reps.rds`; it is nonzero only through replicates in which the adjusted estimator diverges (the optimizer stops at different large negative values of the shape on different platforms), which are excluded from the tables. Comments in some of the scripts are in Spanish.

## Data

`data/` contains the three data sets of the applications, as distributed in CRAN packages:

| File | Source | Application |
|---|---|---|
| `bodyfat.rda` | `vasicekreg` | Body fat in the arms (Section 6.1) |
| `sdac.rda` | `simplexreg` | Recovery of CD34+ cells (Section S5.2) |
| `water.rda` | `unitquantreg` | Access to piped water in Brazil (Section 6.2) |

## Contents

**Common functions**

- `R/models.R`: densities, distribution and quantile functions of the UTPN, unit-Weibull, unit generalized half-normal and Kumaraswamy models in the quantile parameterization; maximum likelihood fits with the logit, probit, complementary log-log and log-log links; check loss.
- `R/sim_functions.R`: UTPN log-log model with analytic gradient, existence criterion R(δ_E), designs of Studies A and B.
- `R/polish_functions.R`: Newton refinement of the estimates with numerically stable moment functions (Section S6.2).

**Sections 2 and 3: the class, coherent links and the single fit**

- `R/13_class_membership.R`: membership criterion (Lemma S2) for the models of Table S1.
- `R/34_coherent_links.R`: T-location column of Table S1 (Proposition 1(d)).
- `R/03_theory_checks.R`, `R/30_tau0_loglog.R`: invariance of the log-log fits to the reference level (Corollary 1).

**Section 4: existence of the maximum likelihood estimator**

- `R/14_mechanical.R`, `R/15_agreement.R`: probability of nonexistence (Corollary S1, Table S3), agreement with the criterion of Theorem 2, and the log-likelihoods by model and link of Table 2.
- `theory/counter_exact.R`, `theory/gamma_water.R`, `theory/prof_lambda_counter.R`, `theory/profile_exact.R`, `theory/counter.R`, `theory/counter2.R`, `theory/verify.R`, `theory/D.R`: Example S2 and the local analysis of Theorem 3.
- `R/31_gamma_sim.R`, `theory/gamma_sim.R`, `theory/grad_counter.R`, `theory/global_search.R`: distribution of Γ and search for counterexamples to a global version of Theorem 3(i).

**Inference (Sections 3.3 and 4.3 to 4.4, Section S2)**

- `R/05_inference.R`, `theory/fig_are.R`: expected information, orthogonality, asymptotic relative efficiency with respect to linear quantile regression (Proposition S5, Table S2, Figure S1), delta-method bands and their coverage (Table S13).
- `theory/bias_check.R`, `theory/score_bias.R`, `theory/obs_adj.R`, `theory/bias_asym.py`, `theory/bias_series.py`: second-order bias of the shape estimator and the adjusted likelihood (Proposition S7, Proposition 5).

**Section 5 and Section S4: simulation study**

- `R/06_simulation.R`, `R/17_studyA_likcrit.R`, `R/21_studyA_tables.R`, `R/22_fig_simA_likcrit.R`, `R/fig_simA.R`, `R/26_check_flat_profile.R`, `R/08_sim_figures.R`: Study A (Tables S4 and S14, Figure S2). Figure S2 as printed is drawn by `R/22_fig_simA_likcrit.R`; `R/08_sim_figures.R` and `R/fig_simA.R` draw an earlier version of it from `results/simA.csv`, so run `R/22_fig_simA_likcrit.R` last.
- `R/09_adjusted_likelihood.R`, `R/09b_adjusted_ml.R`, `R/18_studyB_uncond.R`, `R/20_studyB_summary.R`, `R/24_studyB_domain.R`, `R/25_studyB_tables.R`, `R/07_profile_ci.R`: Study B (Tables S5 and S15).
- `R/32_hier_existence.R`, `R/33_polish_estimates.R`: hierarchical classification of existence and refinement of the estimates in Studies A and B.
- `R/19_studyC_het.R`, `R/27_simC_het_table.R`, `R/29_contam_R.R`, `R/35_studyC_existence.R`: Study C (Table 1, Tables S6 and S7).

**Section 6 and Section S5: applications**

- `R/01_bodyfat_analysis.R`, `R/02_crossval.R`, `R/04_cv_loglog.R`, `R/cv_logscore_links.R`: body fat data (Table 2, Tables S8, S9 and S17).
- `R/12_sdac_water.R`, `R/apps_extra.R`, `R/28_water_profile.R`: stem cell and piped water data.
- `R/fig_paper1_centiles.R`: Figure 1 and Figure S3 as printed (body fat and stem cell centiles).

**Supplementary Material**

- `R/16_recomp_B2B4.R`, `R/23_obsadj_likcrit.R`: likelihood-based intervals for the shape parameter and the adjustment with the observed information (Tables S12 and S16).
- `python/bias_coefficients.py`: second-order bias coefficients b0, b, bA and the Jeffreys terms (Propositions S7 and 5); `python/jeff_sim.py` and `python/jeff_summary.py`: second part of Study B, comparison with the Jeffreys-type penalties (Section S6.7, Tables S10 and S11).
- `python/rev_applications.py`: joint Wald test of common slopes, other members of the class for the body fat data and the unit-Weibull model with 1/λ(x) linear (Section 6, Proposition 3).

## License

The code is released under the MIT License (see `LICENSE`). The data sets keep the licenses of the packages they come from.
