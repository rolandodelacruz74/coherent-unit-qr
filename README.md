# coherent-unit-qr

Code and numerical results for

> de la Cruz, R., Galarza, C. E., Ochoa, J. R. and Salinas, H. S. *Coherent parametric quantile regression for bounded outcomes: the log-log link in the power-quantile class.* Manuscript submitted to the Scandinavian Journal of Statistics.

The scripts fit unit quantile regression models of the power-quantile class (unit truncated positive normal (UTPN), unit-Weibull, unit-gamma and others), check the theoretical results of the paper numerically, and reproduce the simulation studies, the applications and the appendix tables.

## Requirements

R (≥ 4.2) with the packages `quantreg`, `numDeriv`, `MASS`, `survival` and `parallel`; `unitquantreg` for `R/13_class_membership.R` and `R/34_coherent_links.R`. The scripts in `theory/` with extension `.py` use Python 3 with `mpmath` and `sympy`.

## Usage

Run every script from the repository root, for example

```
Rscript R/01_bodyfat_analysis.R
```

Outputs (tables as `.csv`, logs, figures as `.pdf`) are written to `results/`, which already contains the outputs used in the paper. The simulation studies are the slowest part (several hours on a few cores); the intermediate per-replicate results are stored in `results/*.rds`, so that the summary scripts can be run without repeating the simulations. Comments in some of the scripts are in Spanish.

## Data

`data/` contains the three data sets of the applications, as distributed in CRAN packages:

| File | Source | Application |
|---|---|---|
| `bodyfat.rda` | `vasicekreg` | Body fat in the arms (Section 7.1) |
| `sdac.rda` | `simplexreg` | Recovery of CD34+ cells (Section 7.2) |
| `water.rda` | `unitquantreg` | Access to piped water in Brazil (Section 7.3) |

## Contents

**Common functions**

- `R/models.R`: densities, distribution and quantile functions of the UTPN, unit-Weibull, unit generalized half-normal and Kumaraswamy models in the quantile parameterization; maximum likelihood fits with the logit, probit, complementary log-log and log-log links; check loss.
- `R/sim_functions.R`: UTPN log-log model with analytic gradient, existence criterion R(δ_E), designs of Studies A and B.
- `R/polish_functions.R`: Newton refinement of the estimates with numerically stable moment functions (Appendix B).

**Sections 2 and 3: the class and coherent links**

- `R/13_class_membership.R`: membership criterion (Lemma 3) for the models of Table 1.
- `R/34_coherent_links.R`: location-scale column of Table 1 (Proposition 6).
- `R/03_theory_checks.R`, `R/30_tau0_loglog.R`: invariance of the log-log fits to the reference level (Corollary 8).

**Section 4: existence of the maximum likelihood estimator**

- `R/14_mechanical.R`, `R/15_agreement.R`: probability of nonexistence (Table 2) and agreement with the criterion of Theorem 12.
- `theory/counter_exact.R`, `theory/gamma_water.R`, `theory/prof_lambda_counter.R`, `theory/profile_exact.R`, `theory/counter.R`, `theory/counter2.R`, `theory/verify.R`, `theory/D.R`: Example 2 and the local analysis of Theorem 13.
- `R/31_gamma_sim.R`, `theory/gamma_sim.R`, `theory/grad_counter.R`, `theory/global_search.R`: distribution of Γ and search for counterexamples to a global version of Theorem 13(i).

**Section 5: inference**

- `R/05_inference.R`, `theory/fig_are.R`: expected information, orthogonality, asymptotic relative efficiency with respect to linear quantile regression (Table 3, Figure 3), delta-method bands and their coverage (Table 12).
- `theory/bias_check.R`, `theory/score_bias.R`, `theory/obs_adj.R`, `theory/bias_asym.py`, `theory/bias_series.py`: second-order bias of the shape estimator and the adjusted likelihood (Proposition 19).

**Section 6: simulation study**

- `R/06_simulation.R`, `R/17_studyA_likcrit.R`, `R/21_studyA_tables.R`, `R/22_fig_simA_likcrit.R`, `R/fig_simA.R`, `R/26_check_flat_profile.R`, `R/08_sim_figures.R`: Study A (Figure 4).
- `R/09_adjusted_likelihood.R`, `R/09b_adjusted_ml.R`, `R/18_studyB_uncond.R`, `R/20_studyB_summary.R`, `R/24_studyB_domain.R`, `R/25_studyB_tables.R`, `R/07_profile_ci.R`: Study B.
- `R/32_hier_existence.R`, `R/33_polish_estimates.R`: hierarchical classification of existence and refinement of the estimates in Studies A and B.
- `R/19_studyC_het.R`, `R/27_simC_het_table.R`, `R/29_contam_R.R`, `R/35_studyC_existence.R`: Study C.

**Section 7: applications**

- `R/01_bodyfat_analysis.R`, `R/02_crossval.R`, `R/04_cv_loglog.R`, `R/cv_logscore_links.R`: body fat data (Tables 8 to 10 and 16, Figure 1).
- `R/12_sdac_water.R`, `R/apps_extra.R`, `R/28_water_profile.R`: stem cell and piped water data (Figure 2).

**Appendix B**

- `R/16_recomp_B2B4.R`, `R/23_obsadj_likcrit.R`: likelihood-based intervals for the shape parameter and the adjustment with the observed information.

## License

The code is released under the MIT License (see `LICENSE`). The data sets keep the licenses of the packages they come from.
