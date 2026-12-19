# spHawkes 0.1.1

First release.

spHawkes fits semi-parametric spatio-temporal Hawkes (self-exciting) point process models with the stochastic-declustering EM algorithm of Zhuang and Mateu (2019), on any projected `sf` point layer and study-region polygon. This release provides:

-   data preparation and checks for event points and study regions, with adaptive kernel bandwidths and edge-correction integrals (`prepare_events()`, `add_adaptive_bandwidth()`, `add_bg_integral()`), and exploratory plots before fitting (`plot_event_summary()`, `inspect_spatial_grid()`);
-   the model fit, `fit_semihawkes()`, with a non-parametric background (long-term trend, weekly, monthly and spatial components) and non-parametric triggering kernels in time and space. Each step of the EM algorithm is also exported on its own, and the slowest steps can run on parallel workers (`nprocs`);
-   goodness-of-fit diagnostics: `gof_time_transform()`, `gof_spatial_residuals()` and `gof_period_residuals()`;
-   gridded intensity maps over time: `background_trigger_grid()`, `plot_intensity_snapshot()`, `animate_intensity_snapshots()` and `integrate_intensity_period()`;
-   Monte Carlo sampling of the branching structure, to quantify how events divide between background and triggered: `sample_branching_multi()` and `summarize_branching_samples()`;
-   three example datasets, each with its study region: `sim_events` (simulated), `crimes` (simulated from a model fitted to open homicide data from Guayaquil, Ecuador) and `milwaukee` (drug-related deaths in Milwaukee County, Wisconsin), used in four vignettes.

spHawkes began as a port of the R code that accompanies D'Angelo et al. (2024). It has since been substantially rewritten: several errors in that code have been fixed, and its slowest computations have been rewritten to run much faster. The model and the estimation method are the same.

## Changes since 0.1.1

-   `bg_integral()` now computes each event's in-region kernel mass exactly on a pixel grid (`method = "grid"`, the new default) instead of by Monte Carlo. With not enough points the Monte Carlo estimate was too noisy for narrow kernels. This changes fitted results. The old estimate is still available as `method = "mc"`, and `fit_semihawkes()` gains `bg_integral_args` to pass options to `bg_integral()`. `bg_integral()` warns if `n_mc`, `cap` or `seed` are given with the grid method, which ignores them, and `fit_semihawkes()` passes its `seed` on only to the Monte Carlo integral.
-   New `fit_semihawkes_profile()`: an optional two-step estimate of the branching ratio `A` by leave-one-out profile likelihood; `fit_semihawkes()`'s default fit is unchanged. In the EM fit each event's background probability is computed against a kernel-smoothed background that contains that event's own kernel at its peak, which pushes the background probabilities up and `A` down, more so as bandwidths shrink. The new function fits the model with `A` held fixed at each value of a grid, leaving each event's own kernel out of its background in the E-step, takes as `A_hat` the maximum of the resulting leave-one-out score (by parabolic interpolation), and refits with `A = A_hat`. The mathematics and references are in the new vignette `vignette("profile-likelihood")`.
-   `fit_semihawkes()` gains the arguments these use: `leave_own_out` (leave each event's own kernel out of its background in the E-step; `llik` stays the model's log-likelihood and the score is returned as `llik_loo`), `A_fixed` (hold `A` fixed) and `init` (start from a previous fit), and an optional stopping rule on the parameters, `tol_par`. `em_step()` gains `leave_own_out` and `A_fixed`, `background_intensity()` gains `leave_own_out` and returns `bg_at_events_full`, and `background_spatial()` returns `own_at_events`. With the defaults, fits are unchanged.
