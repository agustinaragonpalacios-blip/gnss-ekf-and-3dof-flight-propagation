# GNSS Navigation & State Estimation (7-State EKF)

Modular MATLAB framework implementing statistical state estimation via a 7-state Extended Kalman Filter (EKF) for GNSS navigation, complete with 1,000-run Monte Carlo consistency validation.

## Repository Structure

- `Main.m` — Entry point for the GNSS navigation filter and 1,000-run Monte Carlo consistency validation.
- `utils/` — Coordinate frame transformations (`ECEF` $\leftrightarrow$ `ENU`), covariance rotation (`ecef2enu_cov_fn`), and discrete Gauss-Markov stochastic process generator (`gauss_markov_fn`).
- `gnss/` — 7-state discrete EKF (`kalman_linear_enu`), GPS constellation visibility geometry, and Monte Carlo consistency validator (`validate_kf_montecarlo` using ANEES/ANIS and $\chi^2$ 95% bounds).
- `representation/` — Automated plotting routines for state errors, $1\sigma$ envelopes, and ANEES/ANIS metrics.

## Validation Highlights

### 1. Kalman Filter Monte Carlo Errors & Covariance Bounds (1,000 Runs)
- **Unbiased estimation:** Zero-mean ensemble error across all 6 kinematic ENU position and velocity states.
- **Covariance matching:** Empirical $\pm 1\sigma$ bounds closely track the filter-predicted $\pm 1\sigma$ envelopes after initial transient convergence.

![KF Monte Carlo ENU Errors](docs/kf_mc_errors_enu.png)

### 2. Statistical Consistency Metrics (ANEES & ANIS)
- **Filter consistency:** 3D position ANEES and normalized innovation squared (ANIS) remain within the 95% $\chi^2$ acceptance bounds across the simulation horizon.

![KF ANEES and ANIS Validation](docs/kf_anees_anis.png)
