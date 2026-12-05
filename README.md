# State Estimation (GNSS EKF) & 3-DoF Atmospheric Flight Propagation

Modular MATLAB framework implementing statistical state estimation (7-state Extended Kalman Filter for GNSS navigation) and 3-DoF atmospheric trajectory propagation for launch vehicle flight safety studies.

## Repository Structure

* `Main.m` — Entry point for the GNSS navigation filter and 1,000-run Monte Carlo consistency validation.
* `utils/` — Coordinate frame transformations (`ECEF` $\leftrightarrow$ `ENU`), covariance rotation (`ecef2enu_cov_fn`), and discrete Gauss-Markov stochastic process generator (`gauss_markov_fn`).
* `gnss/` — 7-state discrete EKF (`kalman_linear_enu`), GPS constellation visibility geometry, and Monte Carlo consistency validator (`validate_kf_montecarlo` using ANEES/ANIS and $\chi^2$ 95% bounds).
* `representation/` — Automated plotting routines for state errors, $1\sigma$ envelopes, and ANEES/ANIS metrics.
* `extra/` — Modular 3-DoF atmospheric launch propagator (`propagate_3dof_enu`, RK4) coupled with ISA atmosphere, Mach-dependent drag $C_D(M)$, and Gauss-Markov wind profiles (`extra/models/`).

## Validation Highlights

### 1. Kalman Filter Statistical Consistency (1,000 Monte Carlo Runs)
* **Unbiased estimation:** Zero-mean ensemble error across all 6 kinematic ENU states.
* **Covariance consistency:** Empirical $1\sigma$ bounds match filter-predicted $1\sigma$ envelopes; 3D position ANEES stays within the 95% $\chi^2$ acceptance interval around the theoretical value ($n = 3$).

![KF ANEES and ANIS Validation](docs/kf_anees_anis.png)

### 2. 3-DoF Atmospheric Launch & FTS Cutoff Propagation
* RK4 integration of point-mass variable-mass equations in ENU with dynamic pressure ($q$), Mach number tracking, and stochastic wind gusts.

![3-DoF Trajectory Verification](docs/traj_3dof.png)

![KF Monte Carlo ENU Errors](docs/kf_mc_errors_enu.png)