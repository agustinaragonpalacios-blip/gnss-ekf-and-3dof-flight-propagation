%% =========================================================================
%  MONTE CARLO IMPACT DISPERSION & 3-SIGMA FOOTPRINT ANALYSIS (3-DoF)
%  =========================================================================
%  Runs N = 200 Monte Carlo ascent-abort simulations (t_abort = 50 s) from a
%  generic coastal launch range with simultaneous parametric & stochastic
%  uncertainties:
%    - Stochastic Gauss-Markov wind gusts + mean wind intensity (+/-20%, 3s)
%    - Aerodynamic drag coefficient Cd (+/-10%, 3s)
%    - Thrust (+/-2%, 3s) & Specific Impulse Isp (+/-1%, 3s)
%    - Launch azimuth & pitch-kick errors (+/-0.5 deg, 3s)
%    - FTS actuation latency (+/-0.3 s, 3s)
%  Compares two post-FTS debris regimes:
%    1. Intact thrust termination (Cd_mult = 1.0, high ballistic coefficient)
%    2. Destructive FTS fragmentation (Cd_mult = 4.5, downwind debris drift)
%  Computes exact chi-square 95% and 99.73% (3-sigma) containment ellipses.
%  =========================================================================

clc; clear; close all;

%% 1. Resolve Project Paths & Output Directory
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
addpath(script_dir, fullfile(script_dir, 'models'));
if isfolder(fullfile(script_dir, 'utils'))
    addpath(fullfile(script_dir, 'utils'));
elseif isfolder(fullfile(fileparts(script_dir), 'utils'))
    addpath(fullfile(fileparts(script_dir), 'utils'));
end

res_dir = fullfile(script_dir, 'results');
if ~isfolder(res_dir), mkdir(res_dir); end

%% 2. Nominal Configuration (Ascent Abort Near Max-Q, t_abort = 50 s)
N_mc = 200; % Number of Monte Carlo runs per ensemble

base_cfg.R_earth      = 6378137.0;
base_cfg.dt           = 0.1;
base_cfg.t_max        = 400.0;
base_cfg.save_history = false; % Disable full history during MC for speed

base_cfg.launch.azimuth_deg = 350.0; % Offshore launch azimuth [deg]

base_cfg.rocket.m0      = 40000;
base_cfg.rocket.m_dry   = 10000;
base_cfg.rocket.T_nom   = 550e3;
base_cfg.rocket.Isp     = 290;
base_cfg.rocket.A_ref   = pi * 1.0^2;
base_cfg.rocket.t_abort = 50.0;

base_cfg.guidance.mode           = 'inertial';
base_cfg.guidance.t_pitch_start  = 8.0;
base_cfg.guidance.t_pitch_end    = 14.0;
base_cfg.guidance.pitch_kick_deg = 3.5;

base_cfg.wind.w_surface = [ 6; -3; 0];
base_cfg.wind.w_jet     = [25;  8; 0];
base_cfg.wind.sigma     = [ 7;  7; 1.5];
base_cfg.wind.tau       = [30; 30; 15];

% 1-sigma parametric dispersion standard deviations (3-sigma / 3)
sig.T_rel      = 0.02 / 3;   % +/-2%     (3-sigma)
sig.Isp_rel    = 0.01 / 3;   % +/-1%     (3-sigma)
sig.Cd_rel     = 0.10 / 3;   % +/-10%    (3-sigma)
sig.wind_rel   = 0.20 / 3;   % +/-20%    (3-sigma)
sig.pitch_deg  = 0.50 / 3;   % +/-0.5 deg (3-sigma)
sig.az_deg     = 0.50 / 3;   % +/-0.5 deg (3-sigma)
sig.t_abort_s  = 0.30 / 3;   % +/-0.3 s  (3-sigma)

%% 3. Draw Paired Monte Carlo Samples (Same Perturbations for Both Regimes)
rng(2026);
d_T     = 1 + sig.T_rel     * randn(N_mc, 1);
d_Isp   = 1 + sig.Isp_rel   * randn(N_mc, 1);
d_Cd    = 1 + sig.Cd_rel    * randn(N_mc, 1);
d_wind  = max(0.3, 1 + sig.wind_rel * randn(N_mc, 1));
d_pitch = sig.pitch_deg     * randn(N_mc, 1);
d_az    = sig.az_deg        * randn(N_mc, 1);
d_tab   = sig.t_abort_s     * randn(N_mc, 1);

imp_intact = zeros(2, N_mc);
imp_debris = zeros(2, N_mc);
maxq_vec   = zeros(1, N_mc);

n_traj_3d   = 25; % Save 25 full 3D paths for plume visualization
traj_intact = cell(1, n_traj_3d);
traj_debris = cell(1, n_traj_3d);

fprintf('Running %d paired 3-DoF Monte Carlo simulations (Intact vs. Fragmented FTS)...\n', N_mc);
t_start = tic;

for i = 1:N_mc
    c = base_cfg;
    c.disp.T_scale        = d_T(i);
    c.disp.Isp_scale      = d_Isp(i);
    c.disp.Cd_scale       = d_Cd(i);
    c.disp.wind_scale     = d_wind(i);
    c.disp.pitch_bias_deg = d_pitch(i);
    c.disp.az_bias_deg    = d_az(i);
    c.rocket.t_abort      = base_cfg.rocket.t_abort + d_tab(i);
    c.save_history        = (i <= n_traj_3d);

    % Regime 1: Intact thrust-termination fallback
    c.fts.breakup_cd_mult = 1.0;
    s1 = propagate_3dof_enu(c, 1000 + i);
    imp_intact(:, i) = s1.r_impact(1:2);
    maxq_vec(i)      = s1.max_q;
    if i <= n_traj_3d, traj_intact{i} = s1.r; end

    % Regime 2: Destructive FTS breakup (4.5x drag area / low ballistic coeff.)
    c.fts.breakup_cd_mult = 4.5;
    s2 = propagate_3dof_enu(c, 1000 + i);
    imp_debris(:, i) = s2.r_impact(1:2);
    if i <= n_traj_3d, traj_debris{i} = s2.r; end
end
fprintf('Completed %d total propagations in %.2f s.\n\n', 2 * N_mc, toc(t_start));

%% 4. Statistical Footprint Analysis & Chi-Square Covariance Ellipses
P1 = imp_intact / 1e3;
P2 = imp_debris / 1e3;

[mu1, cov1, ~, axes1_997, emp1_95, emp1_997] = footprint_stats(P1);
[mu2, cov2, ~, axes2_997, emp2_95, emp2_997] = footprint_stats(P2);

% Check exceedance against Eastern coastal No-Go line (East >= +4.0 km)
E_coast_km = 4.0;
p_breach_1 = 100 * mean(P1(1, :) >= E_coast_km);
p_breach_2 = 100 * mean(P2(1, :) >= E_coast_km);

fprintf('=== MONTE CARLO IMPACT FOOTPRINT SUMMARY (N = %d, t_abort = %.0f s) ===\n', ...
        N_mc, base_cfg.rocket.t_abort);
fprintf('Max-Q across ensemble: mean = %.1f kPa | 99th pct = %.1f kPa\n\n', ...
        mean(maxq_vec)/1e3, prctile_simple(maxq_vec, 99)/1e3);

fprintf('1) Intact Thrust Termination (Cd_mult = 1.0):\n');
fprintf('   Centroid (E, N):     (%+6.2f, %+6.2f) km\n', mu1(1), mu1(2));
fprintf('   3-sigma Semi-Axes:   a = %.2f km | b = %.2f km\n', axes1_997(1), axes1_997(2));
fprintf('   Empirical Capture:   95%% ell = %.1f%% | 99.7%% ell = %.1f%%\n', emp1_95, emp1_997);
fprintf('   Coast Breach (E>=%.1f km): %.2f%%\n\n', E_coast_km, p_breach_1);

fprintf('2) Destructive FTS Debris (Cd_mult = 4.5, downwind drift):\n');
fprintf('   Centroid (E, N):     (%+6.2f, %+6.2f) km (Eastward shift: %+.2f km)\n', ...
        mu2(1), mu2(2), mu2(1) - mu1(1));
fprintf('   3-sigma Semi-Axes:   a = %.2f km | b = %.2f km\n', axes2_997(1), axes2_997(2));
fprintf('   Empirical Capture:   95%% ell = %.1f%% | 99.7%% ell = %.1f%%\n', emp2_95, emp2_997);
fprintf('   Coast Breach (E>=%.1f km): %.2f%%\n', E_coast_km, p_breach_2);

%% 5. Visualization: 2D Ground Footprint Ellipses + 3D Dispersion Plume
[e1_95_x,  e1_95_y]  = cov_ellipse_2d(mu1, cov1, 0.95);
[e1_997_x, e1_997_y] = cov_ellipse_2d(mu1, cov1, 0.9973);
[e2_95_x,  e2_95_y]  = cov_ellipse_2d(mu2, cov2, 0.95);
[e2_997_x, e2_997_y] = cov_ellipse_2d(mu2, cov2, 0.9973);

fig = figure('Color', 'w', 'Position', [50, 70, 1280, 560]);

% Left panel: 2D EN Impact Footprint & Containment Ellipses
subplot(1, 2, 1); hold on; grid on; axis equal;

y_lim_top = max([P1(2,:), P2(2,:)]) + 4;
fill([E_coast_km, E_coast_km + 6, E_coast_km + 6, E_coast_km], ...
     [-2, -2, y_lim_top, y_lim_top], [0.95 0.78 0.78], 'EdgeColor', 'none', ...
     'FaceAlpha', 0.6, 'DisplayName', 'Eastern Coastal Zone (No-Go)');
xline(E_coast_km, 'r-', 'LineWidth', 1.6, 'HandleVisibility', 'off');

scatter(P1(1,:), P1(2,:), 14, [0.15 0.45 0.85], 'filled', 'MarkerFaceAlpha', 0.45, ...
        'DisplayName', 'Intact Termination Impacts');
scatter(P2(1,:), P2(2,:), 14, [0.85 0.35 0.10], 'filled', 'MarkerFaceAlpha', 0.45, ...
        'DisplayName', 'Fragmented FTS Debris Impacts');

plot(e1_95_x,  e1_95_y,  'b--', 'LineWidth', 1.4, 'DisplayName', 'Intact 95% Ellipse');
plot(e1_997_x, e1_997_y, 'b-',  'LineWidth', 2.0, 'DisplayName', 'Intact 99.7% (3\sigma) Ellipse');
plot(e2_95_x,  e2_95_y,  'r--', 'LineWidth', 1.4, 'DisplayName', 'Debris 95% Ellipse');
plot(e2_997_x, e2_997_y, 'r-',  'LineWidth', 2.0, 'DisplayName', 'Debris 99.7% (3\sigma) Ellipse');

az = deg2rad(base_cfg.launch.azimuth_deg);
plot([0, y_lim_top*tan(az)], [0, y_lim_top], 'k:', 'LineWidth', 1.2, 'DisplayName', 'Launch Azimuth (350^\circ)');
plot(0, 0, 'k^', 'MarkerSize', 9, 'MarkerFaceColor', 'y', 'DisplayName', 'Launch Pad');

xlabel('East [km]'); ylabel('North [km]');
title(sprintf('Ground Impact Dispersion & 3\\sigma Ellipses (N = %d)', N_mc));
xlim([min([P1(1,:), P2(1,:)]) - 2.5, E_coast_km + 3.5]);
ylim([-1, y_lim_top]);
legend('Location', 'southwest', 'FontSize', 8);

% Right panel: 3D Trajectory Dispersion Plume (25 sample runs)
subplot(1, 2, 2); hold on; grid on;
for i = 1:n_traj_3d
    r1 = traj_intact{i} / 1e3;
    r2 = traj_debris{i} / 1e3;
    if i == 1
        plot3(r1(1,:), r1(2,:), r1(3,:), 'Color', [0.15 0.45 0.85 0.55], 'LineWidth', 1.2, ...
              'DisplayName', 'Intact Ballistic Fallback (25 runs)');
        plot3(r2(1,:), r2(2,:), r2(3,:), 'Color', [0.85 0.35 0.10 0.55], 'LineWidth', 1.2, ...
              'DisplayName', 'Fragmented Debris Drift (25 runs)');
    else
        plot3(r1(1,:), r1(2,:), r1(3,:), 'Color', [0.15 0.45 0.85 0.35], 'LineWidth', 0.9, 'HandleVisibility', 'off');
        plot3(r2(1,:), r2(2,:), r2(3,:), 'Color', [0.85 0.35 0.10 0.35], 'LineWidth', 0.9, 'HandleVisibility', 'off');
    end
end
plot3(e1_997_x, e1_997_y, zeros(size(e1_997_x)), 'b-', 'LineWidth', 1.8, 'DisplayName', 'Intact 3\sigma Footprint');
plot3(e2_997_x, e2_997_y, zeros(size(e2_997_x)), 'r-', 'LineWidth', 1.8, 'DisplayName', 'Debris 3\sigma Footprint');
plot3(0, 0, 0, 'k^', 'MarkerSize', 9, 'MarkerFaceColor', 'y', 'DisplayName', 'Launch Pad');

view(38, 24);
zlim([0, 12]);
xlabel('East [km]'); ylabel('North [km]'); zlabel('Altitude [km]');
title('3D Ascent-Abort Plume: High-Drag Downwind Debris Drift');
legend('Location', 'northeast', 'FontSize', 8);

sgtitle('Monte Carlo 3-DoF Flight Safety Footprint (Wind Shear + Cd + Thrust + FTS Jitter)', 'FontWeight', 'bold');
exportgraphics(fig, fullfile(res_dir, 'flight_safety_monte_carlo_footprint.png'), 'Resolution', 200);

%% Local Statistical Helpers (Base MATLAB — No Statistics Toolbox Needed)
function [mu, S, axes_95, axes_997, emp_95, emp_997] = footprint_stats(P)
    mu  = mean(P, 2);
    dP  = P - mu;
    S   = (dP * dP') / (size(P, 2) - 1);
    eigvals = sort(eig(S), 'descend');

    c2_95  = -2 * log(1 - 0.95);
    c2_997 = -2 * log(1 - 0.9973);

    axes_95  = sqrt(c2_95  * eigvals);
    axes_997 = sqrt(c2_997 * eigvals);

    d2 = sum(dP .* (S \ dP), 1);
    emp_95  = 100 * mean(d2 <= c2_95);
    emp_997 = 100 * mean(d2 <= c2_997);
end

function [ex, ey] = cov_ellipse_2d(mu, S, conf)
    [V, D] = eig(S);
    c      = sqrt(-2 * log(1 - conf));
    th     = linspace(0, 2*pi, 200);
    pts    = V * (c * sqrt(D)) * [cos(th); sin(th)];
    ex     = mu(1) + pts(1, :);
    ey     = mu(2) + pts(2, :);
end

function val = prctile_simple(v, p)
    vs  = sort(v(:));
    idx = max(1, min(numel(vs), round((p / 100) * numel(vs))));
    val = vs(idx);
end