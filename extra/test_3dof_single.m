%% test_3dof_single.m
% Single-trajectory physical verification of the 3-DoF atmospheric propagator
% (generic small-launcher class from a coastal launch range under wind vs. zero-wind).

clc; clear; close all;

% Resolve local project paths
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
addpath(script_dir, fullfile(script_dir, 'models'));
if isfolder(fullfile(script_dir, 'utils'))
    addpath(fullfile(script_dir, 'utils'));
elseif isfolder(fullfile(fileparts(script_dir), 'utils'))
    addpath(fullfile(fileparts(script_dir), 'utils'));
end

% Baseline launcher & environment configuration
fs_cfg.R_earth      = 6378137.0;
fs_cfg.dt           = 0.1;         % RK4 step size [s]
fs_cfg.t_max        = 400.0;       % Max flight time [s]
fs_cfg.save_history = true;

% Generic coastal launch range (offshore azimuth)
fs_cfg.launch.azimuth_deg = 350;   % Launch azimuth [deg]

% Vehicle parameters (generic small-launcher class)
fs_cfg.rocket.m0      = 40000;     % Liftoff mass [kg]
fs_cfg.rocket.m_dry   = 10000;     % Dry mass + upper stages [kg]
fs_cfg.rocket.T_nom   = 550e3;     % Nominal thrust [N] (T/W0 ~ 1.40)
fs_cfg.rocket.Isp     = 290;       % Specific impulse [s]
fs_cfg.rocket.A_ref   = pi * 1.0^2;% 2.0 m diameter -> reference area [m^2]
fs_cfg.rocket.t_abort = 45.0;      % FTS cutoff time [s]

% Guidance (pitch-over + inertial gravity turn)
fs_cfg.guidance.mode           = 'inertial';
fs_cfg.guidance.t_pitch_start  = 8.0;
fs_cfg.guidance.t_pitch_end    = 14.0;
fs_cfg.guidance.pitch_kick_deg = 8.0;

% ENU wind field (mean profile + Gauss-Markov gusts)
fs_cfg.wind.w_surface = [ 6; -3; 0];  % Surface wind [m/s]
fs_cfg.wind.w_jet     = [25;  8; 0];  % Tropopause jet (~11 km) [m/s]
fs_cfg.wind.sigma     = [ 8;  8; 2];  % Gust std. dev. [m/s]
fs_cfg.wind.tau       = [30; 30; 15]; % Correlation time [s]

% 1. Stochastic wind run
sim_wind = propagate_3dof_enu(fs_cfg, 42);

% 2. Zero-wind reference run
fs_nowind = fs_cfg;
fs_nowind.wind.w_surface = [0; 0; 0];
fs_nowind.wind.w_jet     = [0; 0; 0];
fs_nowind.wind.sigma     = [0; 0; 0];
sim_nom = propagate_3dof_enu(fs_nowind, 42);

% Console summary
fprintf('=== 3-DoF Single-Run Verification (FTS Cutoff at t = %.1f s) ===\n', fs_cfg.rocket.t_abort);
fprintf('Zero wind -> Apogee: %.2f km | Max-Q: %.1f kPa | Impact (E,N): (%.2f, %.2f) km | t_imp: %.1f s\n', ...
        sim_nom.max_alt/1e3, sim_nom.max_q/1e3, sim_nom.r_impact(1)/1e3, sim_nom.r_impact(2)/1e3, sim_nom.t_impact);
fprintf('With wind -> Apogee: %.2f km | Max-Q: %.1f kPa | Impact (E,N): (%.2f, %.2f) km | t_imp: %.1f s\n', ...
        sim_wind.max_alt/1e3, sim_wind.max_q/1e3, sim_wind.r_impact(1)/1e3, sim_wind.r_impact(2)/1e3, sim_wind.t_impact);
fprintf('Wind-induced impact shift: %.0f m\n', norm(sim_wind.r_impact - sim_nom.r_impact));

% Verification plots
figure('Color', 'w', 'Name', '3-DoF Verification: Trajectory & Aerodynamic Profile', ...
       'Position', [80, 80, 1080, 560]);

subplot(2, 2, [1, 3]);
plot3(sim_nom.r(1,:)/1e3,  sim_nom.r(2,:)/1e3,  sim_nom.r(3,:)/1e3,  'k--', 'LineWidth', 1.3); hold on;
plot3(sim_wind.r(1,:)/1e3, sim_wind.r(2,:)/1e3, sim_wind.r(3,:)/1e3, 'b-',  'LineWidth', 1.6);
plot3(sim_wind.r_impact(1)/1e3, sim_wind.r_impact(2)/1e3, 0, 'ro', 'MarkerFaceColor', 'r');
xlabel('East [km]'); ylabel('North [km]'); zlabel('Altitude [km]');
title('3D Trajectory in ENU (FTS Cutoff)');
legend('Zero Wind', 'Gauss-Markov Wind', 'Impact Point', 'Location', 'south');
grid on; axis equal;

subplot(2, 2, 2);
plot(sim_wind.t, sim_wind.r(3,:)/1e3, 'b-', 'LineWidth', 1.4); hold on;
xline(fs_cfg.rocket.t_abort, 'r--', 'FTS Cutoff', 'LineWidth', 1.2);
xlabel('Flight Time [s]'); ylabel('Altitude [km]');
title('Altitude Profile'); grid on;

subplot(2, 2, 4);
yyaxis left;  plot(sim_wind.t, sim_wind.q/1e3, 'b-', 'LineWidth', 1.4);
ylabel('Dynamic Pressure, q [kPa]');
yyaxis right; plot(sim_wind.t, sim_wind.mach,  'm-', 'LineWidth', 1.2);
ylabel('Mach Number [-]');
xline(fs_cfg.rocket.t_abort, 'r--', 'LineWidth', 1.2);
xlabel('Flight Time [s]'); title('Dynamic Pressure (Max-Q) & Mach Number'); grid on;