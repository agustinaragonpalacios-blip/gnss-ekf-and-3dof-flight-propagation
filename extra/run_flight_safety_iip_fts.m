%% =========================================================================
%  FLIGHT SAFETY ANALYSIS: REAL-TIME IIP & AUTONOMOUS FTS CORRIDOR CONTAINMENT
%  =========================================================================
%  Simulates a small-launcher first-stage ascent from a generic coastal
%  launch range (offshore azimuth = 350 deg) under three scenarios:
%    1. Nominal ascent with AFTS armed (verifying zero false terminations)
%       and Vacuum vs. Atmospheric 3-DoF IIP comparison
%    2. Off-nominal TVC hardover (+12 deg Eastward at t=22 s) WITHOUT FTS
%    3. Same TVC hardover WITH Autonomous FTS monitoring the real-time IIP
%       against a cross-range Flight Safety Limit (FSL = 5.5 km) to protect
%       an Eastern coastal No-Go boundary (CR >= 8.5 km).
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

%% 2. Baseline Launcher & Safety Corridor Configuration (Coastal Range)
cfg.R_earth      = 6378137.0;
cfg.dt           = 0.1;
cfg.t_max        = 500.0;
cfg.save_history = true;

cfg.launch.azimuth_deg = 350.0;   % Offshore corridor azimuth [deg]

% First-stage vehicle parameters (generic small-launcher class)
cfg.rocket.m0      = 40000;
cfg.rocket.m_dry   = 10000;
cfg.rocket.T_nom   = 550e3;       % T/W0 ~ 1.40
cfg.rocket.Isp     = 290;
cfg.rocket.A_ref   = pi * 1.0^2;  % 2.0 m diameter
cfg.rocket.t_abort = 90.0;        % Nominal stage-1 burn / cutoff [s]

% Active TVC inertial gravity turn
cfg.guidance.mode           = 'inertial';
cfg.guidance.t_pitch_start  = 8.0;
cfg.guidance.t_pitch_end    = 14.0;
cfg.guidance.pitch_kick_deg = 3.5;

% Wind profile (surface + tropopause jet + Gauss-Markov gusts)
cfg.wind.w_surface = [ 6; -3; 0];
cfg.wind.w_jet     = [25;  8; 0];
cfg.wind.sigma     = [ 6;  6; 1.5];
cfg.wind.tau       = [30; 30; 15];

% Safety Corridor Limits (Cross-range right of launch azimuth = Eastward)
CR_FSL  = 5500.0; % Flight Safety Limit for IIP trigger [m]
CR_NOGO = 8500.0; % Protected coastal No-Go boundary [m]

cfg.fts.track_iip       = true;
cfg.fts.iip_check_dt    = 0.5;
cfg.fts.t_arm           = 5.0;
cfg.fts.cr_fsl          = CR_FSL;
cfg.fts.delay_s         = 0.5;   % Detection + command + termination latency [s]
cfg.fts.breakup_cd_mult = 1.0;   % Intact thrust-termination fallback
cfg.fts.iip_cd_mult     = 1.0;

%% 3. Run Three Flight Safety Scenarios (Identical Wind Seed for Fair Comparison)
seed = 42;

% Case 1: Nominal ascent (AFTS armed to verify zero false triggers)
cfg_nom = cfg;
cfg_nom.fts.enable_afts = true;
sim_nom = propagate_3dof_enu(cfg_nom, seed);

% Case 2: TVC Hardover Failure (+12 deg East at t = 22 s) — NO FTS
cfg_fail = cfg;
cfg_fail.fault.type               = 'tvc_hardover';
cfg_fail.fault.t_start            = 22.0;
cfg_fail.fault.tvc_deflection_deg = 12.0;
cfg_fail.fts.enable_afts          = false;
sim_fail = propagate_3dof_enu(cfg_fail, seed);

% Case 3: Same TVC Hardover Failure — AUTONOMOUS FTS ACTIVE
cfg_afts = cfg_fail;
cfg_afts.fts.enable_afts = true;
sim_afts = propagate_3dof_enu(cfg_afts, seed);

%% 4. Transform Ground Tracks to Corridor Frame (Downrange / Cross-Range)
az   = deg2rad(cfg.launch.azimuth_deg);
u_dr = [sin(az); cos(az)];   % Downrange unit vector
u_cr = [cos(az); -sin(az)];  % Cross-range unit vector (+East)

to_dr = @(xy) (u_dr' * xy) / 1e3; % [km]
to_cr = @(xy) (u_cr' * xy) / 1e3; % [km]

cr_imp_nom  = to_cr(sim_nom.r_impact(1:2));
cr_imp_fail = to_cr(sim_fail.r_impact(1:2));
cr_imp_afts = to_cr(sim_afts.r_impact(1:2));

%% 5. Console Flight Safety Report
fprintf('=== FLIGHT SAFETY SCENARIO REPORT (Coastal Range, Az = %.0f deg) ===\n', cfg.launch.azimuth_deg);
fprintf('Corridor Limits:  FSL = +/-%.1f km | Coastal No-Go = +%.1f km\n\n', CR_FSL/1e3, CR_NOGO/1e3);

fprintf('1) Nominal Ascent (AFTS Armed):\n');
fprintf('   Apogee = %6.2f km | Max-Q = %5.1f kPa | Impact CR = %+6.2f km | DR = %6.2f km | False FTS = %s\n', ...
        sim_nom.max_alt/1e3, sim_nom.max_q/1e3, cr_imp_nom, to_dr(sim_nom.r_impact(1:2)), ...
        ternary(sim_nom.fts_detected, 'YES', 'NO'));

fprintf('2) TVC Hardover (+%.0f deg at t=%.0fs) — NO FTS:\n', ...
        cfg_fail.fault.tvc_deflection_deg, cfg_fail.fault.t_start);
fprintf('   Impact CR = %+6.2f km | DR = %6.2f km -> %s\n', ...
        cr_imp_fail, to_dr(sim_fail.r_impact(1:2)), ...
        ternary(cr_imp_fail >= CR_NOGO/1e3, 'NO-GO ZONE BREACH!', 'Contained'));

fprintf('3) TVC Hardover — AUTONOMOUS FTS ACTIVE:\n');
fprintf('   IIP FSL Detect = %.2f s | Cutoff (+%.1fs delay) = %.2f s\n', ...
        sim_afts.t_fts_detect, cfg_afts.fts.delay_s, sim_afts.t_fts_cutoff);
fprintf('   Impact CR = %+6.2f km | DR = %6.2f km -> %s (margin = %.2f km)\n', ...
        cr_imp_afts, to_dr(sim_afts.r_impact(1:2)), ...
        ternary(cr_imp_afts < CR_NOGO/1e3, 'CONTAINED IN SAFE CORRIDOR', 'BREACH'), ...
        CR_NOGO/1e3 - cr_imp_afts);

%% 6. Visualization: Flight Safety Corridor, IIP Locus & Altitude/Max-Q
fig = figure('Color', 'w', 'Position', [50, 60, 1280, 580]);

% Left panel (spans height): Ground Track & IIP in Corridor Coordinates (CR vs DR)
subplot(2, 2, [1, 3]); hold on; grid on;

dr_max_plot = max([to_dr(sim_nom.r_impact(1:2)), to_dr(sim_fail.r_impact(1:2)), 65]) * 1.05;
cr_max_plot = max(cr_imp_fail + 4, 18);

% Shaded Protected Coastal No-Go Zone
fill([CR_NOGO/1e3, cr_max_plot, cr_max_plot, CR_NOGO/1e3], ...
     [-5, -5, dr_max_plot, dr_max_plot], ...
     [0.95 0.78 0.78], 'EdgeColor', 'none', 'FaceAlpha', 0.65, ...
     'DisplayName', 'Protected Coastline (No-Go Zone)');

% Safety Boundaries
xline( CR_NOGO/1e3, 'r-',  'LineWidth', 1.8, 'DisplayName', sprintf('No-Go Boundary (+%.1f km)', CR_NOGO/1e3));
xline( CR_FSL/1e3,  'r--', 'LineWidth', 1.5, 'DisplayName', sprintf('IIP Flight Safety Limit (+%.1f km)', CR_FSL/1e3));
xline(-CR_FSL/1e3,  'r--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(0,            'k:',  'LineWidth', 1.0, 'DisplayName', 'Nominal Launch Azimuth (350^\circ)');

% Nominal ground track + Vacuum vs Atmospheric IIP
plot(to_cr(sim_nom.r(1:2,:)),  to_dr(sim_nom.r(1:2,:)),  'b-',  'LineWidth', 1.8, 'DisplayName', 'Nominal Ground Track');
plot(to_cr(sim_nom.iip_vac),   to_dr(sim_nom.iip_vac),   'c:',  'LineWidth', 1.5, 'DisplayName', 'Nominal Vacuum IIP');
plot(to_cr(sim_nom.iip_atm),   to_dr(sim_nom.iip_atm),   'b--', 'LineWidth', 1.3, 'DisplayName', 'Nominal 3-DoF Atm. IIP');

% Off-nominal TVC hardover without FTS
plot(to_cr(sim_fail.r(1:2,:)), to_dr(sim_fail.r(1:2,:)), 'm-',  'LineWidth', 1.6, 'DisplayName', 'TVC Fault (No FTS)');
plot(cr_imp_fail, to_dr(sim_fail.r_impact(1:2)), 'mx', 'MarkerSize', 11, 'LineWidth', 2.2, 'HandleVisibility', 'off');

% Off-nominal TVC hardover WITH AFTS + its real-time IIP trace
plot(to_cr(sim_afts.r(1:2,:)), to_dr(sim_afts.r(1:2,:)), 'g-',  'LineWidth', 2.2, 'DisplayName', 'TVC Fault + AFTS Cutoff');
plot(to_cr(sim_afts.iip_atm),  to_dr(sim_afts.iip_atm),  'k-.', 'LineWidth', 1.4, 'DisplayName', 'Fault Real-Time IIP Track');
plot(cr_imp_afts, to_dr(sim_afts.r_impact(1:2)), 'go', 'MarkerSize', 9, 'MarkerFaceColor', 'g', ...
     'MarkerEdgeColor', 'k', 'DisplayName', 'AFTS Safe Impact');

% Launch Pad
plot(0, 0, 'k^', 'MarkerSize', 9, 'MarkerFaceColor', 'y', 'DisplayName', 'Launch Pad');

xlim([-8, cr_max_plot]); ylim([-2, dr_max_plot]);
xlabel('Cross-Range [+Eastward] [km]');
ylabel('Downrange [km]');
title('Range Safety Corridor, Real-Time IIP & AFTS Containment');
legend('Location', 'northwest', 'FontSize', 8);

% Top-right panel: Altitude profiles
subplot(2, 2, 2); hold on; grid on;
plot(sim_nom.t,  sim_nom.r(3,:)/1e3,  'b-',  'LineWidth', 1.7);
plot(sim_fail.t, sim_fail.r(3,:)/1e3, 'm--', 'LineWidth', 1.5);
plot(sim_afts.t, sim_afts.r(3,:)/1e3, 'g-',  'LineWidth', 2.0);
xline(cfg_fail.fault.t_start, 'k:', 'TVC Fault', 'LineWidth', 1.2);
if ~isnan(sim_afts.t_fts_cutoff)
    xline(sim_afts.t_fts_cutoff, 'r--', sprintf('AFTS Cutoff (%.1fs)', sim_afts.t_fts_cutoff), 'LineWidth', 1.3);
end
xlabel('Flight Time [s]'); ylabel('Altitude [km]');
title('Altitude Profile: Nominal vs. Fault & AFTS');
legend('Nominal', 'TVC Fault (No FTS)', 'TVC Fault + AFTS', 'Location', 'northeast');

% Bottom-right panel: Cross-Range IIP Evolution vs. FSL
subplot(2, 2, 4); hold on; grid on;
plot(sim_nom.iip_t,  to_cr(sim_nom.iip_atm),  'b-',  'LineWidth', 1.6);
plot(sim_fail.iip_t, to_cr(sim_fail.iip_atm), 'm--', 'LineWidth', 1.5);
plot(sim_afts.iip_t, to_cr(sim_afts.iip_atm), 'g-',  'LineWidth', 2.2);
yline(CR_FSL/1e3,  'r--', sprintf('FSL (+%.1f km)',   CR_FSL/1e3),  'LineWidth', 1.4);
yline(CR_NOGO/1e3, 'r-',  sprintf('No-Go (+%.1f km)', CR_NOGO/1e3), 'LineWidth', 1.5);
if ~isnan(sim_afts.t_fts_detect)
    plot(sim_afts.t_fts_detect, CR_FSL/1e3, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
end
xlabel('Powered Flight Time [s]'); ylabel('IIP Cross-Range [km]');
title('Real-Time IIP Cross-Range Monitor & Trigger Point');
xlim([0, 95]); ylim([-2, max(12, CR_NOGO/1e3 + 6)]);
legend('Nominal IIP', 'Fault IIP (No FTS)', 'Fault IIP (AFTS)', 'Location', 'northwest');

sgtitle('3-DoF Flight Safety Analysis: Real-Time IIP & Autonomous FTS (Coastal Launch Range)', 'FontWeight', 'bold');
exportgraphics(fig, fullfile(res_dir, 'flight_safety_iip_fts_corridor.png'), 'Resolution', 200);

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end