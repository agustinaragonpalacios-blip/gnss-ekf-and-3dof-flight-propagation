%% =========================================================================
%  FLIGHT SAFETY: ACOUSTIC RAY TRACING & BLAST OVERPRESSURE ANALYSIS
%  =========================================================================
%  Models blast wave propagation and atmospheric acoustic refraction for a
%  catastrophic pad / low-altitude event (30,000 kg liquid propellant,
%  15% TNT equivalency -> W_TNT = 4,500 kg) at a generic coastal range:
%    1. Builds a lower-atmosphere meteorological profile on top of
%       isa_atmosphere.m + wind_profile_enu.m (elevated thermal inversion +
%       low-level wind shear / jet).
%    2. Traces 2D acoustic ray fans Upwind (shadow zone) and Downwind
%       (ducting & caustic focusing) via exact Hamilton ray equations.
%    3. Verifies numerical conservation of the moving-medium Snell invariant.
%    4. Evaluates Kinney-Graham (1985) peak overpressure Delta_P(R) both for
%       homogeneous spreading and downwind ray-tube caustic focusing against
%       Flight Safety glass-breakage & distant-focusing thresholds.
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

%% 2. Explosive Source & Meteorological Parameters
m_prop      = 30000.0; % Stage-1 propellant mass [kg]
tnt_yield   = 0.15;    % Liquid LOX/hydrocarbon surface TNT equivalency (15%)
W_tnt       = m_prop * tnt_yield; % 4,500 kg TNT equivalent
z_source    = 20.0;    % Launch stack / pad burst height [m]

% Base wind config (consistent with 3-DoF ascent scripts)
wind_cfg.w_surface = [ 6; -3; 0];
wind_cfg.w_jet     = [25;  8; 0];

% Elevated coastal boundary-layer thermal inversion + low-level jet (LLJ)
meteo.dT_inv_K   = 6.0;    % Elevated warm layer amplitude [K]
meteo.z_inv_m    = 1200.0; % Inversion peak altitude [m]
meteo.sig_inv_m  = 450.0;  % Inversion layer thickness [m]
meteo.w_llj_ms   = 20.0;   % Low-level jet peak speed [m/s]
meteo.z_llj_m    = 1500.0; % Low-level jet altitude [m]
meteo.sig_llj_m  = 550.0;  % Low-level jet thickness [m]

% Atmospheric profile function handles (dir_sign: +1 downwind, -1 upwind)
atm_down = @(z) coastal_atm_profile(z, +1, wind_cfg, meteo);
atm_up   = @(z) coastal_atm_profile(z, -1, wind_cfg, meteo);

%% 3. Sample Atmospheric Profiles (0 to 4 km)
z_prof = linspace(0, 4000, 200);
c_prof = zeros(size(z_prof));
w_prof = zeros(size(z_prof));
for k = 1:numel(z_prof)
    [c_prof(k), w_prof(k)] = atm_down(z_prof(k));
end
ceff_down = c_prof + w_prof;
ceff_up   = c_prof - w_prof;

% Critical elevation angle for downwind ducting: cos(th_crit) = c_eff(z0) / max(c_eff)
[c0_d, w0_d] = atm_down(z_source);
ceff_0       = c0_d + w0_d;
ceff_max     = max(ceff_down);
th_crit_deg  = acosd(min(1.0, ceff_0 / ceff_max));

%% 4. Trace Downwind & Upwind Acoustic Ray Fans
cfg_ray.dt    = 0.05;    % RK4 time step [s]
cfg_ray.t_max = 100.0;   % Max propagation time [s]
cfg_ray.x_max = 26000.0; % Max horizontal range [m]
cfg_ray.z_max = 5000.0;  % Max altitude [m]

theta_deg_fan = linspace(0.5, 24.0, 95);
n_rays        = numel(theta_deg_fan);

rays_down = cell(1, n_rays);
rays_up   = cell(1, n_rays);
max_snell_err = 0.0;

for i = 1:n_rays
    th0 = deg2rad(theta_deg_fan(i));
    rays_down{i}  = ray_trace_2d(z_source, th0, atm_down, cfg_ray);
    rays_up{i}    = ray_trace_2d(z_source, th0, atm_up,   cfg_ray);
    max_snell_err = max([max_snell_err, rays_down{i}.max_snell_err, rays_up{i}.max_snell_err]);
end

% Extract downwind rays that refract back to ground
hit_mask   = cellfun(@(r) r.hit_ground, rays_down);
th_hit     = deg2rad(theta_deg_fan(hit_mask));
x_hit      = cellfun(@(r) r.x_impact,  rays_down(hit_mask));
path_hit   = cellfun(@(r) r.path_len,  rays_down(hit_mask));
th_g_hit   = cellfun(@(r) r.th_impact, rays_down(hit_mask));

%% 5. Blast Overpressure & Ray-Tube Caustic Focusing Factor
R_hom_m    = linspace(300, 25000, 500);
dP_hom_kPa = blast_overpressure_kg(R_hom_m, W_tnt, true) / 1e3;

F_cap = 3.5; % Physical diffraction/Airy caustic cap
if numel(x_hit) >= 4
    dxdth = abs(gradient(x_hit, th_hit));
    F_raw = sqrt((x_hit .* cos(th_hit)) ./ max(sin(th_g_hit) .* dxdth, 1e-6));
    F_foc = min(F_raw, F_cap);

    dP_ray_hom_kPa = blast_overpressure_kg(path_hit, W_tnt, true) / 1e3;
    dP_ray_foc_kPa = F_foc .* dP_ray_hom_kPa;

    [x_caustic_m, ~]        = min(x_hit);
    [dP_peak_foc, idx_pk_f] = max(dP_ray_foc_kPa);
    x_peak_foc_m            = x_hit(idx_pk_f);
else
    F_foc = []; dP_ray_foc_kPa = [];
    x_caustic_m = NaN; dP_peak_foc = NaN; x_peak_foc_m = NaN;
end

% Flight Safety Overpressure Thresholds [kPa]
th_struct_kPa = 7.0;  % ~1.0 psi: minor structural damage / widespread glass breakage
th_glass10    = 2.0;  % ~0.3 psi: ~10% window breakage (exclusion boundary)
th_glass1     = 1.0;  % ~0.15 psi: ~1% large-pane glass breakage
th_focus_lim  = 0.35; % ~0.05 psi (~145 dB): distant acoustic focusing alert limit

R_7kPa   = interp1(dP_hom_kPa, R_hom_m, th_struct_kPa, 'linear', NaN) / 1e3;
R_2kPa   = interp1(dP_hom_kPa, R_hom_m, th_glass10,    'linear', NaN) / 1e3;
R_1kPa   = interp1(dP_hom_kPa, R_hom_m, th_glass1,     'linear', NaN) / 1e3;
R_035kPa = interp1(dP_hom_kPa, R_hom_m, th_focus_lim,  'linear', NaN) / 1e3;

%% 6. Console Flight Safety Summary
fprintf('=== ACOUSTIC RAY TRACING & BLAST OVERPRESSURE REPORT ===\n');
fprintf('Source:               %.0f kg propellant (%.0f%% yield -> %.0f kg TNT, 1.8x ground refl.)\n', ...
        m_prop, 100*tnt_yield, W_tnt);
fprintf('Atmosphere:           c_eff(z0) = %.1f m/s | max c_eff(down) = %.1f m/s | th_crit = %.2f deg\n', ...
        ceff_0, ceff_max, th_crit_deg);
fprintf('Snell Invariant Err:  %.2e (numerical RK4 verification)\n\n', max_snell_err);

fprintf('Homogeneous Overpressure Hazard Radii:\n');
fprintf('  7.00 kPa (Structural/Eardrum):   R = %.2f km\n', R_7kPa);
fprintf('  2.00 kPa (10%% Window Breakage):  R = %.2f km\n', R_2kPa);
fprintf('  1.00 kPa (1%% Window Breakage):   R = %.2f km\n', R_1kPa);
fprintf('  0.35 kPa (Focusing Alert Limit): R = %.2f km\n\n', R_035kPa);

fprintf('Downwind Atmospheric Refraction & Caustic Focusing:\n');
fprintf('  Refracted Ground Returns: %d / %d rays (theta0 <= %.1f deg)\n', ...
        sum(hit_mask), n_rays, max(theta_deg_fan(hit_mask)));
fprintf('  Caustic Inner Edge:       x = %.2f km\n', x_caustic_m / 1e3);
fprintf('  Peak Focused Overpress.:  %.2f kPa at x = %.2f km (vs. %.2f kPa homogeneous)\n', ...
        dP_peak_foc, x_peak_foc_m / 1e3, ...
        blast_overpressure_kg(x_peak_foc_m, W_tnt, true) / 1e3);

%% 7. Visualization: Meteo Profiles, 2D Ray Tracing & Blast Overpressure
fig = figure('Color', 'w', 'Position', [50, 60, 1280, 600]);

% Left panel: Effective Sound Speed & Wind Profiles
subplot(2, 3, [1, 4]); hold on; grid on;
plot(c_prof,    z_prof/1e3, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Sound Speed c(z)');
plot(ceff_down, z_prof/1e3, 'r-',  'LineWidth', 2.0, 'DisplayName', 'Downwind c_{eff} = c + w');
plot(ceff_up,   z_prof/1e3, 'b-',  'LineWidth', 2.0, 'DisplayName', 'Upwind c_{eff} = c - w');
xline(ceff_0, 'r:', 'c_{eff}(z_0)', 'LineWidth', 1.2, ...
      'LabelVerticalAlignment', 'bottom', 'LabelHorizontalAlignment', 'right', ...
      'HandleVisibility', 'off');
xlabel('Propagation Speed [m/s]');
ylabel('Altitude [km]');
title('Thermal Inversion + LLJ Profile');
xlim([305, 372]); ylim([0, 4.0]);
legend('Location', 'northeast', 'FontSize', 8);

% Top-right panel: 2D Acoustic Ray Tracing (Upwind Shadow vs. Downwind Duct)
subplot(2, 3, [2, 3]); hold on; grid on;
plot_idx = 1:4:n_rays;

for idx = plot_idx
    r = rays_up{idx};
    if idx == plot_idx(1)
        plot(-r.x/1e3, r.z/1e3, 'Color', [0.15 0.45 0.85], 'LineWidth', 1.0, ...
             'DisplayName', 'Upwind Rays (Shadow Zone)');
    else
        plot(-r.x/1e3, r.z/1e3, 'Color', [0.15 0.45 0.85], 'LineWidth', 0.9, 'HandleVisibility', 'off');
    end
end

lbl_duct = false; lbl_esc = false;
for idx = plot_idx
    r = rays_down{idx};
    if r.hit_ground
        if ~lbl_duct
            plot(r.x/1e3, r.z/1e3, 'Color', [0.85 0.20 0.10], 'LineWidth', 1.1, ...
                 'DisplayName', 'Downwind Ducted Rays (Focusing)');
            lbl_duct = true;
        else
            plot(r.x/1e3, r.z/1e3, 'Color', [0.85 0.20 0.10], 'LineWidth', 0.95, 'HandleVisibility', 'off');
        end
    else
        if ~lbl_esc
            plot(r.x/1e3, r.z/1e3, 'Color', [0.65 0.65 0.65], 'LineWidth', 0.8, ...
                 'DisplayName', 'Escaping Rays (\theta_0 > \theta_{crit})');
            lbl_esc = true;
        else
            plot(r.x/1e3, r.z/1e3, 'Color', [0.65 0.65 0.65], 'LineWidth', 0.8, 'HandleVisibility', 'off');
        end
    end
end

plot(0, z_source/1e3, 'k^', 'MarkerSize', 9, 'MarkerFaceColor', 'y', 'DisplayName', 'Blast Source (Pad)');
if ~isnan(x_caustic_m)
    plot(x_caustic_m/1e3, 0, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r', ...
         'DisplayName', sprintf('Caustic Focus (%.1f km)', x_caustic_m/1e3));
end
text(-14.8, 0.75, {'ACOUSTIC', 'SHADOW ZONE'}, 'Color', [0.1 0.3 0.7], ...
     'FontWeight', 'bold', 'FontSize', 9);

xlim([-16, 22]); ylim([0, 3.8]);
xlabel('Horizontal Range [km]   (<- Upwind | Downwind ->)');
ylabel('Altitude [km]');
title('2D Stratified Acoustic Ray Tracing (Hamilton Equations)');
legend('Location', 'northwest', 'FontSize', 8);

% Bottom-right panel: Blast Overpressure vs. Range (Homogeneous vs. Focused)
subplot(2, 3, [5, 6]); hold on; grid on;
set(gca, 'YScale', 'log');

plot(R_hom_m/1e3, dP_hom_kPa, 'b-', 'LineWidth', 2.0, ...
     'DisplayName', 'Homogeneous Kinney-Graham \DeltaP(R)');

if ~isempty(dP_ray_foc_kPa)
    [x_s, ord] = sort(x_hit / 1e3);
    dP_s       = dP_ray_foc_kPa(ord);
    plot(x_s, dP_s, 'r.', 'MarkerSize', 10, 'DisplayName', 'Downwind Refracted / Focused Rays');
    plot(x_peak_foc_m/1e3, dP_peak_foc, 'rp', 'MarkerSize', 12, 'MarkerFaceColor', 'r', ...
         'DisplayName', sprintf('Peak Caustic Focus (%.2f kPa @ %.1f km)', dP_peak_foc, x_peak_foc_m/1e3));
end

yline(th_struct_kPa, 'k-',  '7.0 kPa (Structural)',     'LineWidth', 1.1, ...
      'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
yline(th_glass10,    'm--', '2.0 kPa (10% Glass)',      'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(th_glass1,     'r--', '1.0 kPa (1% Glass)',       'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(th_focus_lim,  'r:',  '0.35 kPa (Focus Alert)',   'LineWidth', 1.3, 'HandleVisibility', 'off');

xlim([0, 22]); ylim([0.08, 25]);
xlabel('Downwind Range from Launch Pad [km]');
ylabel('Peak Overpressure, \DeltaP [kPa] (log)');
title(sprintf('Blast Overpressure Hazard Curve (W_{TNT} = %.0f kg, Surface Burst)', W_tnt));
legend('Location', 'northeast', 'FontSize', 8);

sgtitle('Flight Safety: Atmospheric Acoustic Ray Tracing & Blast Overpressure (Coastal Launch Range)', ...
        'FontWeight', 'bold');
exportgraphics(fig, fullfile(res_dir, 'flight_safety_acoustic_blast.png'), 'Resolution', 200);

%% Local Meteorological Profile Helper (Reuses isa_atmosphere & wind_profile_enu)
function [c_local, w_along] = coastal_atm_profile(z, dir_sign, wind_cfg, meteo)
    z = max(z, 0.0);
    [~, ~, T_isa] = isa_atmosphere(z);

    % Superpose elevated coastal boundary-layer warm inversion
    T_local = T_isa + meteo.dT_inv_K * exp(-0.5 * ((z - meteo.z_inv_m) / meteo.sig_inv_m)^2);
    c_local = sqrt(1.4 * 287.058 * T_local);

    % Base horizontal wind speed from wind_profile_enu + low-level jet (LLJ)
    w_vec   = wind_profile_enu(z, wind_cfg);
    w_base  = hypot(w_vec(1), w_vec(2));
    w_llj   = meteo.w_llj_ms * exp(-0.5 * ((z - meteo.z_llj_m) / meteo.sig_llj_m)^2);
    w_along = dir_sign * (w_base + w_llj);
end