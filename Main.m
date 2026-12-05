%% 

%% Main.m
% Script principal: configuracion, simulacion GNSS/KF y representacion.

clc; clear; close all;

% Añadir automaticamente todas las subcarpetas (utils, gnss, representation, extra)
root_dir = fileparts(mfilename('fullpath'));
addpath(genpath(root_dir));

% =========================================================================
% 1. Configuracion centralizada (cfg)
% =========================================================================
cfg.seed = 42;                         % Semilla para reproducibilidad

% Constantes fisicas (WGS-84 / SI)
cfg.R_earth = 6378137.0;               % Radio ecuatorial [m]
cfg.c       = 299792458.0;             % Velocidad de la luz [m/s]
cfg.omega_e = 7.2921150e-5;            % Velocidad angular terrestre [rad/s]

% Origen del sistema local ENU
cfg.coord_ref = [30; 0; 0];            % [lat_deg; lon_deg; alt_m]

% Trayectoria nominal estrictamente en ENU: [Este; Norte; Arriba]
cfg.r0_enu    = [100; 200; 200];       % [e0; n0; u0] [m]
cfg.v_nom_enu = [ 40;  80;  10];       % [ve; vn; vu] [m/s]

% Proceso Gauss-Markov de 1er orden en velocidad (ENU)
cfg.gm.sigma = [30; 20; 10];           % [sigma_e; sigma_n; sigma_u] [m/s]
cfg.gm.tau   = [100; 100; 100];        % [tau_e; tau_n; tau_u] [s]

% Parametros temporales
cfg.h  = 0.01;                         % Paso de integracion fisica [s]
cfg.Ts = 0.25;                         % Periodo de muestreo del filtro [s]
cfg.Tf = 80.0;                         % Tiempo final [s]

% Constelacion GPS
cfg.gps.R_orb          = 26560e3;      % Radio orbital [m]
cfg.gps.T_orb          = 12 * 3600;    % Periodo orbital [s]
cfg.gps.inc_deg        = 55;           % Inclinacion [deg]
cfg.gps.n_planes       = 6;
cfg.gps.n_per_plane    = 4;
cfg.gps.elev_min_deg   = 5;            % Mascara de elevacion [deg]
cfg.gps.apply_eci2ecef = true;         % Rotacion ECI -> ECEF

% Filtro de Kalman (7 estados ECEF: [x, vx, y, vy, z, vz, b])
cfg.kf.sig_rho    = 10.0;              % Ruido de pseudodistancia [m]
cfg.kf.bias_dt    = 1e-5;              % Sesgo de reloj real [s]
cfg.kf.bias_m     = cfg.kf.bias_dt * cfg.c;
cfg.kf.sigma_bias = 50.0;              % Ruido de proceso en sesgo [m]
cfg.kf.P0_diag    = [500^2, 30^2, 500^2, 30^2, 500^2, 30^2, 5000^2];
cfg.kf.init_err   = [550; 15; 350; -20; -400; 5; 0]; % Error inicial deliberado

% =========================================================================
% 2. Ejecucion de la simulacion GNSS + Filtro de Kalman
% =========================================================================
hist = kalman_linear_enu(cfg);

% Comprobacion cuantitativa de consistencia (+/- 1 sigma tras transitorio)
idx_ss   = hist.t >= 5.0;
pct_1sig = 100 * mean(abs(hist.err_enu(1:6, idx_ss)) <= hist.sigma_enu(1:6, idx_ss), 2);
fprintf('Consistencia del filtro (t >= 5 s, referencia teorica ~68.3%%):\n');
fprintf('  Posicion  [E, N, U]: %.1f%% | %.1f%% | %.1f%%\n', pct_1sig(1), pct_1sig(3), pct_1sig(5));
fprintf('  Velocidad [E, N, U]: %.1f%% | %.1f%% | %.1f%%\n', pct_1sig(2), pct_1sig(4), pct_1sig(6));

% =========================================================================
% 3. Representacion grafica
% =========================================================================
plot_kf_results(hist, cfg.Tf);

% =========================================================================
% 4. Validacion estadistica Monte Carlo (ANEES / ANIS)
% =========================================================================
cfg.run_mc_validation = true;
cfg.N_mc              = 1000;   % 100 corridas independientes (~5-10 s)

if cfg.run_mc_validation
    mc = validate_kf_montecarlo(cfg, cfg.N_mc);
    plot_kf_validation(mc, cfg.Tf);
end