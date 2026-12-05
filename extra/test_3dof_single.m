%% test_3dof_single.m
% Verificacion fisica del propagador 3-DoF (escala Spectrum en Andoya Space).

clc; clear; close all;
% Añadir rutas del proyecto (funciona con Run y Run Section)
extra_dir = fileparts(mfilename('fullpath'));
if isempty(extra_dir)
    if exist(fullfile(pwd, 'extra'), 'dir')
        extra_dir = fullfile(pwd, 'extra');
    else
        extra_dir = pwd;
    end
end
root_dir = fileparts(extra_dir);

addpath(fullfile(root_dir, 'utils'), ...
        extra_dir, ...
        fullfile(extra_dir, 'models'));
% Configuracion base del lanzador y entorno
fs_cfg.R_earth      = 6378137.0;
fs_cfg.dt           = 0.1;         % Paso RK4 [s]
fs_cfg.t_max        = 400.0;       % Tiempo maximo de vuelo [s]
fs_cfg.save_history = true;

% Punto de lanzamiento: Andoya Space (Noruega, base de Isar Aerospace)
fs_cfg.launch.coord_ref   = [69.294; 16.020; 0]; % [lat; lon; alt]
fs_cfg.launch.azimuth_deg = 350;                 % Rumbo hacia el Mar de Noruega

% Vehiculo (parametros representativos clase small-launcher)
fs_cfg.rocket.m0      = 40000;     % Masa inicial [kg]
fs_cfg.rocket.m_dry   = 10000;     % Masa seca + etapas superiores [kg]
fs_cfg.rocket.T_nom   = 550e3;     % Empuje nominal [N] (T/W0 ~ 1.40)
fs_cfg.rocket.Isp     = 290;       % Impulso especifico [s]
fs_cfg.rocket.A_ref   = pi * 1.0^2;% Diametro 2.0 m -> area frontal [m^2]
fs_cfg.rocket.t_abort = 45.0;      % Corte de motor / FTS abort [s]

% Guiado (pitch-over + gravity turn)
fs_cfg.guidance.t_pitch_start  = 8.0;
fs_cfg.guidance.t_pitch_end    = 14.0;
fs_cfg.guidance.pitch_kick_deg = 8.0;

% Viento ENU (medio + rafagas Gauss-Markov)
fs_cfg.wind.w_surface = [ 6; -3; 0];  % Viento en superficie [m/s]
fs_cfg.wind.w_jet     = [25;  8; 0];  % Chorro en altura (~11 km) [m/s]
fs_cfg.wind.sigma     = [ 8;  8; 2];  % Desv. tipica rafagas [m/s]
fs_cfg.wind.tau       = [30; 30; 15]; % Tiempo de correlacion [s]

% 1. Caso con viento estocastico
sim_wind = propagate_3dof_enu(fs_cfg, 42);

% 2. Caso referencia sin viento
fs_nowind = fs_cfg;
fs_nowind.wind.w_surface = [0; 0; 0];
fs_nowind.wind.w_jet     = [0; 0; 0];
fs_nowind.wind.sigma     = [0; 0; 0];
sim_nom = propagate_3dof_enu(fs_nowind, 42);

% Resumen por consola
fprintf('=== Verificacion 3-DoF (Aborto FTS en t = %.1f s) ===\n', fs_cfg.rocket.t_abort);
fprintf('Sin viento -> Apogeo: %.2f km | Max-Q: %.1f kPa | Impacto (E,N): (%.2f, %.2f) km | t_imp: %.1f s\n', ...
        sim_nom.max_alt/1e3, sim_nom.max_q/1e3, sim_nom.r_impact(1)/1e3, sim_nom.r_impact(2)/1e3, sim_nom.t_impact);
fprintf('Con viento -> Apogeo: %.2f km | Max-Q: %.1f kPa | Impacto (E,N): (%.2f, %.2f) km | t_imp: %.1f s\n', ...
        sim_wind.max_alt/1e3, sim_wind.max_q/1e3, sim_wind.r_impact(1)/1e3, sim_wind.r_impact(2)/1e3, sim_wind.t_impact);
fprintf('Desviacion de impacto inducida por viento: %.0f m\n', norm(sim_wind.r_impact - sim_nom.r_impact));

% Graficas de verificacion
figure('Name', 'Verificacion 3-DoF: Trayectoria y Perfil Aerodinamico');
subplot(2,2,[1,3]);
plot3(sim_nom.r(1,:)/1e3,  sim_nom.r(2,:)/1e3,  sim_nom.r(3,:)/1e3,  'k--', 'LineWidth', 1.2); hold on;
plot3(sim_wind.r(1,:)/1e3, sim_wind.r(2,:)/1e3, sim_wind.r(3,:)/1e3, 'b',   'LineWidth', 1.3);
plot3(sim_wind.r_impact(1)/1e3, sim_wind.r_impact(2)/1e3, 0, 'ro', 'MarkerFaceColor', 'r');
xlabel('Este [km]'); ylabel('Norte [km]'); zlabel('Altitud [km]');
title('Trayectoria 3D en ENU (Aborto FTS)');
legend('Sin viento', 'Con viento GM', 'Impacto', 'Location', 'best');
grid on; axis equal;

subplot(2,2,2);
plot(sim_wind.t, sim_wind.r(3,:)/1e3, 'b', 'LineWidth', 1.2); hold on;
xline(fs_cfg.rocket.t_abort, 'r--', 'FTS Cutoff');
xlabel('Tiempo [s]'); ylabel('Altitud [km]'); title('Perfil de Altitud'); grid on;

subplot(2,2,4);
yyaxis left;  plot(sim_wind.t, sim_wind.q/1e3, 'b', 'LineWidth', 1.2); ylabel('Presion dinamica $q$ [kPa]', 'Interpreter', 'latex');
yyaxis right; plot(sim_wind.t, sim_wind.mach,  'm', 'LineWidth', 1.1); ylabel('Mach');
xline(fs_cfg.rocket.t_abort, 'r--');
xlabel('Tiempo [s]'); title('Max-Q y Numero de Mach'); grid on;