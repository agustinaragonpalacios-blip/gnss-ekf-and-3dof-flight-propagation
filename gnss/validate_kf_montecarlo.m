function mc = validate_kf_montecarlo(cfg, N_mc)
% VALIDATE_KF_MONTECARLO Valida la consistencia estadistica del Filtro de
% Kalman mediante N_mc corridas Monte Carlo independientes (Spaghetti,
% sigma empirica vs teorica, ANEES y ANIS).

    fprintf('\nEjecutando validacion Monte Carlo (%d corridas)...\n', N_mc);

    % Primera corrida para fijar dimensiones
    cfg_run      = cfg;
    cfg_run.seed = 1;
    h1           = kalman_linear_enu(cfg_run);
    n_t          = numel(h1.t);

    % Preasignacion de tensores [estado x tiempo x corrida]
    err_all      = zeros(6, n_t, N_mc);
    sigma_all    = zeros(6, n_t, N_mc);
    nees_6_all   = zeros(N_mc, n_t);
    nees_pos_all = zeros(N_mc, n_t);
    nis_all      = nan(N_mc, n_t);

    err_all(:, :, 1)   = h1.err_enu(1:6, :);
    sigma_all(:, :, 1) = h1.sigma_enu(1:6, :);
    nees_6_all(1, :)   = h1.nees_6;
    nees_pos_all(1, :) = h1.nees_pos;
    nis_all(1, :)      = h1.nis_norm;

    for k = 2:N_mc
        cfg_run.seed = k;
        hk = kalman_linear_enu(cfg_run);

        err_all(:, :, k)   = hk.err_enu(1:6, :);
        sigma_all(:, :, k) = hk.sigma_enu(1:6, :);
        nees_6_all(k, :)   = hk.nees_6;
        nees_pos_all(k, :) = hk.nees_pos;
        nis_all(k, :)      = hk.nis_norm;

        if mod(k, 25) == 0 || k == N_mc
            fprintf('  Progreso: %d / %d corridas completadas\n', k, N_mc);
        end
    end

    % Estadisticas de conjunto (ensemble) en cada instante t_k
    mc.N_mc      = N_mc;
    mc.t         = h1.t;
    mc.err_all   = err_all;
    mc.mean_err  = mean(err_all, 3);
    mc.std_emp   = std(err_all, 0, 3);       % Desviacion tipica empirica real
    mc.sigma_kf  = mean(sigma_all, 3);       % Desviacion tipica reportada por el KF
    mc.anees_6   = mean(nees_6_all, 1);
    mc.anees_pos = mean(nees_pos_all, 1);
    mc.anis_norm = mean(nis_all, 1, 'omitnan');

    % Bandas de aceptacion Chi-cuadrado al 95% para ANEES
    mc.bounds_6   = chi2_bounds_95(N_mc, 6);
    mc.bounds_pos = chi2_bounds_95(N_mc, 3);

    % Metricas de regimen permanente (t >= 5 s)
    idx_ss = mc.t >= 5.0;
    ratio_sigma = mean(mc.std_emp(:, idx_ss) ./ mc.sigma_kf(:, idx_ss), 2);
    in_bounds_6   = 100 * mean(mc.anees_6(idx_ss) >= mc.bounds_6(1) & ...
                               mc.anees_6(idx_ss) <= mc.bounds_6(2));
    in_bounds_pos = 100 * mean(mc.anees_pos(idx_ss) >= mc.bounds_pos(1) & ...
                               mc.anees_pos(idx_ss) <= mc.bounds_pos(2));

    fprintf('\n--- Resumen de Validacion Monte Carlo (t >= 5 s) ---\n');
    fprintf('Ratio sigma_emp / sigma_KF (ideal = 1.00):\n');
    fprintf('  Posicion  [E, N, U]: %.2f | %.2f | %.2f\n', ratio_sigma(1), ratio_sigma(3), ratio_sigma(5));
    fprintf('  Velocidad [E, N, U]: %.2f | %.2f | %.2f\n', ratio_sigma(2), ratio_sigma(4), ratio_sigma(6));
    fprintf('ANEES 6-estados medio: %.2f (teorico = 6.00 | banda 95%%: [%.2f, %.2f] | %.1f%% dentro)\n', ...
            mean(mc.anees_6(idx_ss)), mc.bounds_6(1), mc.bounds_6(2), in_bounds_6);
    fprintf('ANEES posicion  medio: %.2f (teorico = 3.00 | banda 95%%: [%.2f, %.2f] | %.1f%% dentro)\n', ...
            mean(mc.anees_pos(idx_ss)), mc.bounds_pos(1), mc.bounds_pos(2), in_bounds_pos);
    fprintf('ANIS normalizado medio: %.2f (teorico = 1.00)\n', mean(mc.anis_norm(idx_ss), 'omitnan'));
end

function bounds = chi2_bounds_95(N_mc, dof)
    df = N_mc * dof;
    if exist('chi2inv', 'file') == 2
        low  = chi2inv(0.025, df) / N_mc;
        high = chi2inv(0.975, df) / N_mc;
    else
        % Aproximacion de Wilson-Hilferty (precision <0.01% para df >= 60)
        z = 1.959964;
        low  = dof * (1 - 2/(9*df) - z*sqrt(2/(9*df)))^3;
        high = dof * (1 - 2/(9*df) + z*sqrt(2/(9*df)))^3;
    end
    bounds = [low, high];
end