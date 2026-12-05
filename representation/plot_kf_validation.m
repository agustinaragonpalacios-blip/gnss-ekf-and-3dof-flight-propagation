function plot_kf_validation(mc, Tf)
% PLOT_KF_VALIDATION Representa la validacion Monte Carlo del Filtro de Kalman.

    % --- Figura 5: Spaghetti + sigma empirica vs sigma del filtro ---
    figure('Name', sprintf('Validacion MC (%d corridas): Errores ENU', mc.N_mc));

    % Orden de subplots: columna izq = Posicion [E,N,U], columna der = Velocidad [E,N,U]
    idx_map = [1, 2, 3, 4, 5, 6];
    ylbls   = {'$\epsilon_e$ [m]', '$\epsilon_{v,e}$ [m/s]', ...
               '$\epsilon_n$ [m]', '$\epsilon_{v,n}$ [m/s]', ...
               '$\epsilon_u$ [m]', '$\epsilon_{v,u}$ [m/s]'};
    ylims   = {[-15, 15], [-15, 15], [-15, 15], [-15, 15], [-25, 25], [-15, 15]};

    n_plot = min(mc.N_mc, 40); % Dibujar hasta 40 corridas para no saturar

    for s = 1:6
        st = idx_map(s);
        subplot(3, 2, s); hold on;

        % Corridas individuales (gris claro)
        for k = 1:n_plot
            plot(mc.t, squeeze(mc.err_all(st, :, k)), 'Color', [0.75 0.75 0.75], 'LineWidth', 0.4);
        end

        % Media, +/-1 sigma empirica y +/-1 sigma KF
        h_mean = plot(mc.t,  mc.mean_err(st, :), 'k',   'LineWidth', 1.2);
        h_emp  = plot(mc.t,  mc.std_emp(st, :),  'b',   'LineWidth', 1.3);
                 plot(mc.t, -mc.std_emp(st, :),  'b',   'LineWidth', 1.3);
        h_kf   = plot(mc.t,  mc.sigma_kf(st, :), 'r--', 'LineWidth', 1.3);
                 plot(mc.t, -mc.sigma_kf(st, :), 'r--', 'LineWidth', 1.3);

        set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 9);
        ylabel(ylbls{s}, 'Interpreter', 'latex', 'FontSize', 11);
        xlim([0, Tf]); ylim(ylims{s});
        grid on; grid minor;

        if s == 1
            title('Error de Posicion (ENU)', 'Interpreter', 'latex', 'FontSize', 11);
            legend([h_mean, h_emp, h_kf], {'Media', '$\pm 1\sigma$ emp.', '$\pm 1\sigma$ KF'}, ...
                   'Location', 'northeast', 'Interpreter', 'latex', 'FontSize', 8);
        elseif s == 2
            title('Error de Velocidad (ENU)', 'Interpreter', 'latex', 'FontSize', 11);
        end

        if s >= 5
            xlabel('Tiempo, $t$ [s]', 'Interpreter', 'latex', 'FontSize', 11);
        else
            set(gca, 'XTickLabel', []);
        end
    end

    % --- Figura 6: ANEES y ANIS ---
    figure('Name', sprintf('Validacion MC (%d corridas): ANEES y ANIS', mc.N_mc));

    % Subplot 1: ANEES 6 estados
    subplot(3, 1, 1); hold on;
    plot(mc.t, mc.anees_6, 'b', 'LineWidth', 1.1);
    yline(6, 'k:', 'LineWidth', 1.0);
    yline(mc.bounds_6(1), 'r--', 'LineWidth', 1.0);
    yline(mc.bounds_6(2), 'r--', 'LineWidth', 1.0);
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 10);
    ylabel('ANEES (6 est.)', 'Interpreter', 'latex', 'FontSize', 11);
    legend('ANEES', 'Teorico ($n=6$)', 'Banda $\chi^2$ 95\%', 'Location', 'northeast', 'Interpreter', 'latex');
    xlim([0, Tf]); ylim([0, 14]); grid on; grid minor;
    set(gca, 'XTickLabel', []);

    % Subplot 2: ANEES posicion 3D
    subplot(3, 1, 2); hold on;
    plot(mc.t, mc.anees_pos, 'b', 'LineWidth', 1.1);
    yline(3, 'k:', 'LineWidth', 1.0);
    yline(mc.bounds_pos(1), 'r--', 'LineWidth', 1.0);
    yline(mc.bounds_pos(2), 'r--', 'LineWidth', 1.0);
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 10);
    ylabel('ANEES (Pos. 3D)', 'Interpreter', 'latex', 'FontSize', 11);
    legend('ANEES pos', 'Teorico ($n=3$)', 'Banda $\chi^2$ 95\%', 'Location', 'northeast', 'Interpreter', 'latex');
    xlim([0, Tf]); ylim([0, 8]); grid on; grid minor;
    set(gca, 'XTickLabel', []);

    % Subplot 3: ANIS normalizado
    subplot(3, 1, 3); hold on;
    plot(mc.t, mc.anis_norm, 'Color', '#008000', 'LineWidth', 1.1);
    yline(1, 'k:', 'LineWidth', 1.0);
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 10);
    ylabel('ANIS / $N_{\mathrm{sat}}$', 'Interpreter', 'latex', 'FontSize', 11);
    xlabel('Tiempo, $t$ [s]', 'Interpreter', 'latex', 'FontSize', 11);
    legend('ANIS norm.', 'Teorico ($=1$)', 'Location', 'northeast', 'Interpreter', 'latex');
    xlim([0, Tf]); ylim([0, 2.5]); grid on; grid minor;
end