function plot_kf_results(hist, Tf)
    % Figura 1: Trayectoria 3D en ENU
    figure('Name', 'Trayectoria 3D ENU');
    plot3(hist.state_enu(1,:),  hist.state_enu(3,:),  hist.state_enu(5,:),  'b', 'LineWidth', 0.9); hold on;
    plot3(hist.stateh_enu(1,:), hist.stateh_enu(3,:), hist.stateh_enu(5,:), 'Color', '#008000', 'LineWidth', 0.9);
    set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 10);
    legend('Real', 'Estimada', 'Location', 'northeast', 'Interpreter', 'latex');
    xlabel('Este, $e$ [m]',   'Interpreter', 'latex', 'FontSize', 12);
    ylabel('Norte, $n$ [m]',  'Interpreter', 'latex', 'FontSize', 12);
    zlabel('Arriba, $u$ [m]', 'Interpreter', 'latex', 'FontSize', 12);
    title('Trayectoria lineal (ENU)', 'Interpreter', 'latex', 'FontSize', 12);
    grid on; grid minor;

    % Figura 2: Velocidades
    vel_idx  = [2, 4, 6];
    vel_ylbl = {'Vel. Este, $v_e$ [m/s]', 'Vel. Norte, $v_n$ [m/s]', 'Vel. Arriba, $v_u$ [m/s]'};
    vel_leg  = {'$\dot{e}$', '$\dot{n}$', '$\dot{u}$'};
    vel_legh = {'$\hat{\dot{e}}$', '$\hat{\dot{n}}$', '$\hat{\dot{u}}$'};

    figure('Name', 'Velocidades ENU');
    for k = 1:3
        subplot(3,1,k);
        plot(hist.t, hist.state_enu(vel_idx(k),:),  'b', 'LineWidth', 0.8); hold on;
        plot(hist.t, hist.stateh_enu(vel_idx(k),:), 'Color', '#008000', 'LineWidth', 0.8);
        set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 10);
        legend(['Real ', vel_leg{k}], ['Estimada ', vel_legh{k}], 'Location', 'southeast', 'Interpreter', 'latex');
        ylabel(vel_ylbl{k}, 'Interpreter', 'latex', 'FontSize', 11);
        xlim([0, Tf]); grid on; grid minor;
        if k == 3, xlabel('Tiempo, $t$ [s]', 'Interpreter', 'latex', 'FontSize', 12);
        else, set(gca, 'XTickLabel', []); end
    end

    % Figura 3: Error de posicion +/- 1 sigma
    pos_idx  = [1, 3, 5];
    pos_ylbl = {'Error Este, $\epsilon_e$ [m]', 'Error Norte, $\epsilon_n$ [m]', 'Error Arriba, $\epsilon_u$ [m]'};

    figure('Name', 'Error de Posicion ENU');
    for k = 1:3
        subplot(3,1,k);
        plot(hist.t,  hist.err_enu(pos_idx(k),:),   'b',   'LineWidth', 0.8); hold on;
        plot(hist.t,  hist.sigma_enu(pos_idx(k),:), 'g--', 'LineWidth', 0.8);
        plot(hist.t, -hist.sigma_enu(pos_idx(k),:), 'r--', 'LineWidth', 0.8);
        set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 10);
        legend('Error', '$+1\sigma$', '$-1\sigma$', 'Location', 'northeast', 'Interpreter', 'latex');
        ylabel(pos_ylbl{k}, 'Interpreter', 'latex', 'FontSize', 11);
        xlim([0, Tf]); grid on; grid minor;
        if k == 3, xlabel('Tiempo, $t$ [s]', 'Interpreter', 'latex', 'FontSize', 12);
        else, set(gca, 'XTickLabel', []); end
    end

    % Figura 4: Error de velocidad +/- 1 sigma
    vel_elbl = {'Error vel. Este, $\epsilon_{v,e}$ [m/s]', 'Error vel. Norte, $\epsilon_{v,n}$ [m/s]', 'Error vel. Arriba, $\epsilon_{v,u}$ [m/s]'};

    figure('Name', 'Error de Velocidad ENU');
    for k = 1:3
        subplot(3,1,k);
        plot(hist.t,  hist.err_enu(vel_idx(k),:),   'b',   'LineWidth', 0.8); hold on;
        plot(hist.t,  hist.sigma_enu(vel_idx(k),:), 'g--', 'LineWidth', 0.8);
        plot(hist.t, -hist.sigma_enu(vel_idx(k),:), 'r--', 'LineWidth', 0.8);
        set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 10);
        legend('Error', '$+1\sigma$', '$-1\sigma$', 'Location', 'northeast', 'Interpreter', 'latex');
        ylabel(vel_elbl{k}, 'Interpreter', 'latex', 'FontSize', 11);
        xlim([0, Tf]); grid on; grid minor;
        if k == 3, xlabel('Tiempo, $t$ [s]', 'Interpreter', 'latex', 'FontSize', 12);
        else, set(gca, 'XTickLabel', []); end
    end
end