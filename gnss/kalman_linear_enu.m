function hist = kalman_linear_enu(cfg)
% KALMAN_LINEAR_ENU Simula trayectoria lineal con perturbacion Gauss-Markov
% en ENU y estima posicion, velocidad y sesgo de reloj mediante EKF en ECEF.

    rng(cfg.seed);

    order   = 7;
    pos_idx = [1, 3, 5];
    vel_idx = [2, 4, 6];
    I_n     = eye(order);

    % Matriz de transicion de estados
    PHI = eye(order);
    PHI(1,2) = cfg.Ts;
    PHI(3,4) = cfg.Ts;
    PHI(5,6) = cfg.Ts;

    % Matriz de ruido de proceso Q (ENU -> ECEF)
    q_v_enu    = cfg.gm.sigma.^2 .* (1 - exp(-2 * cfg.Ts ./ cfg.gm.tau));
    C_enu2ecef = rot_enu2ecef(cfg.coord_ref(1), cfg.coord_ref(2));
    Q_vel_ecef = C_enu2ecef * diag(q_v_enu) * C_enu2ecef';

    Q = zeros(order);
    Q(pos_idx, pos_idx) = Q_vel_ecef * cfg.Ts^2;
    Q(vel_idx, vel_idx) = Q_vel_ecef;
    Q(pos_idx, vel_idx) = Q_vel_ecef * cfg.Ts;
    Q(vel_idx, pos_idx) = Q_vel_ecef * cfg.Ts;
    Q(7, 7)             = cfg.kf.sigma_bias^2;

    % Inicializacion de estados real y estimado
    r_enu = cfg.r0_enu;
    y_gm  = zeros(3, 1);

    [rh0, vh0] = enu2ecef_fn(r_enu, cfg.v_nom_enu + y_gm, cfg.coord_ref, cfg.R_earth);
    state0_nom = [rh0(1); vh0(1); rh0(2); vh0(2); rh0(3); vh0(3); 0];
    stateh     = state0_nom + cfg.kf.init_err;
    P          = diag(cfg.kf.P0_diag);

    % Preasignacion de historicos
    n_steps_kf      = floor(cfg.Tf / cfg.Ts) + 1;
    hist.t          = zeros(1, n_steps_kf);
    hist.state_enu  = zeros(order, n_steps_kf);
    hist.stateh_enu = zeros(order, n_steps_kf);
    hist.err_enu    = zeros(order, n_steps_kf);
    hist.sigma_enu  = zeros(order, n_steps_kf);
    hist.n_sat      = zeros(1, n_steps_kf);
    hist.nees_6   = zeros(1, n_steps_kf);
    hist.nees_pos = zeros(1, n_steps_kf);
    hist.nis_norm = nan(1, n_steps_kf);

    % Bucle temporal
    n_phys_steps = round(cfg.Tf / cfg.h);
    steps_per_kf = round(cfg.Ts / cfg.h);
    count = 0;

    for step = 1:n_phys_steps
        t = step * cfg.h;

        [r_enu, v_enu, y_gm] = gauss_markov_fn(r_enu, y_gm, cfg.v_nom_enu, ...
                                               cfg.gm.sigma, cfg.gm.tau, cfg.h);

       if mod(step, steps_per_kf) == 0
            [r_ecef, v_ecef] = enu2ecef_fn(r_enu, v_enu, cfg.coord_ref, cfg.R_earth);

            % Prediccion
            stateb = PHI * stateh;
            M      = PHI * P * PHI' + Q;

            % Satelites visibles
            r_vis = get_visible_gps_satellites(t, r_ecef, cfg);
            N_sat = size(r_vis, 1);

            nis_norm = NaN;
            if N_sat < 4
                stateh = stateb;
                P      = M;
            else
                rb    = stateb(pos_idx);
                biasb = stateb(7);

                d_mat  = r_vis' - rb;
                dist_b = vecnorm(d_mat, 2, 1)';
                rhob   = dist_b + biasb;

                H = zeros(N_sat, order);
                H(:, pos_idx) = -(d_mat' ./ dist_b);
                H(:, 7)       = 1;

                dist_real = vecnorm(r_vis' - r_ecef, 2, 1)';
                rho       = dist_real + cfg.kf.bias_m + cfg.kf.sig_rho * randn(N_sat, 1);
                R         = (cfg.kf.sig_rho^2) * eye(N_sat);

                % Actualizacion (forma de Joseph)
                inn    = rho - rhob;
                S_inn  = H * M * H' + R;
                K      = (M * H') / S_inn;
                stateh = stateb + K * inn;

                I_KH = I_n - K * H;
                P    = I_KH * M * I_KH' + K * R * K';
                P    = 0.5 * (P + P');

                % NIS normalizado por el numero de medidas (valor teorico = 1)
                nis_norm = (inn' * (S_inn \ inn)) / N_sat;
            end

            % Calculo exacto de NEES (6 estados cinematicos y 3D posicion)
            state_ecef = [r_ecef(1); v_ecef(1); r_ecef(2); v_ecef(2); r_ecef(3); v_ecef(3); cfg.kf.bias_m];
            e_ecef     = state_ecef - stateh;
            e_kin      = e_ecef(1:6);
            e_pos      = e_ecef(pos_idx);

            nees_6   = e_kin' * (P(1:6, 1:6) \ e_kin);
            nees_pos = e_pos' * (P(pos_idx, pos_idx) \ e_pos);

            % Proyeccion a ENU
            [rh_enu, vh_enu] = ecef2enu_fn(stateh(pos_idx), stateh(vel_idx), ...
                                           cfg.coord_ref, cfg.R_earth);

            state_enu  = [r_enu(1);  v_enu(1);  r_enu(2);  v_enu(2);  r_enu(3);  v_enu(3);  cfg.kf.bias_m];
            stateh_enu = [rh_enu(1); vh_enu(1); rh_enu(2); vh_enu(2); rh_enu(3); vh_enu(3); stateh(7)];
            Pdiag_enu  = ecef2enu_cov_fn(P, cfg.coord_ref);

            count = count + 1;
            hist.t(count)            = t;
            hist.state_enu(:, count)  = state_enu;
            hist.stateh_enu(:, count) = stateh_enu;
            hist.err_enu(:, count)    = state_enu - stateh_enu;
            hist.sigma_enu(:, count)  = sqrt(Pdiag_enu);
            hist.n_sat(count)         = N_sat;
            hist.nees_6(count)        = nees_6;
            hist.nees_pos(count)      = nees_pos;
            hist.nis_norm(count)      = nis_norm;
        end
    end

    % Recorte exacto
    hist.t          = hist.t(1:count);
    hist.state_enu  = hist.state_enu(:, 1:count);
    hist.stateh_enu = hist.stateh_enu(:, 1:count);
    hist.err_enu    = hist.err_enu(:, 1:count);
    hist.sigma_enu  = hist.sigma_enu(:, 1:count);
    hist.n_sat      = hist.n_sat(1:count);
    hist.nees_6   = hist.nees_6(1:count);
    hist.nees_pos = hist.nees_pos(1:count);
    hist.nis_norm = hist.nis_norm(1:count);
end