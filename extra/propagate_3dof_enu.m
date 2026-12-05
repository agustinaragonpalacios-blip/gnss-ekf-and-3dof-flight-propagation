function sim = propagate_3dof_enu(fs_cfg, seed)
% PROPAGATE_3DOF_ENU Propagador atmosferico 3-DoF en ENU para lanzador orbital
% con empuje, gravedad variable, atmosfera ISA, arrastre Cd(M), viento
% estocastico Gauss-Markov (reutilizando utils/gauss_markov_fn) y aborto FTS.

    if nargin >= 2 && ~isempty(seed)
        rng(seed);
    end

    dt      = fs_cfg.dt;
    n_max   = ceil(fs_cfg.t_max / dt) + 1;
    g0      = 9.80665;
    R_earth = fs_cfg.R_earth;

    % Vector de estado: [e; n; u; ve; vn; vu; m]
    x = [0; 0; 0; 0; 0; 0; fs_cfg.rocket.m0];

    % Estado inicial de rafaga Gauss-Markov [we; wn; wu]
    y_wind = zeros(3, 1);

    % Preasignacion (opcional guardar historia completa para ahorrar RAM en MC)
    save_hist = fs_cfg.save_history;
    if save_hist
        t_arr    = zeros(1, n_max);
        x_arr    = zeros(7, n_max);
        q_arr    = zeros(1, n_max);
        mach_arr = zeros(1, n_max);
        w_arr    = zeros(3, n_max);
        x_arr(:, 1) = x;
    end

    t = 0;
    k = 1;
    impacted = false;
    r_impact = [NaN; NaN; 0];
    v_impact = [NaN; NaN; NaN];
    t_impact = NaN;
    max_alt  = 0;
    max_q    = 0;

    while k < n_max
        % 1. Perfil de viento medio + rafaga Gauss-Markov en ENU
        w_mean = wind_profile_enu(x(3), fs_cfg.wind);
        [~, w_enu, y_wind] = gauss_markov_fn(zeros(3,1), y_wind, w_mean, ...
                                             fs_cfg.wind.sigma, fs_cfg.wind.tau, dt);

        % 2. Paso de integracion RK4 (viento congelado durante el paso dt)
        k1 = rocket_ode_3dof(t,          x,            w_enu, fs_cfg, g0, R_earth);
        k2 = rocket_ode_3dof(t + 0.5*dt, x + 0.5*dt*k1, w_enu, fs_cfg, g0, R_earth);
        k3 = rocket_ode_3dof(t + 0.5*dt, x + 0.5*dt*k2, w_enu, fs_cfg, g0, R_earth);
        k4 = rocket_ode_3dof(t + dt,     x + dt*k3,     w_enu, fs_cfg, g0, R_earth);

        x_next = x + (dt / 6) * (k1 + 2*k2 + 2*k3 + k4);
        t_next = t + dt;

        % Evitar masa por debajo de masa seca
        if x_next(7) < fs_cfg.rocket.m_dry
            x_next(7) = fs_cfg.rocket.m_dry;
        end

        % Telemetria aerodinamica en el punto actual
        [rho, a_sound] = isa_atmosphere(max(x_next(3), 0));
        v_rel = x_next(4:6) - w_enu;
        v_mag = norm(v_rel);
        q_dyn = 0.5 * rho * v_mag^2;
        mach  = v_mag / a_sound;

        if x_next(3) > max_alt, max_alt = x_next(3); end
        if q_dyn > max_q,       max_q   = q_dyn;     end

        % 3. Deteccion de impacto contra el suelo/mar (u <= 0 tras despegue)
        if t_next > 2.0 && x_next(3) <= 0
            frac     = x(3) / (x(3) - x_next(3)); % Interpolacion lineal exacta
            x_imp    = x + frac * (x_next - x);
            t_impact = t + frac * dt;
            r_impact = [x_imp(1); x_imp(2); 0];
            v_impact = x_imp(4:6);
            impacted = true;

            if save_hist
                k = k + 1;
                t_arr(k)    = t_impact;
                x_arr(:, k) = x_imp;
                q_arr(k)    = q_dyn;
                mach_arr(k) = mach;
                w_arr(:, k) = w_enu;
            end
            break;
        end

        x = x_next;
        t = t_next;
        k = k + 1;

        if save_hist
            t_arr(k)    = t;
            x_arr(:, k) = x;
            q_arr(k)    = q_dyn;
            mach_arr(k) = mach;
            w_arr(:, k) = w_enu;
        end
    end

    % Empaquetado de resultados
    sim.impacted = impacted;
    sim.t_impact = t_impact;
    sim.r_impact = r_impact;
    sim.v_impact = v_impact;
    sim.max_alt  = max_alt;
    sim.max_q    = max_q;

    if save_hist
        sim.t    = t_arr(1:k);
        sim.r    = x_arr(1:3, 1:k);
        sim.v    = x_arr(4:6, 1:k);
        sim.m    = x_arr(7, 1:k);
        sim.q    = q_arr(1:k);
        sim.mach = mach_arr(1:k);
        sim.w    = w_arr(:, 1:k);
    end
end