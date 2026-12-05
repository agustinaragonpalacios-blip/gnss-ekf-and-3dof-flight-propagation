function dx = rocket_ode_3dof(t, x, w_enu, cfg, g0, R_earth)
% ROCKET_ODE_3DOF Ecuaciones de movimiento 3-DoF de masa puntual variable en ENU.
    u = max(x(3), 0);
    v = x(4:6);
    m = max(x(7), cfg.rocket.m_dry);

    % 1. Gravedad en ENU
    g_u = -g0 * (R_earth / (R_earth + u))^2;
    F_g = [0; 0; m * g_u];

    % 2. Aerodinamica
    [rho, a_sound] = isa_atmosphere(u);
    v_rel     = v - w_enu;
    v_rel_mag = norm(v_rel);
    Cd        = drag_coeff_mach(v_rel_mag / a_sound);

    if v_rel_mag > 1e-6
        F_d = -0.5 * rho * v_rel_mag * Cd * cfg.rocket.A_ref * v_rel;
    else
        F_d = zeros(3, 1);
    end

    % 3. Empuje y guiado (vertical -> pitch-over -> gravity turn)
    if (t <= cfg.rocket.t_abort) && (m > cfg.rocket.m_dry)
        T_mag = cfg.rocket.T_nom;
        mdot  = -T_mag / (g0 * cfg.rocket.Isp);

        az = deg2rad(cfg.launch.azimuth_deg);
        horiz_dir = [sin(az); cos(az); 0];

        if t < cfg.guidance.t_pitch_start
            u_T = [0; 0; 1];
        elseif t < cfg.guidance.t_pitch_end
            frac  = (t - cfg.guidance.t_pitch_start) / ...
                    (cfg.guidance.t_pitch_end - cfg.guidance.t_pitch_start);
            theta = deg2rad(cfg.guidance.pitch_kick_deg) * frac;
            u_T   = sin(theta) * horiz_dir + cos(theta) * [0; 0; 1];
        elseif v_rel_mag > 10.0
            u_T = v_rel / v_rel_mag;
        else
            u_T = [0; 0; 1];
        end
        F_T = T_mag * u_T;
    else
        F_T  = zeros(3, 1);
        mdot = 0;
    end

    a = (F_T + F_d + F_g) / m;
    if u <= 0 && a(3) < 0 && t < 1.0
        a = zeros(3, 1);
    end

    dx = [v; a; mdot];
end