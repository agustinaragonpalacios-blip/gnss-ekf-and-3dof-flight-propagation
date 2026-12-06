function [iip_atm, iip_vac] = compute_iip_3dof(x_state, cfg, g0, R_earth)
% COMPUTE_IIP_3DOF Computes Instantaneous Impact Point (IIP) [East; North] [m]
% from current state x_state = [e; n; u; ve; vn; vu; m] assuming instant
% thrust cutoff:
%   iip_vac : Analytical flat-Earth vacuum ballistic IIP (no drag/wind)
%   iip_atm : Numerical 3-DoF atmospheric ballistic IIP (ISA drag + mean wind)

    r0 = x_state(1:3);
    v0 = x_state(4:6);
    m0 = max(x_state(7), cfg.rocket.m_dry);
    u0 = max(r0(3), 0);

    % 1. Analytical Vacuum IIP
    g_loc = g0 * (R_earth / (R_earth + u0))^2;
    t_vac = (v0(3) + sqrt(max(v0(3)^2 + 2 * g_loc * u0, 0))) / g_loc;
    iip_vac = [r0(1) + v0(1) * t_vac;
               r0(2) + v0(2) * t_vac];

    % 2. Atmospheric 3-DoF Ballistic IIP (fast RK4 with coarse step)
    if u0 <= 1.0 && v0(3) <= 0
        iip_atm = r0(1:2);
        return;
    end

    dt_iip    = 1.0; % Coarse step for fast online safety evaluation [s]
    max_steps = 600;
    s         = [r0; v0];
    cd_mult   = cfg.disp.Cd_scale * cfg.fts.iip_cd_mult;

    for step = 1:max_steps
        k1 = ballistic_ode(s,                m0, cfg, g0, R_earth, cd_mult);
        k2 = ballistic_ode(s + 0.5*dt_iip*k1, m0, cfg, g0, R_earth, cd_mult);
        k3 = ballistic_ode(s + 0.5*dt_iip*k2, m0, cfg, g0, R_earth, cd_mult);
        k4 = ballistic_ode(s + dt_iip*k3,     m0, cfg, g0, R_earth, cd_mult);

        s_next = s + (dt_iip / 6) * (k1 + 2*k2 + 2*k3 + k4);

        if s_next(3) <= 0
            frac    = s(3) / max(s(3) - s_next(3), 1e-9);
            s_imp   = s + frac * (s_next - s);
            iip_atm = s_imp(1:2);
            return;
        end
        s = s_next;
    end

    iip_atm = s(1:2);
end

function ds = ballistic_ode(s, m, cfg, g0, R_earth, cd_mult)
    u = max(s(3), 0);
    v = s(4:6);

    g_u = -g0 * (R_earth / (R_earth + u))^2;
    F_g = [0; 0; m * g_u];

    [rho, a_sound] = isa_atmosphere(u);
    w_mean    = wind_profile_enu(u, cfg.wind) * cfg.disp.wind_scale;
    v_rel     = v - w_mean;
    v_rel_mag = norm(v_rel);
    Cd        = drag_coeff_mach(v_rel_mag / a_sound) * cd_mult;

    if v_rel_mag > 1e-6
        F_d = -0.5 * rho * v_rel_mag * Cd * cfg.rocket.A_ref * v_rel;
    else
        F_d = zeros(3, 1);
    end

    ds = [v; (F_d + F_g) / m];
end