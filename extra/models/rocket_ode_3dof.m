function dx = rocket_ode_3dof(t, x, w_enu, cfg, g0, R_earth, is_terminated)
% ROCKET_ODE_3DOF 3-DoF variable-mass point-mass EOM in local ENU frame.
%   Supports parametric dispersions (T, Isp, Cd, pitch/az bias), off-nominal
%   failure modes ('thrust_loss', 'tvc_hardover'), and post-FTS breakup drag.

    if nargin < 7
        is_terminated = false;
    end

    u = max(x(3), 0);
    v = x(4:6);
    m = max(x(7), cfg.rocket.m_dry);

    % 1. Altitude-dependent gravity in ENU
    g_u = -g0 * (R_earth / (R_earth + u))^2;
    F_g = [0; 0; m * g_u];

    % 2. Aerodynamics (ISA + Mach-dependent Cd + dispersion + FTS breakup)
    [rho, a_sound] = isa_atmosphere(u);
    v_rel     = v - w_enu;
    v_rel_mag = norm(v_rel);
    Cd        = drag_coeff_mach(v_rel_mag / a_sound) * cfg.disp.Cd_scale;

    if is_terminated
        Cd = Cd * cfg.fts.breakup_cd_mult;
    end

    if v_rel_mag > 1e-6
        F_d = -0.5 * rho * v_rel_mag * Cd * cfg.rocket.A_ref * v_rel;
    else
        F_d = zeros(3, 1);
    end

    % 3. Propulsion, Guidance & Off-Nominal Fault Injection
    if (~is_terminated) && (t <= cfg.rocket.t_abort) && (m > cfg.rocket.m_dry)
        T_mag = cfg.rocket.T_nom * cfg.disp.T_scale;
        Isp   = cfg.rocket.Isp   * cfg.disp.Isp_scale;

        % Apply partial thrust loss fault if active
        if strcmp(cfg.fault.type, 'thrust_loss') && (t >= cfg.fault.t_start)
            T_mag = T_mag * cfg.fault.thrust_factor;
        end
        mdot = -T_mag / (g0 * Isp);

        az = deg2rad(cfg.launch.azimuth_deg + cfg.disp.az_bias_deg);
        horiz_dir = [sin(az); cos(az); 0];

        if t < cfg.guidance.t_pitch_start
            u_T = [0; 0; 1];
        elseif t < cfg.guidance.t_pitch_end
            frac  = (t - cfg.guidance.t_pitch_start) / ...
                    (cfg.guidance.t_pitch_end - cfg.guidance.t_pitch_start);
            theta = deg2rad(cfg.guidance.pitch_kick_deg + cfg.disp.pitch_bias_deg) * frac;
            u_T   = sin(theta) * horiz_dir + cos(theta) * [0; 0; 1];
        else
            if strcmp(cfg.guidance.mode, 'wind_relative') && (v_rel_mag > 10.0)
                u_T = v_rel / v_rel_mag;
            elseif norm(v) > 10.0
                u_T = v / norm(v); % Active TVC inertial gravity turn
            else
                u_T = [0; 0; 1];
            end
        end

        % Apply TVC hardover fault (rotates thrust vector toward +East around North axis)
        if strcmp(cfg.fault.type, 'tvc_hardover') && (t >= cfg.fault.t_start)
            d_rad = deg2rad(cfg.fault.tvc_deflection_deg);
            Ry = [ cos(d_rad), 0, sin(d_rad);
                   0,          1, 0;
                  -sin(d_rad), 0, cos(d_rad)];
            u_T = Ry * u_T;
            u_T = u_T / norm(u_T);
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