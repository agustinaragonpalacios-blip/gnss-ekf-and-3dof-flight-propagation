function sim = propagate_3dof_enu(fs_cfg, seed)
% PROPAGATE_3DOF_ENU 3-DoF atmospheric rocket propagator in local ENU frame
% with variable mass, ISA atmosphere, Mach-dependent drag, Gauss-Markov wind
% turbulence (utils/gauss_markov_fn), real-time IIP monitoring, and AFTS logic.

    if nargin >= 2 && ~isempty(seed)
        rng(seed);
    end

    cfg     = apply_default_cfg(fs_cfg);
    dt      = cfg.dt;
    n_max   = ceil(cfg.t_max / dt) + 1;
    g0      = 9.80665;
    R_earth = cfg.R_earth;

    % Nominal corridor frame (Downrange / Crossrange unit vectors in EN)
    az_nom = deg2rad(cfg.launch.azimuth_deg);
    u_cr   = [cos(az_nom); -sin(az_nom)]; % Positive = right of nominal azimuth (+East for az=350)

    % State vector: [e; n; u; ve; vn; vu; m]
    x      = [0; 0; 0; 0; 0; 0; cfg.rocket.m0];
    y_wind = zeros(3, 1);

    save_hist = cfg.save_history;
    if save_hist
        t_arr    = zeros(1, n_max);
        x_arr    = zeros(7, n_max);
        q_arr    = zeros(1, n_max);
        mach_arr = zeros(1, n_max);
        w_arr    = zeros(3, n_max);
        x_arr(:, 1) = x;
    end

    % Online IIP tracking storage
    track_iip = cfg.fts.track_iip || cfg.fts.enable_afts;
    iip_stride = max(1, round(cfg.fts.iip_check_dt / dt));
    if track_iip
        n_iip_max = ceil(n_max / iip_stride) + 2;
        iip_t_arr = zeros(1, n_iip_max);
        iip_atm_a = zeros(2, n_iip_max);
        iip_vac_a = zeros(2, n_iip_max);
        iip_idx   = 0;
    end

    t            = 0;
    k            = 1;
    impacted     = false;
    r_impact     = [NaN; NaN; 0];
    v_impact     = [NaN; NaN; NaN];
    t_impact     = NaN;
    max_alt      = 0;
    max_q        = 0;
    fts_detected = false;
    t_fts_detect = NaN;
    t_fts_cutoff = cfg.rocket.t_abort;

    while k < n_max
        is_terminated = (t >= t_fts_cutoff);

        % 1. Mean wind profile (scaled) + Gauss-Markov gusts in ENU
        w_mean = wind_profile_enu(max(x(3), 0), cfg.wind) * cfg.disp.wind_scale;
        [~, w_enu, y_wind] = gauss_markov_fn(zeros(3, 1), y_wind, w_mean, ...
                                             cfg.wind.sigma, cfg.wind.tau, dt);

        % 2. Real-time IIP evaluation & Autonomous FTS (AFTS) decision logic
        is_powered = (~is_terminated) && (x(7) > cfg.rocket.m_dry);
        if track_iip && is_powered && (mod(k - 1, iip_stride) == 0) && (t >= 2.0)
            [iip_atm, iip_vac] = compute_iip_3dof(x, cfg, g0, R_earth);
            iip_idx = iip_idx + 1;
            iip_t_arr(iip_idx)   = t;
            iip_atm_a(:, iip_idx) = iip_atm;
            iip_vac_a(:, iip_idx) = iip_vac;

            if cfg.fts.enable_afts && (~fts_detected) && (t >= cfg.fts.t_arm)
                cr_iip = dot(iip_atm, u_cr);
                if abs(cr_iip) >= cfg.fts.cr_fsl
                    fts_detected = true;
                    t_fts_detect = t;
                    t_fts_cutoff = min(t_fts_cutoff, t + cfg.fts.delay_s);
                end
            end
        end

        % 3. RK4 integration step (wind held constant across dt)
        k1 = rocket_ode_3dof(t,          x,            w_enu, cfg, g0, R_earth, is_terminated);
        k2 = rocket_ode_3dof(t + 0.5*dt, x + 0.5*dt*k1, w_enu, cfg, g0, R_earth, is_terminated);
        k3 = rocket_ode_3dof(t + 0.5*dt, x + 0.5*dt*k2, w_enu, cfg, g0, R_earth, is_terminated);
        k4 = rocket_ode_3dof(t + dt,     x + dt*k3,     w_enu, cfg, g0, R_earth, is_terminated);

        x_next = x + (dt / 6) * (k1 + 2*k2 + 2*k3 + k4);
        t_next = t + dt;

        if x_next(7) < cfg.rocket.m_dry
            x_next(7) = cfg.rocket.m_dry;
        end

        % Aerodynamic telemetry
        [rho, a_sound] = isa_atmosphere(max(x_next(3), 0));
        v_rel = x_next(4:6) - w_enu;
        v_mag = norm(v_rel);
        q_dyn = 0.5 * rho * v_mag^2;
        mach  = v_mag / a_sound;

        if x_next(3) > max_alt, max_alt = x_next(3); end
        if q_dyn > max_q,       max_q   = q_dyn;     end

        % 4. Ground / sea impact detection (u <= 0 after liftoff)
        if t_next > 2.0 && x_next(3) <= 0
            frac     = x(3) / (x(3) - x_next(3));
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

    % Pack outputs
    sim.impacted     = impacted;
    sim.t_impact     = t_impact;
    sim.r_impact     = r_impact;
    sim.v_impact     = v_impact;
    sim.max_alt      = max_alt;
    sim.max_q        = max_q;
    sim.fts_detected = fts_detected;
    sim.t_fts_detect = t_fts_detect;
    sim.t_fts_cutoff = t_fts_cutoff;

    if track_iip && iip_idx > 0
        sim.iip_t   = iip_t_arr(1:iip_idx);
        sim.iip_atm = iip_atm_a(:, 1:iip_idx);
        sim.iip_vac = iip_vac_a(:, 1:iip_idx);
    else
        sim.iip_t = []; sim.iip_atm = []; sim.iip_vac = [];
    end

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

function cfg = apply_default_cfg(cfg)
    if ~isfield(cfg.guidance, 'mode'),            cfg.guidance.mode = 'inertial'; end

    if ~isfield(cfg, 'disp'),                     cfg.disp = struct(); end
    if ~isfield(cfg.disp, 'T_scale'),             cfg.disp.T_scale = 1.0; end
    if ~isfield(cfg.disp, 'Isp_scale'),           cfg.disp.Isp_scale = 1.0; end
    if ~isfield(cfg.disp, 'Cd_scale'),            cfg.disp.Cd_scale = 1.0; end
    if ~isfield(cfg.disp, 'pitch_bias_deg'),      cfg.disp.pitch_bias_deg = 0.0; end
    if ~isfield(cfg.disp, 'az_bias_deg'),         cfg.disp.az_bias_deg = 0.0; end
    if ~isfield(cfg.disp, 'wind_scale'),          cfg.disp.wind_scale = 1.0; end

    if ~isfield(cfg, 'fault'),                    cfg.fault = struct(); end
    if ~isfield(cfg.fault, 'type'),               cfg.fault.type = 'none'; end
    if ~isfield(cfg.fault, 't_start'),            cfg.fault.t_start = inf; end
    if ~isfield(cfg.fault, 'thrust_factor'),      cfg.fault.thrust_factor = 1.0; end
    if ~isfield(cfg.fault, 'tvc_deflection_deg'), cfg.fault.tvc_deflection_deg = 0.0; end

    if ~isfield(cfg, 'fts'),                      cfg.fts = struct(); end
    if ~isfield(cfg.fts, 'enable_afts'),          cfg.fts.enable_afts = false; end
    if ~isfield(cfg.fts, 'track_iip'),            cfg.fts.track_iip = false; end
    if ~isfield(cfg.fts, 'iip_check_dt'),         cfg.fts.iip_check_dt = 0.5; end
    if ~isfield(cfg.fts, 't_arm'),                cfg.fts.t_arm = 5.0; end
    if ~isfield(cfg.fts, 'cr_fsl'),               cfg.fts.cr_fsl = inf; end
    if ~isfield(cfg.fts, 'delay_s'),              cfg.fts.delay_s = 0.5; end
    if ~isfield(cfg.fts, 'breakup_cd_mult'),      cfg.fts.breakup_cd_mult = 1.0; end
    if ~isfield(cfg.fts, 'iip_cd_mult'),          cfg.fts.iip_cd_mult = cfg.fts.breakup_cd_mult; end
end