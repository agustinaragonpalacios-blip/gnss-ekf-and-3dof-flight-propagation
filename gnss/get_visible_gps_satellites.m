function r_vis = get_visible_gps_satellites(t, r_u, cfg)
    omega_s = 2*pi / cfg.gps.T_orb;
    inc     = deg2rad(cfg.gps.inc_deg);
    n_pl    = cfg.gps.n_planes;
    n_pp    = cfg.gps.n_per_plane;

    r_sat = zeros(n_pl * n_pp, 3);
    for p = 1:n_pl
        RAAN = (p - 1) * 2*pi / n_pl;
        for s = 1:n_pp
            idx = (p - 1)*n_pp + s;
            M   = (s - 1) * 2*pi/n_pp + (p - 1)*pi/n_pl + omega_s * t;
            xo  = cfg.gps.R_orb * cos(M);
            yo  = cfg.gps.R_orb * sin(M);

            r_sat(idx, 1) = cos(RAAN)*xo - sin(RAAN)*cos(inc)*yo;
            r_sat(idx, 2) = sin(RAAN)*xo + cos(RAAN)*cos(inc)*yo;
            r_sat(idx, 3) =                sin(inc)*yo;
        end
    end

    % Rotacion opcional ECI -> ECEF
    if cfg.gps.apply_eci2ecef
        theta = cfg.omega_e * t;
        Rz = [ cos(theta), sin(theta), 0;
              -sin(theta), cos(theta), 0;
               0,          0,          1];
        r_sat = (Rz * r_sat')';
    end

    % Filtrado vectorizado por angulo de elevacion
    u_hat   = r_u / norm(r_u);
    los     = r_sat' - r_u;                     % [3 x N_total]
    los_hat = los ./ vecnorm(los, 2, 1);
    elev    = asin(u_hat' * los_hat);
    r_vis   = r_sat(elev >= deg2rad(cfg.gps.elev_min_deg), :);
end