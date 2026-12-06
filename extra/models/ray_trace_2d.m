function ray = ray_trace_2d(z0, theta0_rad, atm_fn, cfg_ray)
% RAY_TRACE_2D Traces a 2D acoustic ray in a stratified moving atmosphere
% using exact Hamilton / geometric-acoustics ODEs integrated via RK4:
%   dx/dt     = c(z)*cos(theta) + w(z)
%   dz/dt     = c(z)*sin(theta)
%   dtheta/dt = -cos(theta) * (dc/dz + cos(theta)*dw/dz)
%
% Inputs:
%   z0         : Source altitude [m]
%   theta0_rad : Initial wave-normal elevation angle [rad] (> 0 upward)
%   atm_fn     : Function handle [c, w] = atm_fn(z) returning sound speed c(z)
%                and along-track horizontal wind component w(z) [m/s]
%   cfg_ray    : Struct with fields dt, t_max, x_max, z_max

    dt    = cfg_ray.dt;
    n_max = ceil(cfg_ray.t_max / dt) + 1;

    s = [0.0; z0; theta0_rad]; % State: [x; z; theta]

    x_arr  = zeros(1, n_max);
    z_arr  = zeros(1, n_max);
    th_arr = zeros(1, n_max);
    t_arr  = zeros(1, n_max);

    x_arr(1)  = s(1);
    z_arr(1)  = s(2);
    th_arr(1) = s(3);

    % Exact conserved Snell invariant in a stratified moving medium:
    %   p_x = cos(theta) / (c(z) + w(z)*cos(theta)) = const
    [c0, w0] = atm_fn(z0);
    snell_0  = cos(theta0_rad) / (c0 + w0 * cos(theta0_rad));
    max_snell_err = 0.0;

    hit_ground = false;
    x_impact   = NaN;
    t_impact   = NaN;
    th_impact  = NaN;
    path_len   = 0.0;

    t = 0.0;
    k = 1;

    while k < n_max
        k1 = ray_ode(s,               atm_fn);
        k2 = ray_ode(s + 0.5*dt*k1,   atm_fn);
        k3 = ray_ode(s + 0.5*dt*k2,   atm_fn);
        k4 = ray_ode(s + dt*k3,       atm_fn);

        s_next = s + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4);
        t_next = t + dt;

        % Check ground impact (z <= 0 after leaving source)
        if t_next > 0.25 && s_next(2) <= 0.0
            frac       = s(2) / max(s(2) - s_next(2), 1e-12);
            s_imp      = s + frac * (s_next - s);
            t_impact   = t + frac * dt;
            x_impact   = s_imp(1);
            th_impact  = abs(s_imp(3)); % Grazing angle at ground [rad]
            path_len   = path_len + hypot(s_imp(1) - s(1), s_imp(2) - s(2));
            hit_ground = true;

            k = k + 1;
            x_arr(k)  = s_imp(1);
            z_arr(k)  = 0.0;
            th_arr(k) = s_imp(3);
            t_arr(k)  = t_impact;
            break;
        end

        path_len = path_len + hypot(s_next(1) - s(1), s_next(2) - s(2));
        s = s_next;
        t = t_next;
        k = k + 1;

        x_arr(k)  = s(1);
        z_arr(k)  = s(2);
        th_arr(k) = s(3);
        t_arr(k)  = t;

        % Monitor numerical conservation of Snell's invariant
        [ck, wk]  = atm_fn(max(s(2), 0.0));
        snell_k   = cos(s(3)) / (ck + wk * cos(s(3)));
        max_snell_err = max(max_snell_err, abs(snell_k - snell_0) / abs(snell_0));

        if abs(s(1)) > cfg_ray.x_max || s(2) > cfg_ray.z_max
            break;
        end
    end

    ray.x             = x_arr(1:k);
    ray.z             = z_arr(1:k);
    ray.theta         = th_arr(1:k);
    ray.t             = t_arr(1:k);
    ray.hit_ground    = hit_ground;
    ray.x_impact      = x_impact;
    ray.t_impact      = t_impact;
    ray.th_impact     = th_impact;
    ray.path_len      = path_len;
    ray.max_snell_err = max_snell_err;
end

function ds = ray_ode(s, atm_fn)
    z  = max(s(2), 0.0);
    th = s(3);
    dz = 5.0; % Central difference step for smooth vertical gradients [m]

    [c,  w]  = atm_fn(z);
    [cp, wp] = atm_fn(z + dz);
    [cm, wm] = atm_fn(max(z - dz, 0.0));

    span = (z + dz) - max(z - dz, 0.0);
    dcdz = (cp - cm) / span;
    dwdz = (wp - wm) / span;

    ds    = zeros(3, 1);
    ds(1) = c * cos(th) + w;
    ds(2) = c * sin(th);
    ds(3) = -cos(th) * (dcdz + cos(th) * dwdz);
end