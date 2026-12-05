function [r_ecef, v_ecef] = enu2ecef_fn(r_enu, v_enu, coord_ref, R_earth)
    lat = deg2rad(coord_ref(1));
    lon = deg2rad(coord_ref(2));
    R   = R_earth + coord_ref(3);
    r0  = R * [cos(lat)*cos(lon); cos(lat)*sin(lon); sin(lat)];

    C = rot_enu2ecef(coord_ref(1), coord_ref(2));
    r_ecef = r0 + C * r_enu;
    v_ecef =      C * v_enu;
end
