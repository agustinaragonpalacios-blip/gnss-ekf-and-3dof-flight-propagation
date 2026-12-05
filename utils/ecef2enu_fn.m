function [r_enu, v_enu] = ecef2enu_fn(r_ecef, v_ecef, coord_ref, R_earth)
    lat = deg2rad(coord_ref(1));
    lon = deg2rad(coord_ref(2));
    R   = R_earth + coord_ref(3);
    r0  = R * [cos(lat)*cos(lon); cos(lat)*sin(lon); sin(lat)];

    C_ecef2enu = rot_enu2ecef(coord_ref(1), coord_ref(2))';
    r_enu = C_ecef2enu * (r_ecef - r0);
    v_enu = C_ecef2enu *  v_ecef;
end