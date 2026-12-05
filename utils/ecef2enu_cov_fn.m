function Pdiag_enu = ecef2enu_cov_fn(P, coord_ref)
    % Devuelve la diagonal de covarianza en orden ENU: [e, ve, n, vn, u, vu, b]'
    pos_idx = [1, 3, 5];
    vel_idx = [2, 4, 6];
    C_ecef2enu = rot_enu2ecef(coord_ref(1), coord_ref(2))';

    Pr_enu = C_ecef2enu * P(pos_idx, pos_idx) * C_ecef2enu';
    Pv_enu = C_ecef2enu * P(vel_idx, vel_idx) * C_ecef2enu';

    Pdiag_enu = [Pr_enu(1,1); Pv_enu(1,1);
                 Pr_enu(2,2); Pv_enu(2,2);
                 Pr_enu(3,3); Pv_enu(3,3);
                 P(7,7)];
end