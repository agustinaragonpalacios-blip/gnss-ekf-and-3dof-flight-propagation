function [dP_Pa, Z] = blast_overpressure_kg(R_m, W_tnt_kg, is_surface_burst)
% BLAST_OVERPRESSURE_KG Computes peak side-on blast overpressure [Pa] via
% the Kinney & Graham (1985) empirical formulation using Hopkinson-Cranz
% scaled distance Z = R / W_eff^(1/3).
%   R_m              : Propagation distance(s) [m] (scalar or vector)
%   W_tnt_kg         : TNT equivalent explosive mass [kg]
%   is_surface_burst : true applies ground reflection factor (1.8x effective yield)

    if nargin < 3
        is_surface_burst = true;
    end

    P0 = 101325.0; % Reference sea-level ambient pressure [Pa]
    f_refl = 1.0;
    if is_surface_burst
        f_refl = 1.8; % Standard hemispherical ground-reflection factor
    end

    W_eff = f_refl * W_tnt_kg;
    Z     = max(R_m, 1.0) ./ (W_eff^(1/3)); % Scaled distance [m / kg^(1/3)]

    % Kinney & Graham (1985) peak overpressure ratio (Delta_P / P0)
    num = 808.0 .* (1.0 + (Z ./ 4.5).^2);
    den = sqrt(1.0 + (Z ./ 0.048).^2) .* ...
          sqrt(1.0 + (Z ./ 0.32).^2)  .* ...
          sqrt(1.0 + (Z ./ 1.35).^2);

    dP_Pa = P0 .* (num ./ den);
end