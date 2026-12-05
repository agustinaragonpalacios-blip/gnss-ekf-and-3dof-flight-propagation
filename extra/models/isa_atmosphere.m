function [rho, a_sound, T] = isa_atmosphere(h)
% ISA_ATMOSPHERE Modelo atmosferico estandar ISA simplificado (0 a 80+ km).
    gamma = 1.4;
    R_air = 287.058;

    if h < 11000
        T = 288.15 - 0.0065 * h;
        p = 101325 * (T / 288.15)^(9.80665 / (0.0065 * R_air));
    elseif h < 20000
        T = 216.65;
        p = 22632.06 * exp(-9.80665 * (h - 11000) / (R_air * T));
    else
        T = 216.65;
        p = 5474.89 * exp(-(h - 20000) / 6341.6);
    end

    rho     = p / (R_air * T);
    a_sound = sqrt(gamma * R_air * T);
end