function w_mean = wind_profile_enu(h, wind_cfg)
% WIND_PROFILE_ENU Perfil de viento medio en ENU (superficie + chorro en tropopausa).
    jet_factor = exp(-0.5 * ((h - 11000) / 3500)^2);
    w_mean = wind_cfg.w_surface + wind_cfg.w_jet * jet_factor;
end