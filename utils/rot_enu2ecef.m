function C = rot_enu2ecef(lat_deg, lon_deg)
    % Devuelve la matriz de rotacion de ENU [E; N; U] a ECEF [X; Y; Z]
    lat = deg2rad(lat_deg);
    lon = deg2rad(lon_deg);
    C = [-sin(lon),          -sin(lat)*cos(lon),  cos(lat)*cos(lon);
          cos(lon),          -sin(lat)*sin(lon),  cos(lat)*sin(lon);
          0,                  cos(lat),           sin(lat)];
end