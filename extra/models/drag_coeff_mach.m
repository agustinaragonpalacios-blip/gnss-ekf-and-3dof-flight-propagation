function Cd = drag_coeff_mach(M)
% DRAG_COEFF_MACH Coeficiente de arrastre en funcion del numero de Mach.
    persistent M_grid Cd_grid
    if isempty(M_grid)
        M_grid  = [0.0,  0.6,  0.85, 1.05, 1.3,  2.0,  3.5,  6.0];
        Cd_grid = [0.35, 0.36, 0.45, 0.78, 0.62, 0.46, 0.36, 0.30];
    end
    Cd = interp1(M_grid, Cd_grid, min(M, 6.0), 'linear');
end