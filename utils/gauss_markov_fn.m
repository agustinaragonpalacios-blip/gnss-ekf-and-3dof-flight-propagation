function [r_new, v_new, y_new] = gauss_markov_fn(r, y, v_nom, sigma, tau, h)
    % Integracion de proceso Gauss-Markov de 1er orden mediante Heun (RK2)
    phi_gm  = 2 .* tau .* sigma.^2;
    sigma_w = sqrt(phi_gm ./ h);
    x_w     = sigma_w .* randn(3, 1);

    ydot1 = (x_w - y) ./ tau;
    rdot1 = v_nom + y;

    y1    = y + h * ydot1;
    ydot2 = (x_w - y1) ./ tau;
    rdot2 = v_nom + y1;

    y_new = y + 0.5 * h * (ydot1 + ydot2);
    r_new = r + 0.5 * h * (rdot1 + rdot2);
    v_new = v_nom + y_new;
end