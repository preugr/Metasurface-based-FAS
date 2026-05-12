function [Rnlos] = correlation2D(alpha, k0, x_ant)
        
    N = length(x_ant);
    Rnlos = zeros(N);

    Nquad = 100;
    phi_vec = linspace(0,pi,Nquad);
    scaling = sqrt(pi)*gamma((1+alpha)/2)/gamma(1+alpha/2);

    for nrow = 1:N
        func = @(phi) sin(phi(:)).^alpha.*exp(1i*k0*cos(phi(:)).*...
                (x_ant(nrow)-x_ant(:).'));

        % Trapezoidal rule
        Rnlos(nrow, :) = pi/Nquad*(sum(func(phi_vec(2:end-1)),1)+...
                    0.5*(func(0)+func(pi)))/scaling;
    end

end