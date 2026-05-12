%-------------------------------------------------------------------------
% Third column of Ge2 in air
%
% R and Rhat are location matrices (in cartesian coordinates) of size 
% 3 x #locations
%-------------------------------------------------------------------------
function [Gz] = Ge2_air(R, Rhat, k, zz_flag)

    if nargin < 4
        zz_flag = false;
    end

    Rdist = sqrt(sum((R - Rhat).^2,1));
    z = R(3,:)-Rhat(3,:);
    
    % If only the z-to-z component is needed
    if zz_flag
        Gz = exp(-1i*k*Rdist).*((Rdist.^2 - z.^2)./Rdist.^3 - ...
            1i*(Rdist.^2 - 3*z.^2)./(Rdist.^4*k) - ...
            (Rdist.^2 - 3*z.^2)./(Rdist.^5*k^2))/(4*pi);
    else

        Gz = [(R(1,:)-Rhat(1,:)).*z/k^2 .* exp(-1i*k*Rdist) .* ...
        (3+3i*k*Rdist - k^2*Rdist.^2)./(Rdist.^5);          % x component
      (R(2,:)-Rhat(2,:)).*(R(3,:)-Rhat(3,:))/k^2 .* exp(-1i*k*Rdist) .* ...
        (3+3i*k*Rdist - k^2*Rdist.^2)./(Rdist.^5);          % y component
        exp(-1i*k*Rdist).*((Rdist.^2 - z.^2)./Rdist.^3 - ...
        1i*(Rdist.^2 - 3*z.^2)./(Rdist.^4*k) - ...
        (Rdist.^2 - 3*z.^2)./(Rdist.^5*k^2))                % z component
        ]/(4*pi);
    end


end