%-------------------------------------------------------------------------
% z-to-z component of the Green's function inside the waveguide
%
% R and Rhat are location matrices (in cartesian coordinates) of size 
% 3 x #locations
%-------------------------------------------------------------------------

function [Gz] = Ge2_wvg_zz(R,Rhat, k,a,b,Lw)

    kx = sqrt(k^2-pi^2/a^2);

    Gz = -kx/(a*b*k^2*sin(kx*Lw))*...
        sin(pi/a*R(3,:)).*sin(pi/a*Rhat(3,:)).*...
        (cos(kx*(R(1,:)+Rhat(1,:)-Lw)) + ...
        cos(kx*(Lw-abs(Rhat(1,:)-R(1,:)))));

end