function [Y_rr, y_sr, Y0, Y_ss] = DMA_admittance(dma)
    
    %---------------------------------------------------------------------
    % Physical constants - DO NOT EDIT
    c = 299792458;                            % Light speed in vacuum
    mu = 4*pi*1E-7;                           % Vacuum permeability
    epsilon_0 = 1/ (c^2 * mu);                % Vacuum permittivity
    epsilon = epsilon_0*dma.epsilon_r;        % Dielectric permittivity
    k0 = 2*pi*dma.f*sqrt(epsilon_0*mu);       % Vacuum wavenumber
    kx = sqrt(dma.k^2 - (pi/dma.a)^2);        % only for TE_10
    %---------------------------------------------------------------------

    N = size(dma.ant_xyz,1);

    %---------------------------------------------------------------------
    % Y_rr -> Self admittance at RF port
    %---------------------------------------------------------------------
    Y_rr = -dma.lm^2 * 2i*kx*cos(kx*dma.Lw) / ...
        (dma.a*dma.b*2*pi*dma.f*mu*sin(kx*dma.Lw));

    %---------------------------------------------------------------------
    % Y_sr Calculation -> Mutual admittance between RF chain and elements
    %---------------------------------------------------------------------
    y_sr = dma.lm^2 * 1i*2*pi*dma.f*epsilon*...
            Ge2_wvg_zz(dma.ant_xyz(1:N,:).',[0; dma.b/2; dma.a/2],...
                        dma.k,dma.a,dma.b,dma.Lw).';

    %---------------------------------------------------------------------
    % Y0 Calculation -> Waveguide intrinsic admittance
    %---------------------------------------------------------------------
    % Expression arising from self-admittance 
    Y0 = dma.lm^2*4*pi*dma.f*epsilon*kx/(dma.a*dma.b*dma.k^2);

    %---------------------------------------------------------------------
    % Y_ss Calculation
    %---------------------------------------------------------------------
    Y_ss = zeros(N,N);

    for row = 1:N

        % Elements on the same waveguide
        Y_ss(row,:) = dma.lm^2 * 1i*2*pi*dma.f*epsilon_0*...
                2*Ge2_air(dma.ant_xyz(row,:).',dma.ant_xyz.',k0, true) + ...
                dma.lm^2 * 1i*2*pi*dma.f*epsilon*...
                        Ge2_wvg_zz(dma.ant_xyz(row,:).',...
                            dma.ant_xyz.',...
                             dma.k, dma.a, dma.b, dma.Lw);

        % Diagonal element -> self-admittance
        Y_ss(row,row)=dma.lm^2 * k0*2*pi*dma.f*epsilon_0/(3*pi) ...
                  -dma.lm^2*1i*kx*(cos(kx*(dma.Lw-2*dma.ant_xyz(row,1)))...
                  +cos(kx*dma.Lw))/...
                  (dma.a*dma.b*2*pi*dma.f*mu*sin(kx*dma.Lw));
    end
                
end