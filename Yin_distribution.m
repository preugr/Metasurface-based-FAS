%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script that selects L random configurations for a provided
% metasurface-based FAS, and calculates the geometric median of its input
% admittance Yp.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INITIALIZATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc
clear 
close all

addpath('./Core')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PARAMETERS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FAS/DMA structure
dma = struct; 

% Physical parameters
dma.f = 2.4e9;                            % Frequency of operation [Hz]
dma.epsilon_r = 3.55;                     % Relative permittivity

% Physical Constants -> DO NOT EDIT
c = 299792458;                            % Light speed in vacuum
mu = 4*pi*1E-7;                           % Vacuum permeability
epsilon_0 = 1/ (c^2 * mu);                % Vacuum permittivity
k0 = 2*pi*dma.f*sqrt(epsilon_0*mu);       % Vacuum wavenumber
lambda_0 = 2*pi/k0;                       % Vacuum wavelength

% Physical Constants in DMA structure -> DO NOT EDIT
epsilon = epsilon_0*dma.epsilon_r;        % Dielectric permittivity
dma.k = 2*pi*dma.f*sqrt(epsilon*mu);      % Waveguide wavenumber
dma.lambda = 2*pi/dma.k;                  % Waveguide wavelength

% DMA configuration
dma.N = 32;                               % Number of total elements
Nactive = 18;                             % Activation factor
dma.a = 0.058;                            % Width of waveguides [m]
dma.b = 0.0232;                           % Height of waveguides [m]
dx_ant = [0.03 0.025*ones(1,dma.N-1)];    % Spacing between antennas   
dma.Lw = 2*dx_ant(1)+0.025*(dma.N-1);     % Waveguide length [m]      
ys = -0.0037i;                            % Element loads (fitted)

% Number of combinations 
L = 5e3;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Look-up table (to be updated manually)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%       | N | Nactive | Yin
%       -------------------
%       | 16 | 8      | 2.1e-4 + 1i*5.2e-4
%       | 16 | 10     | 5.235e-4 + 2.64ie-3
%       | 20 | 12     | 2.6e-4 - 2.5ie-4
%       | 24 | 12     | 1.15e-3+1i*2e-3
%       | 24 | 14     | 9.8e-4 - 2ie-3
%       | 28 | 16     | 8e-4 + 2ie-3
%       | 28 | 18     | 1.541e-3 - 5.5564ie-4
%       | 32 | 18     | 4.3e-4 + 1i*7e-5;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Fitting magnetic dipole length (scaling factor) to match waveguide
% self-admittance
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Y0_cst = 1/457.7278;

kx = sqrt(dma.k^2 - (pi/dma.a)^2);        % only for TE_10
dma.lm = sqrt(Y0_cst*dma.a*dma.b*dma.k^2/(4*pi*dma.f*epsilon*kx));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% DMA ELEMENTS COORDINATES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Coordinates (x y z) of radiating elements in DMA
x_ant = cumsum(dx_ant);
y_ant = ones(dma.N,1)*dma.b;

z_ant = ones(length(dx_ant),1)*dma.a/2;

dma.ant_xyz = [x_ant(:), y_ant(:), z_ant(:)];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MUTUAL ADMITTANCES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Mutual admittance matrices -> General case, ignoring PIN configuration
% It considers a second port at the end of waveguide. If no port is added,
% Y_ll, Y_lr and Y_sl are zero
[Y_rr, y_sr_all, Y0, Y_ss_all] = DMA_admittance(dma);

% Load admittance of DMA radiating elements
Ys = diag(ys*ones(Nactive,1));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Yp STATISTICS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Pre-allocating
comb = zeros(L, Nactive);
Yp_vec = zeros(L,1);

% Generate L random and different configurations
numcomb = 0;
while numcomb < L

    testcomb = sort(randperm(dma.N, Nactive));

    % Check whether configuration already exists
    if ~ismember(testcomb, comb(1:numcomb, :), 'rows')

        % Store configuration
        numcomb = numcomb + 1;
        comb(numcomb, :) = testcomb;

        % Calculate Yp
        Yp_vec(numcomb) = Y_rr - (y_sr_all(testcomb).'...
                /(Ys+Y_ss_all(testcomb,testcomb)))*y_sr_all(testcomb);
    end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Calculate geometric median of Yp
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Yrf = mean(Yp_vec);

tol = 1e-12;
maxit = 2000;

for k = 1:maxit
    d = Yp_vec - Yrf;
    distances = abs(d);
    zero_idx = distances == 0;
    if any(zero_idx)
        % If g coincides with a data point, that point is a minimizer
        Yrf = Yp_vec(find(zero_idx,1));
        break
    end
    weights = 1 ./ distances;
    g_new = sum(weights .* Yp_vec) / sum(weights);
    if abs(g_new - Yrf) < tol
        Yrf = g_new;
        break
    end
    Yrf = g_new;
end

disp(['Geometric median (center) of Yp is ' num2str(Yrf)])

% Show the result graphically
figure()
plot(real(Yp_vec), imag(Yp_vec),'bo')
hold on
plot(real(Yrf), imag(Yrf),'rs','LineWidth',2)