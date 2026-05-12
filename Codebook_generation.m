%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script that generates and stores a codebook for a metasurface-based FAS
% according to the procedure described in Section IV. 
%
% The value of Yrf can be set to any arbitrary value. To select the
% geometric median as suggested in Remark 2, please run script
% Yin_distribution.m beforehand. Note that this value depends on the
% metasurface design and thus on the number of radiating/active elements.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INITIALIZATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc
clear 
close all

rng(1)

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
dma.N = 16;                               % Number of total elements
Nactive = 8;                             % Activation factor
dma.a = 0.058;                            % Width of waveguides [m]
dma.b = 0.0232;                           % Height of waveguides [m]
dx_ant = [0.03 0.025*ones(1,dma.N-1)];    % Spacing between antennas   
dma.Lw = 2*dx_ant(1)+0.025*(dma.N-1);     % Waveguide length [m]      
ys = -0.0037i;                            % Element loads (fitted)
Yrf = 2.1e-4 + 1i*5.2e-4;                  % Geometric mean of Yp

% Flags
replace = true;                          % Generates codebook even 
                                          % if already exists

% Optimization parameters
U = 500;                                  % Number of configurations
L = 700;                                  % Number of baseline configurations
Gamma_th = 0.2;                           % max |Gamma|^2 allowed

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% File pre-processing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authomatic filenaming does not account for structure variations such as
% separation between slots, dielectric, etc. In that case, manually
% introduce the desired filename
filename = ['Codebook_N' num2str(dma.N) '_Nactive' num2str(Nactive) ...
        '_U' num2str(U) '_L' num2str(L) '_Gammath' ...
            num2str(Gamma_th) '_epsilon' num2str(dma.epsilon_r) ...
            '_freq' num2str(dma.f/1e9) '.txt'];

% Check if file exists
if isfile(['./Codebooks/' filename]) & ~replace
    disp(['Codebook already generated. If this simulation changes the DMA' ...
        ' structure, then please manually set the filename'])
    return
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Fitting magnetic dipole length (scaling factor) to match CST waveguide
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
% CODEBOOK GENERATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%-------------------------------------------------------------------------
% Generate L >> U different configurations satisfying Gamma constraint
%-------------------------------------------------------------------------
% Pre-allocating
Lcodebook = zeros(L, Nactive);
phi = linspace(0,pi,180);                % Azimuth
Hcodebook = zeros(length(phi), L);       % Be careful with the RAM size 
Radius = 100;                            % Radius of sphere --- ensure farfield

% Generate L random and different configurations
numcomb = 0;
count = 0;      % For debugging purposes
while numcomb < L
    count = count + 1;
    testcomb = sort(randperm(dma.N, Nactive));

    % Check whether configuration already exists
    if ~ismember(testcomb, Lcodebook(1:numcomb, :), 'rows')

        % If combination is new, then check Gamma constraint
        Yp = Y_rr - (y_sr_all(testcomb).'...
                /(Ys+Y_ss_all(testcomb,testcomb)))*y_sr_all(testcomb);

        Gamma = (Yp'-Yrf)/(Yrf+Yp);
        
        % If meets Gamma constraint, then add it to the potential codebook
        if abs(Gamma)^2 <= Gamma_th
            % Store configuration
            numcomb = numcomb + 1;
            Lcodebook(numcomb, :) = testcomb;

            % Calculate farfield pattern and store it
            disp(['Codeword ' num2str(numcomb) ' out of ' num2str(L)]);
            ant_xyz_shifted = dma.ant_xyz(testcomb,:) -...
                                [dma.Lw/2 dma.b dma.a/2].*ones(Nactive,3);

            jr = 2*Yrf/(Yrf+Yp);                      % Assume jg = 1
            js = - (Ys+Y_ss_all(testcomb,testcomb))\y_sr_all(testcomb)*jr;

            % Loop over azimuth values
            for kphi = 1:length(phi)

                r = [cos(phi(kphi));
                     sin(phi(kphi));
                     0]*Radius;

                R = sqrt(sum((r' - ant_xyz_shifted).^2,2));
                Hcodebook(kphi,numcomb) = -1i*sum(exp(-1i*k0*R)./R.*js);

            end

        end
    end

end

%-------------------------------------------------------------------------
% Generate definitive codebook based on maximum correlation --- greedy
% implementation
%------------------------------------------------------------------------
% Pre-allocation
Ucodebook = zeros(U, Nactive);
selected = false(L, 1);

% Norm-vector 
hnorm = sqrt(sum(abs(Hcodebook).^2,1));

% Correlation matrix of beampatterns
Rpattern = abs((Hcodebook./hnorm)'*(Hcodebook./hnorm));

% Select first codeword -> pattern with highest radiated power
[~,index] = max(hnorm);
Ucodebook(1,:) = Lcodebook(index,:);
selected(index) = true;

% Maximum correlation vector of each candidate w.r.t. selected codewords
maxcorr_vec = Rpattern(index, :);

% Loop to select the rest U-1 codewords
for ku = 2:U
    
    % Select next codeword
    [~,index] = min(maxcorr_vec);

    % Store codeword and update selected boolean vector
    Ucodebook(ku,:) = Lcodebook(index,:);
    selected(index) = true; 

    % Update maximum correlation of candidates w.r.t. selected codewords
    % Already selected codewords positions are set to 1
    maxcorr_vec = max(maxcorr_vec, Rpattern(index,:)); 

end

% Store codebook
writematrix(Ucodebook, ['./Codebooks/' filename]);






