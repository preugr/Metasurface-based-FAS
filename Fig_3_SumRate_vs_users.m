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
dma.a = 0.058;                            % Width of waveguides [m]
dma.b = 0.0232;                           % Height of waveguides [m]
dma.N = [24 16];                          % Number of total elements    
ys = -0.0037i;                            % Element loads (fitted)

% Codebooks
filename = 'Codebook_N24_Nactive14_U500_L10000_Gammath0.2_epsilon3.55_freq2.4.txt';
codebook_l = readmatrix(['./Codebooks/' filename]);
filename = 'Codebook_N16_Nactive8_U500_L700_Gammath0.2_epsilon3.55_freq2.4.txt';
codebook_s = readmatrix(['./Codebooks/' filename]);

% Communications parameters
U = 2:12;                                  % Number of users
Nsim = 1e4;                                % Number of simulations
Krice = 0;                                 % Rice K-factor
snr_dB = 10;                               % SNR for noise power calculation
code_sizes = [200 500];                    % Codebooks sizes
Yg_l = 9.8e-4 - 1i*2e-3;                   % RF chain admittance
Yg_s = 2.1e-4 + 1i*5.2e-4;                 % RF chain admittance 
alpha = 0;                                 % For correlation design

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Fitting magnetic dipole length (scaling factor) to match waveguide
% self-admittance
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Y0_cst = 1/457.7278;

kx = sqrt(dma.k^2 - (pi/dma.a)^2);        % only for TE_10
dma.lm = sqrt(Y0_cst*dma.a*dma.b*dma.k^2/(4*pi*dma.f*epsilon*kx));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute admittances, DMA responses and channel correlations
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Large DMA --------------------------------------------------------------
dx_ant = [0.03 0.025*ones(1,dma.N(1)-1)];    % Spacing between antennas   
dma.Lw = 2*dx_ant(1)+0.025*(dma.N(1)-1);     % Waveguide length [m]  

% Coordinates (x y z) of radiating elements in DMA
x_ant = cumsum(dx_ant);
y_ant = ones(dma.N(1),1)*dma.b;
z_ant = ones(length(dx_ant),1)*dma.a/2;

ant_xyz_l = [x_ant(:), y_ant(:), z_ant(:)];
dma.ant_xyz = ant_xyz_l;

% Mutual admittance matrices -> General case, ignoring PIN configuration
[Y_rr, y_sr_all, ~, Y_ss_all] = DMA_admittance(dma);

% Load admittance of DMA radiating elements
Ys = diag(ys*ones(size(codebook_l,2),1));

% Correlation matrix
Rnlos_l = correlation2D(alpha, k0, x_ant);

% Baseline
Nconcept = 200;
ant_xyz_iso_l = [linspace(0,dma.Lw,Nconcept)' ...
                    ones(Nconcept,1)*dma.ant_xyz(1,2)...
                    ones(Nconcept,1)*dma.ant_xyz(1,3)];

Rconcp_l = correlation2D(alpha, k0, ant_xyz_iso_l(:,1));

% DMA response
Gmat_l = zeros(dma.N(1), size(codebook_l,1));
for kcode = 1:size(codebook_l,1)

    Y_ss = Y_ss_all(codebook_l(kcode,:),codebook_l(kcode,:));
    y_sr = y_sr_all(codebook_l(kcode,:));

    Yp = Y_rr - (y_sr.'/(Y_ss+Ys))*y_sr;

    Gmat_l(codebook_l(kcode,:),kcode) = sqrt(real(Yg_l)/2)*1/(Yg_l+Yp)*...
                        (y_sr.'/(Y_ss+Ys));
end

%Gmat_l = Gmat_l./sqrt(mean(sum(abs(Gmat_l).^2,1)));

% Small DMA --------------------------------------------------------------
dx_ant = [0.03 0.025*ones(1,dma.N(2)-1)];    % Spacing between antennas   
dma.Lw = 2*dx_ant(1)+0.025*(dma.N(2)-1);     % Waveguide length [m]  

% Coordinates (x y z) of radiating elements in DMA
x_ant = cumsum(dx_ant);
y_ant = ones(dma.N(2),1)*dma.b;
z_ant = ones(length(dx_ant),1)*dma.a/2;

ant_xyz_s = [x_ant(:), y_ant(:), z_ant(:)];
dma.ant_xyz = ant_xyz_s;

% Mutual admittance matrices -> General case, ignoring PIN configuration
[Y_rr, y_sr_all, ~, Y_ss_all] = DMA_admittance(dma);

% Load admittance of DMA radiating elements
Ys = diag(ys*ones(size(codebook_s,2),1));

% Correlation matrix
Rnlos_s = correlation2D(alpha, k0, x_ant);

% Baseline
ant_xyz_iso_s = [linspace(0,dma.Lw,Nconcept)' ...
                    ones(Nconcept,1)*dma.ant_xyz(1,2)...
                    ones(Nconcept,1)*dma.ant_xyz(1,3)];

Rconcp_s = correlation2D(alpha, k0, ant_xyz_iso_s(:,1));

% DMA response
Gmat_s = zeros(dma.N(2), size(codebook_s,1));
for kcode = 1:size(codebook_s,1)

    Y_ss = Y_ss_all(codebook_s(kcode,:),codebook_s(kcode,:));
    y_sr = y_sr_all(codebook_s(kcode,:));

    Yp = Y_rr - (y_sr.'/(Y_ss+Ys))*y_sr;

    Gmat_s(codebook_s(kcode,:),kcode) = sqrt(real(Yg_s)/2)*1/(Yg_s+Yp)*...
                        (y_sr.'/(Y_ss+Ys));
end

%Gmat_s = Gmat_s./sqrt(mean(sum(abs(Gmat_s).^2,1)));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MAIN LOOP --- simulations over different DMAs, users and Lcodebook
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Pre-allocating
rate = zeros(length(U),2,length(code_sizes));
rate_concep = zeros(length(U),2);
sinr_l = zeros(Nsim,1);
sinr_s = zeros(Nsim,1);
sinr_concp_l = zeros(Nsim,1);
sinr_concp_s = zeros(Nsim,1);
batchsize = 1e3;

% Noise power
sigma2_w_l = trace(Gmat_l.'*conj(Gmat_l))/(size(codebook_l,1)*10^(snr_dB/10));
sigma2_w_s = trace(Gmat_s.'*conj(Gmat_s))/(size(codebook_s,1)*10^(snr_dB/10));
sigma2_w_conc = 10^(-1*snr_dB/10);

% BS antenna positions (only azimuth matters)
user_xyz = zeros(U(end),3);
[user_xyz(1,1), user_xyz(1,2), user_xyz(1,3)] = sph2cart(pi*rand(), 0, 1e2);
for kuin = 2:U(end)
    user_xyz(kuin,:) = user_xyz(1,:) + [(kuin-1)*2*lambda_0 0 0];
end

% Wireless channel. f_tensor of size Nsim x dma.N x U
f_tensor_l = RiceChannel(ant_xyz_l, user_xyz, Krice, dma.f,...
                            Nsim, Rnlos_l);

f_tensor_s = RiceChannel(ant_xyz_s, user_xyz, Krice, dma.f,...
                            Nsim, Rnlos_s);

% Conceptual Wireless Channel. Tensor of size Nsim x Nconcept x U
H_concp_l = RiceChannel(ant_xyz_iso_l, user_xyz, Krice, dma.f,...
                                Nsim, Rconcp_l);

H_concp_s = RiceChannel(ant_xyz_iso_s, user_xyz, Krice, dma.f,...
                                Nsim, Rconcp_s);

% Loop over number of users
for ku = 1:length(U)

    % User feedback
    disp(['User ' num2str(ku) ' out of ' num2str(length(U))]);

    % Loop over codebook size
    for kcode = 1:length(code_sizes) 
        % To avoid RAM issues, we split the processing into batches
        for batch = 1:Nsim/batchsize
            pos = ((batch-1)*batchsize+1):batch*batchsize;
            sinr_l(pos) = max(abs((f_tensor_l(pos,:,1)*...
                            Gmat_l(:,1:code_sizes(kcode)))).^2./(...
               sum(abs(pagemtimes(f_tensor_l(pos,:,2:U(ku)),...
                        Gmat_l(:,1:code_sizes(kcode)))).^2,3)+sigma2_w_l),[],2); 
            sinr_s(pos) = max(abs((f_tensor_s(pos,:,1)*...
                        Gmat_s(:,1:code_sizes(kcode)))).^2./(...
               sum(abs(pagemtimes(f_tensor_s(pos,:,2:U(ku)),...
                        Gmat_s(:,1:code_sizes(kcode)))).^2,3)+sigma2_w_s),[],2);  
        end
        % Calculate sumrate
        rate(ku,1,kcode) = U(ku)*mean(log2(1+sinr_l));
        rate(ku,2,kcode) = U(ku)*mean(log2(1+sinr_s));       
    end
    
    % To avoid RAM issues, we split the processing into batches
    for batch = 1:Nsim/batchsize
    
        pos = ((batch-1)*batchsize+1):batch*batchsize;
        sinr_concp_l(pos) = max(abs((H_concp_l(pos,:,1))).^2./...
                (sum(abs(H_concp_l(pos,:,2:U(ku))).^2,3)+sigma2_w_conc),[],2);
        sinr_concp_s(pos) = max(abs((H_concp_s(pos,:,1))).^2./...
                (sum(abs(H_concp_s(pos,:,2:U(ku))).^2,3)+sigma2_w_conc),[],2);
    end
    rate_concep(ku,1) = U(ku)*mean(log2(1+sinr_concp_l));
    rate_concep(ku,2) = U(ku)*mean(log2(1+sinr_concp_s));

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plotting
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fig = figure(1);

yymarkers = {'d','x','o','s','v'};
colororder = {'b','k','r','c','m'};
yyline = {'-','--'};
marker_index = 1:round(length(U)/10):length(U);

visibility = 'on';
for kr = 1:2
    ylin = yyline{kr};
    if kr > 1
        visibility = 'off';
    end
    for kcode = 1:length(code_sizes)
        corder = colororder{kcode};
        ymar = yymarkers{kcode};
        plot(U, rate(:,kr,kcode), [ylin corder ymar],...
                        'linewidth', 2, 'DisplayName', ['$L = ' ...
                        num2str(code_sizes(kcode)) '$'],...
                        'MarkerSize',8,'MarkerIndices',marker_index,...
                        'HandleVisibility',visibility);
        hold on; grid on;
    end
    corder = colororder{kcode+1};
    ymar = yymarkers{kcode+1};
    plot(U, rate_concep(:,kr), [ylin corder ymar],...
                    'linewidth', 2, 'DisplayName', 'Conceptual',...
                    'MarkerSize',8,'MarkerIndices',marker_index,...
                    'HandleVisibility',visibility);
    hold on; grid on;
end


set(gca, 'TickLabelInterpreter', 'latex','FontSize',18);
l = legend;
set(l, 'FontSize', 18, 'Interpreter','latex','Location','southwest');
xlabel('number of users $M$', 'FontSize', 18, ...
                            'Interpreter','latex');
ylabel('average sum-rate', 'FontSize', 18, 'Interpreter','latex');
xlim([U(1) U(end)])





