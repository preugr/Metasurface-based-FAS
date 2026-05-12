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
dma.N = 24;                               % Number of total elements
dx_ant = [0.03 0.025*ones(1,dma.N-1)];    % Spacing between antennas   
dma.Lw = 2*dx_ant(1)+0.025*(dma.N-1);     % Waveguide length [m]      
ys = -0.0037i;                            % Element loads (fitted)

% Codebook filename
filename = 'Codebook_N24_Nactive14_U500_L10000_Gammath0.2_epsilon3.55_freq2.4.txt';

% Communications parameters
U = 4;                                     % Number of users
Nsim = 1e4;                                % Number of simulations
Krice = [0 10];                            % Rice K-factor
snr_dB = -5:30;                            % SNR for noise power calculation
code_sizes = [200 500];                    % Codebooks sizes
Yg = 9.8e-4 - 1i*2e-3;                     % RF chain admittance
alpha = 0;                                 % For correlation design

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load codebook
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
codebook = readmatrix(['./Codebooks/' filename]);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Fitting magnetic dipole length (scaling factor) to match waveguide
% self-admittance
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Y0_cst = 1/457.7278;

kx = sqrt(dma.k^2 - (pi/dma.a)^2);        % only for TE_10
dma.lm = sqrt(Y0_cst*dma.a*dma.b*dma.k^2/(4*pi*dma.f*epsilon*kx));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute admittances
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Coordinates (x y z) of radiating elements in DMA
x_ant = cumsum(dx_ant);
y_ant = ones(dma.N,1)*dma.b;
z_ant = ones(length(dx_ant),1)*dma.a/2;

dma.ant_xyz = [x_ant(:), y_ant(:), z_ant(:)];

% Mutual admittance matrices -> General case, ignoring PIN configuration
[Y_rr, y_sr_all, Y0, Y_ss_all] = DMA_admittance(dma);

% Load admittance of DMA radiating elements
Ys = diag(ys*ones(size(codebook,2),1));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Wireless channel spatial correlation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Correlation matrix
Rnlos = correlation2D(alpha, k0, x_ant);

% Baseline
Nconcept = 200;
ant_xyz_iso = [linspace(0,dma.Lw,Nconcept)' ...
                    ones(Nconcept,1)*dma.ant_xyz(1,2)...
                    ones(Nconcept,1)*dma.ant_xyz(1,3)];

Rconcp = correlation2D(alpha, k0, ant_xyz_iso(:,1));


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% DMA response matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Gmat = zeros(dma.N, size(codebook,1));
for kcode = 1:size(codebook,1)

    Y_ss = Y_ss_all(codebook(kcode,:),codebook(kcode,:));
    y_sr = y_sr_all(codebook(kcode,:));

    Yp = Y_rr - (y_sr.'/(Y_ss+Ys))*y_sr;

    Gmat(codebook(kcode,:),kcode) = sqrt(real(Yg)/2)*1/(Yg+Yp)*(y_sr.'/(Y_ss+Ys));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MAIN LOOP --- simulations over different Krice, Lcodebook and noise
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Precomputing
Gpower = trace(Gmat.'*conj(Gmat))/size(codebook,1);

% Pre-allocating
rate = zeros(length(snr_dB),length(Krice),length(code_sizes));
rate_concep = zeros(length(snr_dB),length(Krice));
sinr = zeros(Nsim,1);
sinr_concp = zeros(Nsim,1);
batchsize = 1e3;

% BS antenna positions (only azimuth matters). 
user_xyz = zeros(U,3);
[user_xyz(1,1), user_xyz(1,2), user_xyz(1,3)] = sph2cart(pi*rand(), 0, 1e2);
for ku = 2:U
    user_xyz(ku,:) = user_xyz(1,:) + [(ku-1)*2*lambda_0 0 0];
end

for kK = 1:length(Krice)

    % Wireless channel. f_tensor of size Nsim x dma.N x U
    f_tensor = RiceChannel(dma.ant_xyz, user_xyz, Krice(kK), dma.f,...
                                Nsim, Rnlos);

    % Conceptual Wireless Channel. Tensor of size Nsim x Nconcept x U
    H_concp = RiceChannel(ant_xyz_iso, user_xyz, Krice(kK), dma.f,...
                                    Nsim, Rconcp);

    % Loop over Noise power
    for kw = 1:length(snr_dB)

        % User feedback
        disp(['Krice ' num2str(kK) ' out of ' num2str(length(Krice))...
                ' , noise ' num2str(kw) ' out of ' num2str(length(snr_dB))])

        % Calculate noise power
        sigma2_w = Gpower*10^(-1*snr_dB(kw)/10);
        sigma2_w_conc = 10^(-1*snr_dB(kw)/10);

        % Loop over codebook size
        for kcode = 1:length(code_sizes)
            
            % To avoid RAM issues, we split the processing into batches
            for batch = 1:Nsim/batchsize
                pos = ((batch-1)*batchsize+1):batch*batchsize;
                sinr(pos) = max(abs((f_tensor(pos,:,1)*...
                                Gmat(:,1:code_sizes(kcode)))).^2./(...
                   sum(abs(pagemtimes(f_tensor(pos,:,2:U),...
                            Gmat(:,1:code_sizes(kcode)))).^2,3)+sigma2_w),[],2);     
            end
            % Calculate sumrate
            rate(kw,kK,kcode) = U*mean(log2(1+sinr));
            
        end
        
        % To avoid RAM issues, we split the processing into batches
        for batch = 1:Nsim/batchsize
        
            pos = ((batch-1)*batchsize+1):batch*batchsize;
            sinr_concp(pos) = max(abs((H_concp(pos,:,1))).^2./...
                    (sum(abs(H_concp(pos,:,2:U)).^2,3)+sigma2_w_conc),[],2);
        
        end
        rate_concep(kw,kK) = U*mean(log2(1+sinr_concp));

    end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plotting
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fig = figure(1);

yymarkers = {'d','x','o','s','v'};
colororder = {'b','k','r','c','m'};
yyline = {'-','--'};
marker_index = 1:round(length(snr_dB)/10):length(snr_dB);

visibility = 'on';
for kr = 1:length(Krice)
    ylin = yyline{kr};
    if kr > 1
        visibility = 'off';
    end
    for kcode = 1:length(code_sizes)
        corder = colororder{kcode};
        ymar = yymarkers{kcode};
        plot(snr_dB, rate(:,kr,kcode), [ylin corder ymar],...
                        'linewidth', 2, 'DisplayName', ['$L = ' ...
                        num2str(code_sizes(kcode)) '$'],...
                        'MarkerSize',8,'MarkerIndices',marker_index,...
                        'HandleVisibility',visibility);
        hold on; grid on;
    end
    corder = colororder{kcode+1};
    ymar = yymarkers{kcode+1};
    plot(snr_dB, rate_concep(:,kr), [ylin corder ymar],...
                    'linewidth', 2, 'DisplayName', 'Conceptual',...
                    'MarkerSize',8,'MarkerIndices',marker_index,...
                    'HandleVisibility',visibility);
    hold on; grid on;
end


set(gca, 'TickLabelInterpreter', 'latex','FontSize',18);
l = legend;
set(l, 'FontSize', 18, 'Interpreter','latex','Location','southeast');
xlabel('signal-to-noise ratio', 'FontSize', 18, ...
                            'Interpreter','latex');
ylabel('average sum-rate', 'FontSize', 18, 'Interpreter','latex');
xlim([snr_dB(1) snr_dB(end)])


