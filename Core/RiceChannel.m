function [channel] = RiceChannel(ant_xyz, user_xyz, K, freq, Nsim, Rnlos)

    % Constants
    N = size(ant_xyz,1);
    U = size(user_xyz,1);

    % Physical constants -> channel is always over the air
    c = 299792458;
    k = 2*pi*freq/c;

    % Pre-allocating. Channel is a tensor of size Nsim x N x U
    channel = zeros(Nsim,N,U);

    % Compute angles of arrival for each user
    [ph_0, th_0, ~] = cart2sph(user_xyz(:,1), ...
                            user_xyz(:,2), user_xyz(:,3));

    % Wrapping azimuth
    ph_0(ph_0 < 0) = 2*pi + ph_0(ph_0 < 0);

    % Convert elevation into polar
    th_0 = pi/2 - th_0;

    % If K -> inf then only LoS channel
    if ~isinf(K)
        
        % Factor correlation matrix
        Rnlos_sq = Rnlos^0.5;

        % Generate channel for each user (power normalized)
        for ku = 1:U

            kvec = k*[sin(th_0(ku))*cos(ph_0(ku));
                      sin(th_0(ku))*sin(ph_0(ku));
                      cos(th_0(ku))];

            channel(:,:,ku) = sqrt(K/(1+K))*exp(1i*kvec.'*ant_xyz.')... % LoS
                        +sqrt(1/(2*(1+K)))*(randn(Nsim,N)+...
                                    1i*randn(Nsim,N))*Rnlos_sq; % NLoS

        end
    % Only LoS channel K -> inf
    else
        for ku = 1:U

            kvec = k*[sin(th_0(ku))*cos(ph_0(ku));
                      sin(th_0(ku))*sin(ph_0(ku));
                      cos(th_0(ku))];

            channel(:,:,ku) = exp(1i*kvec.'*ant_xyz.');

        end
    end

end



