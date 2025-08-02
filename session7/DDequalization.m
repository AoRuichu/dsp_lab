% Decision direction mode of adaptive linear filtering
%% Cleanup
clc; clear; close all;

%% Parameters.
M =4; % QAM constelllation size
nbQAMsymb = 1000; % Number of QAM symbols 
Hk = 2+1i; % Channel to consider (Only one frequency bin will be considered here)
Hk_inverse = 1/Hk;
%%
delta = 0.2;
alpha = 1; % Regularisation constant
SNR = 30; % Signal-to-noise-ratio [dB]
step_sizes = [0.02 0.1 0.2 0.5 1.5 10];

%% Construct data sequences.
nbBits = nbQAMsymb*log2(M); % Number of bits required to generate nbQAMsymb symbols
bitstream = randi([0 1],nbBits,1); % bitstream of nbBits bits
Xk = qam_mod(bitstream,M); % QAM symbol sequence
% X(k) is also the desired symbol
Yk = Hk*Xk; % REcorded QAM symbol sequence
Yk = awgn(Yk,SNR,"measured");
length_channel = length(Hk);
length_signal = length(Yk);
nb_iteration  = length_signal;
iN = 1; % Counter of stepsizes


for mu = step_sizes % List of stepsizes
    % NMLS filter implementation.
    % Initialise filters, reconstructed transmitted signal and error
    w = zeros(nb_iteration,1); 
    rec_Xk = zeros(length_signal,1); 
    Ek = zeros(length_signal,1);
    w(1) = (1+delta)/(conj(Hk)); %sall deviation such that the decision device still makes correct decisions
    for n = 1:nb_iteration-1
        % Apply filter
        % current symbol is filtered using the previous filter esitmate
        estXk = w(n)'.*Yk(n+1) ;
        % Reconstruct transmitted signal.
        rec_Xk(n+1) = qam_mod(qam_demod(estXk,M),M);
        % Calculate error signal.
        Ek(n) = rec_Xk(n+1)-estXk;
        % Update filter.
        w(n+1) = w(n)+ mu/(alpha+ Yk(n+1)'.*Yk(n+1)).*Yk(n+1).*conj(Ek(n)) ;
    end
     
    legendCell{iN} = num2str(mu,'mu=% .2f');
    iN = iN + 1;

% Plot results.
figure(1);
hold on
semilogy(abs(1./w'-Hk));
title('NMLS estimation error.');
xlabel('Iteration'); ylabel('Error magnitude');

legend(legendCell)

end

hold off
