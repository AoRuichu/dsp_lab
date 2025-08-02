% Transmission of a picture across the channel
%% Cleanup
clear; close all; clc;

% Parameters.
Lh = 300; % Length of impulse response
N = 1024; % Total number of symbols in a single OFDM frame, i.e., the DFT size
Nq= 3;
M = 2^Nq; % QAM constellation size.
Lcp = 300; % Cyclic prefix length [samples].
Lt = 10; % Number of training frames
Ld = 10;
% Equalization = "fixed"; % Equalization mode (see ofdm_demod_stereo.m)
Equalization = "packet"; % Equalization mode (see ofdm_demod_stereo.m)
mu = 0.5;% NLMS stepsize
alpha = 1; % NLMS regularization
SNR = 15; % SNR of transmission 

%% Generate two random impulse responses, and calculate frequency response.
h1 = ((rand(1,100)-0.5).'); 
h2 = ((rand(1,100)-0.5).'); % Impulse responses

H1 = fft(h1,N);
H2 = fft(h2,N);
H1 = H1(1:N/2-1,:);
H2 = H2(1:N/2-1,:); 

H = [H1,H2]; % N/2-1X2 matrix containing frequency transform of h1 and h2
%[a,b,combined_channel] = fixed_transmitter_side_beamformer(H);


%% Construct QAM symbol stream.
[bitStream, imageData, colorMap, imageSize, bitsPerPixel] = imagetobitstream('image.bmp');
qamStream = qam_mod(bitStream,M);
scatterplot(qamStream);
title('trasmit-qamStream');
length_symbol = N/2-1;
train_bits = randi([0 1],length_symbol*Nq,1); % Generate a random vector of bits
trainframe = qam_mod(train_bits,M); % QAM modulate 



%% OFDM modulation.
[Tx, a, b,combined_channel,nbPackets] = ofdm_mod_stereo(qamStream,N,Lcp,H,Lt,Ld,trainframe,Equalization);


%% Transmit symbol.
Rx_a = fftfilt(h1,Tx(:,1));
Rx_b = fftfilt(h2,Tx(:,2));

Rx = Rx_a +Rx_b;

Rx = awgn(Rx,SNR,"measured");
%% OFDM demodulation.
[rec_qamStream, CHANNELS] = ofdm_demod_stereo(Rx,N,Lcp,trainframe,Lt,Ld,M,nbPackets,Equalization,mu,alpha);
C = abs(CHANNELS);
scatterplot(rec_qamStream);
xlim([-1 1]);
ylim([-1 1]);
title('rec_qamStream');
%% QAM demodulation.
rx_bits = qam_demod(rec_qamStream,M,length(bitStream));

CHANNEL_combo = abs(CHANNELS(:,1)) ; % Extract first estimated channel


%% Calculate BER
BER = ber( bitStream,rx_bits);

    N = length(CHANNEL_combo); % Number of frequency points
    freq = linspace(0, 1, N); % Normalized frequency [0, 1]
    
    % Plot the magnitude responses
    figure;
    plot(freq, abs(CHANNEL_combo), 'b', 'LineWidth', 1.5); hold on;
    plot(freq, abs(combined_channel), 'k--', 'LineWidth', 1.5);
    hold off;

    % Add labels and legend
    title('Channel Transfer Functions');
    xlabel('Normalized Frequency');
    ylabel('Magnitude');
    legend('|Channel_Estimated|', '|H_{1+2,k}|');
    grid on;
