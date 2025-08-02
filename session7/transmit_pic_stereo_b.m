% Transmission of a picture across the channel
%% Cleanup
clear; close all; clc;

%% Parameters.
N = 1024; % Total number of symbols in a single OFDM frame, i.e., the DFT size
Lcp = 300; % Cyclic prefix length [samples].
Nq=3;
M = 2^Nq; % QAM constellation size.
SNR = 15; % SNR of transmission [dB].
Lt = 10; % Number of training frames.
Ld = 10; % Number of data frames.
fs = 16000; % Sampling frequency [Hz].
channel = "simulation"; % simulation or acoustic
Equalization = "packet"; % Equalization mode (see ofdm_demod_stereo.m)
Nswitch = (Lt+Ld)*(N+Lcp); % The simulated channel changes every Nswitch number of samples.
smoothing_factor = 1; % Smoothing factor for simulated channel (see simulate_channel.m)
mu = 0.5;
alpha = 1;
%% Intermediate parameters
len_frame = N/2-1;
%% Initial channel estimation.
% Construct train block.
train_bits = randi([0 1],len_frame*Nq,1);
train_frame = qam_mod(train_bits,M);

% Initial channel estimation.
ofdm_train_seq = ofdm_mod_train(train_frame,N,Lcp,Lt);

len_ofdm_train = length(ofdm_train_seq);


% Construct training sequence for transmitter side channel estimation.
ofdm_train_seq_stereo = [[ofdm_train_seq;zeros(len_ofdm_train,1)],[zeros(len_ofdm_train,1);ofdm_train_seq]];
%% Sync Pulse
t_sync = (0:1/fs:0.2)';
f = 1000;
sync_pulse = 0.25*sin(2*pi*f*t_sync);

%% Check Channels
%% Transmit OFDM sequence.
if channel == "simulation"

    [simin,nbsecs] = initparams_stereo(ofdm_train_seq_stereo,fs);
    Rx = simulate_channel_stereo(simin, Nswitch,'channel_stereo_session7.mat',smoothing_factor);
    Rx = awgn(Rx,SNR,"measured");
    aligned_Rx = alignIO(Rx,fs,sync_pulse);
    aligned_Rx = aligned_Rx(1:length(ofdm_train_seq_stereo)).';
% elseif channel == "acoustic"
%     [] = initparams_stereo();
%     sim('recplay_stereo');
%     Rx = simout.signals.values(:,1);
%     aligned_Rx = ;
end

% %% Ofdm channel estimation.
 CHANNELS = ofdm_channel_est(aligned_Rx,N,Lcp,train_frame,Lt); % FRequency domain channels
 channel_symmetry = [zeros(1,2);CHANNELS;zeros(1,2);flip(conj(CHANNELS))];
 channels = ifft(channel_symmetry,N); % Time domain channels

% Plot channel estimations.
figure;
subplot(2,1,1);
plot(channels);
xlabel('Samples')
ylabel('Magnitude [arb.]')   
title('Impulse response.');
legend('left','right');
subplot(2,1,2);
plot(abs(CHANNELS));
title('Frequency response.');
xlabel('Samples')
ylabel('Magnitude [dB]')   
legend('left','right');

%% Transmission, including beamforming.
% Construct QAM symbol stream.
[bitStream, imageData, colorMap, imageSize, bitsPerPixel] = imagetobitstream('image.bmp');
qamStream = qam_mod(bitStream,M);
 
% OFDM modulation.
[Tx, a, b, combined_channel,nbPackets] = ofdm_mod_stereo(qamStream,N,Lcp,CHANNELS,Lt,Ld,train_frame,Equalization);

% Transmit data sequence.
if channel == "simulation"
    [simin,nbsecs] = initparams_stereo(Tx,fs);
    %Rx = fftfilt(h1,Tx(:,1)) + fftfilt(h2,Tx(:,2));
    Rx = simulate_channel_stereo(simin, Nswitch,'channel_stereo_session7.mat',smoothing_factor);
    Rx = awgn(Rx,SNR,"measured");
    aligned_Rx = alignIO(Rx,fs,sync_pulse);
    aligned_Rx = aligned_Rx(1:length(Tx)).';
end

%% Post transmission processing
% OFDM demodulation.
[rx_qam,CHANNELS_final] = ofdm_demod_stereo(aligned_Rx,N,Lcp,train_frame,Lt,Ld,M,nbPackets,Equalization,mu,alpha);
CHANNEL_combo = abs(CHANNELS_final(:,1)) ; % Extract first estimated channel


scatterplot(qamStream);
title('trasmit-qamStream');

scatterplot(rx_qam);
xlim([-1 1]);
ylim([-1 1]);
title('rec_qamStream');

% QAM demodulation.
rx_bits = qam_demod(rx_qam,M,length(bitStream));

% Display results Construct image from bitstream
figure;
imageRx = bitstreamtoimage(rx_bits, imageSize, bitsPerPixel);
% Plot images
subplot(1,2,1); colormap(colorMap); image(imageData); axis image; title('Original image'); drawnow;
subplot(1,2,2); colormap(colorMap); image(imageRx); axis image; title('Received image'); drawnow;
% Calculate BER
BER = ber(bitStream,rx_bits);

%% Plotting
    % Frequency axis (assuming evenly spaced samples)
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
   %c =sqrt(a.*conj(a) + b.*conj(b));



