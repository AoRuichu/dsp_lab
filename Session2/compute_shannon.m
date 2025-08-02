%%
 %useful range for acoustic modem: 
 %LF: 9-14KHz
 % MF: 16-21kHz
 % Band C: 22-27kHz 
 %total: 10-30kHz

%% Cleanup
 close all;

%% estimate the capacity of the channel
%define the input signal
   fs=16000;
   N=1024;
   Noverlap = 512;
   K=512;
 % construct signals
    f0 = 3200; % Frequency of sinewave [Hz]
    t_max=2;
    t=0:1/fs:t_max;
    sinewave = sin(f0*2*pi*t);
    %sinewave = sin(200*2*pi*t)+sin(500*2*pi*t)+sin(1000*2*pi*t)+sin(1500*2*pi*t)+sin(2000*2*pi*t)+sin(4000*2*pi*t)+sin(6000*2*pi*t);
    %sinewave = rand(1,fs*t_max);
    %sig = sinewave(:); 
     sig = wgn(t_max*fs,1,0);
    noise = zeros(length(sig),1);
%% Play and record
% signal + noise
% Call to initparams()
[simin,nbsecs,fs] = initparams(sig,fs);
% Call to recplay.mdl to play simin and record simout
sim('recplay');
% Retrieve recorded output
out_s=simout.signals.values(:,1);


%pure noise
% Call to initparams()
[simin,nbsecs,fs] = initparams(noise,fs);
% Call to recplay.mdl to play simin and record simout
sim('recplay');
% Retrieve recorded output
out_n=simout.signals.values(:,1);


%% Compute and plot the spectrogram
% Input signal+ noise
figure;
subplot(2, 2, 1); % First plot for input signal spectrogram
spectrogram(sig, hamming(N), Noverlap, N, fs); % Use Hamming window
title('Input Signal Spectrogram signal + noise');
%colorbar;

% Input signal+ noise
subplot(2, 2, 2); % First plot for input signal spectrogram
spectrogram(noise, hamming(N), Noverlap, N, fs); % Use Hamming window
title('Input Signal Spectrogram with only noise');
%colorbar;


% Output signal
subplot(2, 2, 3); % Second plot for output signal spectrogram
spectrogram(out_s, hamming(N), Noverlap, N, fs ); % Use Hamming window
title('Output Signal Spectrogram signal+ noise');
%colorbar;

% Output signal
subplot(2, 2, 4); % Second plot for output signal spectrogram
spectrogram(out_n, hamming(N), Noverlap, N, fs); % Use Hamming window
title('Output Signal Spectrogram only noise');
%colorbar;

%% Select input and output signals to compute PSD
% Ideally the output signal should be trimmed such that only periods where
% the signal is active are considered as the PSD assumes stationarity. 
% Else, the PSD will be biased due to the inclusion of the silence.
trim_start = 2*fs;
trim_end = length(out_s)-fs;

in = sig;
out = out_s(trim_start:trim_end);

% ...using the magnitude squared of the frequency spectrum
% Input signal
Power_fft_squared_input_signal = abs(fft(in)).^2; % Compute magnitude absolute value squared of the fft of the input
% Rescaling and computations to calcualte the one sided PSD to be
% consistent with 'periodogram' (You can ignore the following lines)
Power_fft_squared_input_signal = Power_fft_squared_input_signal/(length(in)*fs);
PSD_fft_squared_input_signal = Power_fft_squared_input_signal(1:floor(length(in)/2)+1);
PSD_fft_squared_input_signal(2:ceil(length(in)/2)) = ...
    PSD_fft_squared_input_signal(2:ceil(length(in)/2)) + ...
    flipud(Power_fft_squared_input_signal(floor(length(in)/2)+2:length(in)));
% Ouput signal
Power_fft_squared_output_signal = abs(fft(out)).^2; % Compute magnitude absolute value squared of the fft of the output
% Rescaling and computations to calculate the one sided PSD to be
% consistent with 'periodogram' (You can ignore the following lines)
Power_fft_squared_output_signal = Power_fft_squared_output_signal/(length(out)*fs);
PSD_fft_squared_output_signal = Power_fft_squared_output_signal(1:floor(length(out)/2)+1);
PSD_fft_squared_output_signal(2:ceil(length(out)/2)) = ...
    PSD_fft_squared_output_signal(2:ceil(length(out)/2)) + ...
    flipud(Power_fft_squared_output_signal(floor(length(out)/2)+2:length(out)));


% Plot results
% Input signal
figure; subplot(2,1,1)
plot((0:fs/length(in):fs/2)',pow2db(PSD_fft_squared_input_signal));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)');
title('Input signal.');
% Output signal
subplot(2,1,2)
plot((0:fs/length(out):fs/2),pow2db(PSD_fft_squared_output_signal));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)');
title('Output signal.');
sgtitle('Power Spectral Density for signal+noise');

%% Select input and output signals to compute PSD
% Ideally the output signal should be trimmed such that only periods where
% the signal is active are considered as the PSD assumes stationarity. 
% Else, the PSD will be biased due to the inclusion of the silence.
trim_start = 2*fs;
trim_end = length(out_n)-fs;

in = noise;
out = out_n(trim_start:trim_end);

% ...using the magnitude squared of the frequency spectrum
% Input signal
Power_fft_squared_input_noise = abs(fft(in)).^2; % Compute magnitude absolute value squared of the fft of the input
% Rescaling and computations to calcualte the one sided PSD to be
% consistent with 'periodogram' (You can ignore the following lines)
Power_fft_squared_input_noise = Power_fft_squared_input_noise/(length(in)*fs);
PSD_fft_squared_input_noise = Power_fft_squared_input_noise(1:floor(length(in)/2)+1);
PSD_fft_squared_input_noise(2:ceil(length(in)/2)) = ...
    PSD_fft_squared_input_noise(2:ceil(length(in)/2)) + ...
    flipud(Power_fft_squared_input_noise(floor(length(in)/2)+2:length(in)));
% Ouput signal
Power_fft_squared_output_noise = abs(fft(out)).^2; % Compute magnitude absolute value squared of the fft of the output
% Rescaling and computations to calculate the one sided PSD to be
% consistent with 'periodogram' (You can ignore the following lines)
Power_fft_squared_output_noise = Power_fft_squared_output_noise/(length(out)*fs);
PSD_fft_squared_output_noise = Power_fft_squared_output_noise(1:floor(length(out)/2)+1);
PSD_fft_squared_output_noise(2:ceil(length(out)/2)) = ...
    PSD_fft_squared_output_noise(2:ceil(length(out)/2)) + ...
    flipud(Power_fft_squared_output_noise(floor(length(out)/2)+2:length(out)));


% Plot results
% Input signal
figure; subplot(2,1,1)
plot((0:fs/length(in):fs/2)',pow2db(PSD_fft_squared_input_noise));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)');
title('Input signal.');
% Output signal
subplot(2,1,2)
plot((0:fs/length(out):fs/2),pow2db(PSD_fft_squared_output_noise));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)');
title('Output signal.');
sgtitle('Power Spectral Density for pure noise');

%% Calculate channel capacity 
P_s = PSD_fft_squared_output_signal;
P_n = PSD_fft_squared_output_noise;
bin_length= length(P_s)/K;
Psk = P_s(1:bin_length:end);
Pnk = P_n(1:bin_length:end);

Capacity = (fs/N)*sum(log2(1+Psk./Pnk));
SNR =10^(snr(out_s,out_n)/10);

Capacity2 = (fs/N)*log2(1+SNR);
% Display the result
fprintf('The estimated channel capacity is %.2f bits per second. Capacity2 : %.2f\n', Capacity,Capacity2);

%%
% Typically, the signal power will decrease with distance 
% due to attenuation, while the noise power may vary 
% depending on environmental factors.

% Define specific distances in meters
 distances = [0.01, 0.05, 0.10, 0.30, 0.50,1.8];
% 
 % capacities = [30738.94,29732.98    ,28696.60,18010.10,   15051.00,20167.16];
 % capacities2 = [138.30,123.03    ,132.03,76.24,   55.36,31.07];
 capacities = [82713.12 ,71456.84    ,64208.69,50822.98,   38547.41,20167.16];
 capacities2 = [90.65,61.81   ,46.86 ,20.95,   15.5,6.34];
save channel.mat distances capacities capacities2;

%%
figure;
subplot(2,1,1);
plot(distances,capacities)
xlabel('Distances / m');
ylabel('Channel Capacity / bits per second');
subplot(2,1,2);
plot(distances,capacities2)
xlabel('Distances / m');
ylabel('Channel Capacity / bits per second');


%{
Q1: Frequency response
100 Hz - 12.000 Hz
https://www.trust.com/en/product/21674-primo-desk-microphone-for-pc-and-laptop
31300.63

Q4. channel capacity determines the maximum possible rate for an
information channel 
%}

