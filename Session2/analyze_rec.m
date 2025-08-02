% Plays and records signals, which are subsequently analyzed by looking at
% the spectrograms, and the power spectral densities.

%% Cleanup
clear; close all;

%% Initialize script parameters
fs = 16000 ; % Sampling frequency [Hz]
N = 256; % Discrete Fourier Transform (DFT) size [Samples] 
% Overlap length between subsequent frames in the
% short-time-Fourier-transform (STFT) used to plot the spectrogra [samples]
Noverlap = N/2; 

%% Construct signals

f0 = 1500; % Frequency of sinewave [Hz]
t_max=2;
t=0:1/fs:t_max;
sinewave = sin(f0*2*pi*t);
%sinewave = sin(200*2*pi*t)+sin(500*2*pi*t)+sin(1000*2*pi*t)+sin(1500*2*pi*t)+sin(2000*2*pi*t)+sin(4000*2*pi*t)+sin(6000*2*pi*t);
%sinewave = rand(1,fs*t_max);
sig = sinewave(:); 

%% Play and record.
% Call to initparams()
[simin,nbsecs,fs] = initparams(sig,fs);
% Call to recplay.mdl to play simin and record simout
sim('recplay');
% Retrieve recorded output
out=simout.signals.values(:,1);



%% Compute and plot the spectrogram
% Input signal
figure;
subplot(2, 1, 1); % First plot for input signal spectrogram
spectrogram(sig, hamming(N), Noverlap, N, fs); % Use Hamming window
title('Input Signal Spectrogram');
%colorbar;

% Output signal
subplot(2, 1, 2); % Second plot for output signal spectrogram
spectrogram(out, hamming(N), Noverlap, N, fs); % Use Hamming window
title('Output Signal Spectrogram');
%colorbar;

%% Select input and output signals to compute PSD
% Ideally the output signal should be trimmed such that only periods where
% the signal is active are considered as the PSD assumes stationarity. 
% Else, the PSD will be biased due to the inclusion of the silence.
trim_start = 2*fs;
trim_end = length(out)-fs;

in = sig;

figure;
plot(out);
out = out(trim_start:trim_end);
out_start = find(abs(out) > 0.8*max(abs(out)),1,"first");
out = out(out_start:end);


%% Compute and plot the power spectral density (PSD)...
% ...Using Welch's method
% Input signal
[s,fin,t,ps1] = spectrogram(in,hamming(N), Noverlap,N,fs);
PSD_Welch_input = ps1;
% Output signal
[s,fout,t,ps2] = spectrogram(out,hamming(N), Noverlap,N,fs);
PSD_Welch_output = ps2;
% Plot result
% Input signal
figure; subplot(2,1,1)
plot(fin/1000,pow2db(PSD_Welch_input));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)')
title('Input signal.')
% Output signal
subplot(2,1,2)
plot(fout/1000,pow2db(PSD_Welch_output));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)')
title('Output signal.')
sgtitle('Power Spectral Density estimate using Welch''s method')
%%
% ...Using Bartlett's method
% Input signal
[s,fin,t,ps1] = spectrogram(in,rectwin(N),0,N,fs);
PSD_Bartlett_input = ps1;
% Output signal
[s,fout,t,ps2] = spectrogram(out,rectwin(N),0,N,fs);
PSD_Bartlett_output = ps2;

% Input signal
figure; subplot(2,1,1)
plot(fin/1000,pow2db(PSD_Bartlett_input));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)')
title('Input signal.') 
% Output signal
subplot(2,1,2)
plot(fout/1000,pow2db(PSD_Bartlett_output));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)')
title('Output signal.')
sgtitle('Power Spectral Density estimate using Bartlett''s method')
%%
% ...using the magnitude squared of the frequency spectrum
% Input signal
Power_fft_squared_input = abs(fft(in)).^2; % Compute magnitude absolute value squared of the fft of the input
% Rescaling and computations to calcualte the one sided PSD to be
% consistent with 'periodogram' (You can ignore the following lines)
Power_fft_squared_input = Power_fft_squared_input/(length(in)*fs);
PSD_fft_squared_input = Power_fft_squared_input(1:floor(length(in)/2)+1);
PSD_fft_squared_input(2:ceil(length(in)/2)) = ...
    PSD_fft_squared_input(2:ceil(length(in)/2)) + ...
    flipud(Power_fft_squared_input(floor(length(in)/2)+2:length(in)));
% Ouput signal
Power_fft_squared_output = abs(fft(out)).^2; % Compute magnitude absolute value squared of the fft of the output
% Rescaling and computations to calculate the one sided PSD to be
% consistent with 'periodogram' (You can ignore the following lines)
Power_fft_squared_output = Power_fft_squared_output/(length(out)*fs);
PSD_fft_squared_output = Power_fft_squared_output(1:floor(length(out)/2)+1);
PSD_fft_squared_output(2:ceil(length(out)/2)) = ...
    PSD_fft_squared_output(2:ceil(length(out)/2)) + ...
    flipud(Power_fft_squared_output(floor(length(out)/2)+2:length(out)));


% Plot results
% Input signal
figure; subplot(2,1,1)
plot((0:fs/length(in):fs/2)',pow2db(PSD_fft_squared_input));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)');
title('Input signal.');
% Output signal
subplot(2,1,2)
plot((0:fs/length(out):fs/2),pow2db(PSD_fft_squared_output));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)');
title('Output signal.');
sgtitle('Power Spectral Density estimate using the magnitude squared of the frequency spectrum');