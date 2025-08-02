% Channel estimation according to the IR2 method

%% Cleanup

clear; clc; close all

%% Initialize script parameters.
fs = 16000; % Sampling frequency [Hz]
dftsize = 256; % Discrete Fourier Transform (DFT) size [Samples] 
% Overlap length between subsequent frames in the
% short-time-Fourier-transform (STFT) [samples]
Noverlap = dftsize/2; 

%L
channelLength = 256; % Length of impulse response [samples]
delay = fs/100; % Positive delay safety margin when aligning input and output [samples]

%% Create the signal to be played.
duration = 1; % Duration of the signal in [s]
sig = wgn(duration*fs,1,0);  

%% Filter signal -> only to be used for exercise 2.3 (To this end, also copy the content of the current file to a new IR_bandstop.m file)
filter_order=50;
f1=700;
f2=3000;
Wn = [f1 f2]/(fs/2);
filt = fir1(filter_order,Wn,'stop');
figure;
freqz(filt,1,512);
sig_filted = fftfilt(filt,sig);

%% Play and record.
% Call to initparams()
[simin,nbsecs,fs] = initparams(sig_filted,fs);
% Call to recplay.mdl to play simin and record simout
sim('recplay');
% Retrieve recorded output
out2=simout.signals.values(:,1);

%% Calculate the impulse response.

 L = channelLength;
 K = duration*fs;

 positiveDelay = K*0.01;

 k = positiveDelay;

 out= out2(2.25*fs:end);
 
 yOnset = find(abs(out) > 0.8*max(out),1,"first") + positiveDelay; % Determine start of recorded signal [samples]
% y = out(out>yOnset|out<-yOnset); 
% Extract the relevant output signal
 y =  out(yOnset-250 : yOnset + K - 1 -250);

 matrix_column = [sig(k : end);zeros(k-1,1)];
 matrix_row    = [flip(sig(1 : k));zeros(channelLength-k,1)];
%  %%
 uMatrix = toeplitz(matrix_column,matrix_row); % Toeplitz matrix
 h = uMatrix\y; % Estimate impulse response

 matrix_column = [sig_filted(k : end);zeros(k-1,1)];
 matrix_row    = [flip(sig_filted(1 : k));zeros(channelLength-k,1)];
%  %%
 uMatrix = toeplitz(matrix_column,matrix_row); % Toeplitz matrix
 h_filted = uMatrix\y; % Estimate impulse response
  
 % h_filted = load("IRest.mat").h; % Estimate impulse response

% %% Plot IR.
%% Time domain signal
figure; subplot(2,1,1)
plot(h);
xlabel('Time [samples]')
ylabel('Impulse response [arb.]')
title("Filtered Time domain Impulse response");
%% Magnitude Response

% Frequency domain response
% Compute the frequency response using FFT
H = fft(h, 4096); % Zero-padding to 2048 points for better frequency resolution
f = (0:4096-1) * (fs / 4096); % Frequency axis
H_filted = fft(h_filted , 4096);


% Magnitude response in dB
subplot(2, 1, 2);
hold on
plot(f, pow2db(abs(H)),'b','DisplayName','With filter'); % Convert magnitude to dB
plot(f, pow2db(abs(H_filted)),'r','DisplayName','without filter'); % Convert magnitude to dB
xlim([0 fs/2]); % Limit x-axis to Nyquist frequency
xlabel('Frequency [Hz]');
ylabel('Magnitude Response [dB]');
title('Filtered Frequency Domain Response');
grid on; % Optional: Add grid for better readability
legend show;
hold off
% Convolve the IR with the white noise
 gen_noise = fftfilt(h,sig);          


%%  Record and play 
% Send the white noise across the channel
[simin,nbsecs,fs] = initparams(sig,fs);
sim('recplay');
rec_noise=simout.signals.values(:,1);
% figure;
% plot(rec_noise);

out_start =find(abs(rec_noise)> 0.8*max(rec_noise),1,"first");
rec_noise = rec_noise(out_start : out_start + length(sig) - 1);

Nsig = length(gen_noise);
nSig_sc = floor(Nsig/4.5);

Nrec = length(rec_noise);
nRec_sc = floor(Nrec/4.5);

%% Spectrogram and PSD plot
% Spectrogram
figure;
subplot(2,1,1)
spectrogram(gen_noise,hamming(nSig_sc),Noverlap,dftsize,fs,'yaxis'); % Generated white noise
title('Spectrogram with BandStop filter (2-3).')
subplot(2,1,2)
spectrogram(rec_noise,hamming(nRec_sc),Noverlap,dftsize,fs,'yaxis'); % Recorded white noise
title('Spectrogram without BandStop filter (2-2).');
sgtitle('Spectrograms');


[s,f,t,ps] = spectrogram(gen_noise,hamming(nSig_sc),Noverlap,dftsize,fs); % Generated white noise
[s_r,f_r,t_r,ps_r] = spectrogram(rec_noise,hamming(nRec_sc),Noverlap,dftsize,fs); % Recorded white noise

% Calculate average PSD over time
avg_PSD_gen_noise = mean(pow2db(ps), 2); % Average across time for generated noise
avg_PSD_rec_noise = mean(pow2db(ps_r), 2); % Average across time for recorded noise

% Plotting in a single figure
figure;
hold on; % Allow multiple plots on the same axes
plot(f, avg_PSD_gen_noise, 'b', 'DisplayName', 'PSD with BandStop filter (2-3) ');
plot(f_r, avg_PSD_rec_noise, 'r', 'DisplayName', ' PSD without BandStop filter (2-2)');
xlabel('Frequency (kHz)');
ylabel('Power/Frequency (dB/Hz)');
grid on;
legend show; % Display legend to distinguish between the two signals
sgtitle('Power Spectrum Density (Average)'); % Overall title for the figure
hold off; % Release hold on the current figure




%%
% Q1: y[k] = (h*u) [k]ss
% Q3 does hIR1 similar to hIR2?
% Q4 correspondence between PSD and frequency response?
%   Q5 less attenuation, more random
%   Q6 more attenuation, maybe flatter 

% Q2-3.1 Yes, as the distance increases, the amplitude of signal decreases
% and faded by the acoustic noise. And finally its hard to find a normal
% impulse response.

