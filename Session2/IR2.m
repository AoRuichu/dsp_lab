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
channelLength = fs/4; % Length of impulse response [samples]
delay = fs/100; % Positive delay safety margin when aligning input and output [samples]

%% Create the signal to be played.
duration = fs/2; % Duration of the signal in [s]
sig = wgn(duration,1,10);  

%% Filter signal -> only to be used for exercise 2.3 (To this end, also copy the content
%% of the current file to a new IR_bandstop.m file)
% filt = fir1();
% sig = fftfilt();

%% Play and record.
% Call to initparams()
[simin,nbsecs,fs] = initparams(sig,fs);
% Call to recplay.mdl to play simin and record simout
sim('recplay');
% Retrieve recorded output
out=simout.signals.values(:,1);

%trim the out by amplitude threshold
% out = out(out>0.005|out<-0.005);


%% Calculate the impulse response.

 L = channelLength;
 K = duration;

 positiveDelay = delay;

 k = delay;
 yOnset = find(abs(out) > 0.005,1,"first")+positiveDelay; % Determine start of recorded signal [samples]
% y = out(out>yOnset|out<-yOnset); 
% Extract the relevant output signal
 y =  out(yOnset : yOnset + K - 1);

 matrix_column = [sig(k : end);zeros(k-1,1)];
 matrix_row    = [flip(sig(1 : k));zeros(channelLength-k,1)];
%  %%
 uMatrix = toeplitz(matrix_column,matrix_row); % Toeplitz matrix
 h = uMatrix\y; % Estimate impulse response

save('channel.mat','h'); % Save impulser response
t =(0:duration-1);
% %% Plot IR.
%% Time domain signal
figure; subplot(2,1,1)
plot(h);
xlabel('Time [samples]')
ylabel('Impulse response [arb.]')
title("Time domain Impulse response")
%% Magnitude response
subplot(2,1,2)
plot(pow2db(abs(h)));
xlabel('Frequency [Hz]')
ylabel('Magnitude response [dB]')
title("Frequency domain Impulse response")
% 
% % Filtered white noise Vs. recorded white noise.
 sig = wgn(length(h),1,0); % Generate white noise signal    
% 
% Convolve the IR with the white noise
 gen_noise = fftfilt(h,sig);          

% 
% Send the white noise across the channel
[simin,nbsecs,fs] = initparams(sig,fs);
sim('recplay');
rec_noise=simout.signals.values(:,1);
figure;
plot(rec_noise);

out_start =find(abs(rec_noise)>0.005,1,"first");
rec_noise = rec_noise(out_start : out_start + length(sig) - 1);
figure;
plot(rec_noise);

% % Spectrogram and PSD plot
% Spectrogram
figure;
subplot(2,1,1)
spectrogram(gen_noise); % Generated white noise
title('Generated white noise.')
subplot(2,1,2)
spectrogram(rec_noise); % Recorded white noise
title('Recorded white noise')


% PSD
Nsig = length(gen_noise);
nSig_sc = floor(Nsig/4.5);

Nrec = length(rec_noise);
nRec_sc = floor(Nrec/4.5);

[s,f,t,ps] = spectrogram(gen_noise,hamming(nSig_sc),Noverlap,dftsize,"psd"); % Generated white noise
[s_r,f_r,t_r,ps_r] = spectrogram(rec_noise,hamming(nRec_sc),Noverlap,dftsize,"psd"); % Recorded white noise

PSD_gen_noise = ps; % Generated white noise PSD
PSD_rec_noise = ps_r; % Recorded white noise PSD (ideally only when the signal is active)

figure;
subplot(2,1,1);
plot(f,pow2db(ps));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)')
title('Generated white noise.')
% Output signal
subplot(2,1,2);
plot(f_r,pow2db(ps_r));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)')
title('Recorded white noise')

% %
% Q1: y[k] = (h*u) [k]
% Q3 does hIR1 similar to hIR2?
% Q4 correspondence between PSD and frequency response?
%   Q5 less attenuation, more random
%   Q6 more attenuation, maybe flatter 
