% Channel estimation according to the IR1 method
%‘the response of the system when applying an impulse at the input’
%% Cleanup
clear; clc; close all;

%% Initialize script parameters.
fs = 16000; % Sampling frequency [Hz]
dftsize = 1024; % Discrete Fourier Transform (DFT) size [Samples] 
% Overlap length between subsequent frames in the
% short-time-Fourier-transform (STFT) [samples]
Noverlap = dftsize/2; 

%% Create the signal to be played

t_end = 1;
t_start = -1;
f0 = 2500;
t =(t_start:1/f0:t_end)';% 2 seconds

% sig = [];
impulse = t==0;
% plot(t,impulse)
sig = impulse;

%% Play and record.
% Call to initparams()
[simin,nbsecs,fs] = initparams(sig,fs);
% Call to recplay.mdl to play simin and record simout
sim('recplay');
% Retrieve recorded output
out=simout.signals.values(:,1);
%   test
% figure;
% plot(out)

%% Calculate the IR by trimming the output
% [max,index] = max(out);
% 
% in = sig;
% tout =(0:1/fs:nbsecs-3)';
out = out(2*fs:end);
out_start =find(abs(out)>0.8*max(out),1,"first");
h = out(out_start : out_start + length(sig) - 1);
% test
 figure;
 plot(h)
%% Plot IR.
% Time domain signal
figure; subplot(2,1,1)
plot((t+1)*fs,h);
xlabel('Time [samples]')
ylabel('Impulse response [arb.]')
% Magnitude response
subplot(2,1,2)
plot(pow2db(abs(h)));
xlabel('Frequency [Hz]')
ylabel('Magnitude response [dB]')

%% Filtered white noise Vs. recorded white noise.
sig = wgn(length(h),1,0); % Generate white noise signal    

% Convolve the IR with the white noise
gen_noise = fftfilt(h,sig);                  

% Send the white noise across the channel
[simin,nbsecs,fs] = initparams(sig,fs);
sim('recplay');
rec_noise=simout.signals.values(:,1);
figure;
plot(rec_noise);

%trim the recorded noise

out_start =find(abs(rec_noise)>0.005,1,"first");
rec_noise = rec_noise(out_start : out_start + length(sig) - 1);
figure;
plot(rec_noise);

%% Spectrogram and PSD plot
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


%%
% QA
% 2: about 3.3126-3
%  3: echo many pulses, the first one is the largest
% 4. sample frequency