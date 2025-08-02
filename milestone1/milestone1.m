%% Cleanup
clc;clear; close all;

%% Initialize script parameters
fs = 16000 ; % Sampling frequency [Hz]
N = 2048; % Discrete Fourier Transform (DFT) size [Samples] 
Noverlap = N/2; % Overlap length between subsequent frames in the
% short-time-Fourier-transform (STFT) used to plot the spectrogra [samples]

channelLength = fs/16;
%% Construct signals
duration = 0.5; % Duration of the signal in [s]
sig = wgn(duration*fs,1,100); 

%% Play and record.
% Call to initparams()
[simin,nbsecs,fs] = initparams(sig,fs);
% Call to recplay.mdl to play simin and record simout
sim('recplay');
% Retrieve recorded output
out=simout.signals.values(:,1);
figure;
plot(out)
%% Compute and plot the spectrogram
% Input signal
figure;
subplot(2, 1, 1); % First plot for input signal spectrogram
spectrogram(sig, hamming(N), Noverlap, N, fs, 'yaxis'); % Use Hamming window
title('Generated White Noise Spectrogram');
%colorbar;

% Output signal
subplot(2, 1, 2); % Second plot for output signal spectrogram
spectrogram(out, hamming(N), Noverlap, N, fs, 'yaxis'); % Use Hamming window
title('Recorded Generated White Noise Spectrogram');
sgtitle('Spectrogram of Input and Recorded Output');
%colorbar;

%{
%%%%%%%%%%
figure 1 finished
%%%%%%%%%%
%}

%% Select input and output signals to compute PSD
% Ideally the output signal should be trimmed such that only periods where
% the signal is active are considered as the PSD assumes stationarity. 
% Else, the PSD will be biased due to the inclusion of the silence.

in = sig;

out_start = find(abs(out) > 0.8*max(abs(out)),1,"first");
out2 = out(out_start - length(sig)*0.01 : out_start + length(sig)*0.99 - 1);
%% Compute and plot the power spectral density (PSD)...
% ...Using Welch's method
% Input signal
[s,fin,t,ps1] = spectrogram(in,hamming(N), Noverlap,N,fs);
PSD_Welch_input = ps1;
% Output signal
[s,fout,t,ps2] = spectrogram(out2,hamming(N), Noverlap,N,fs);
PSD_Welch_output = ps2;
% Plot result
% Input signal
figure; subplot(2,2,1)
plot(fin/1000,mean(pow2db(PSD_Welch_input),2));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)')
title('Generated White Noise, using Welch''s method')
% Output signal
subplot(2,2,2)
plot(fout/1000,mean(pow2db(PSD_Welch_output),2));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)')
title('Recorded Generated White Noise, using Welch''s method')
% sgtitle('Power Spectral Density estimate ')
%%
% ...Using Bartlett's method
% Input signal
[s,fin,t,ps1] = spectrogram(in,rectwin(N),0,N,fs);
PSD_Bartlett_input = ps1;
% Output signal
[s,fout,t,ps2] = spectrogram(out2,rectwin(N),0,N,fs);
PSD_Bartlett_output = ps2;

% Input signal
subplot(2,2,3)
plot(fin/1000,mean(pow2db(PSD_Bartlett_input),2));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)')
title('Generated White Noise, using Bartlett''s method')
% Output signal
subplot(2,2,4)
plot(fout/1000,mean(pow2db(PSD_Bartlett_output),2));
xlabel('Frequency (kHz)');
ylabel('Power/frequency (dB/Hz)')
title('Recorded Generated White Noise, using Bartlett''s method')
sgtitle('Power Spectral Density Estimate')

%{
%%%%%%%%%%
figure 2 finished
%%%%%%%%%%
%}


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%IR with IR2, ues simout from previous experiment%%%%%%%%%
%%%%%%%%%%%%plot the time response(simout) and frequency resopense(h)%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Initialize script parameters.
% fs = 16000; % Sampling frequency [Hz]
dftsize = 1024; % Discrete Fourier Transform (DFT) size [Samples] 
% Overlap length between subsequent frames in the
% short-time-Fourier-transform (STFT) [samples]
Noverlap = dftsize/2; 

%L
% channelLength = fs/4; % Length of impulse response [samples]
delay = fs/100; % Positive delay safety margin when aligning input and output [samples]

%% Create the signal to be played.
% duration = fs/2; % Duration of the signal in [s]
% sig = wgn(duration,1,10);  

%% Filter signal -> only to be used for exercise 2.3 (To this end, also copy the content
%% of the current file to a new IR_bandstop.m file)
% filt = fir1();
% sig = fftfilt();

%% Play and record.
% Call to initparams()
% [simin,nbsecs,fs] = initparams(sig,fs);
% % Call to recplay.mdl to play simin and record simout
% sim('recplay');
% % Retrieve recorded output
% out=simout.signals.values(:,1);

%trim the out by amplitude threshold
% out = out(out>0.005|out<-0.005);


%% Calculate the impulse response.

 L = channelLength;
 K = duration*fs;

 positiveDelay = K*0.1;

 k = positiveDelay;
 yOnset = find(abs(out) > 0.8*max(abs(out)),1,"first") + positiveDelay; % Determine start of recorded signal [samples]
 % yOnset = find(abs(out) > 0.8*max(abs(out)),1,"first"); % Determine start of recorded signal [samples]
% y = out(out>yOnset|out<-yOnset); 
% Extract the relevant output signal
 y =  out(yOnset : yOnset + K - 1);

 matrix_column = [sig(k : end);zeros(k-1,1)];
 matrix_row    = [flip(sig(1 : k));zeros(channelLength-k,1)];
%  %%
 uMatrix = toeplitz(matrix_column,matrix_row); % Toeplitz matrix
 h = uMatrix\y; % Estimate impulse response

save('channel.mat','h'); % Save impulser response

% %% Plot IR.
%% Time domain signal
figure; subplot(2,1,1)
plot(h);
xlabel('Time [samples]')
ylabel('Impulse response [arb.]')
title("Time domain Impulse response")
%% Magnitude response
subplot(2,1,2)
fft_order = 4096;
H = fft(h,4096);
f = (0:4096-1) * (fs / 4096); % Frequency axis

plot(f,mean(pow2db(abs(H)),2));
xlim([0 fs/2]); % Limit x-axis to Nyquist frequency
xlabel('Frequency [Hz]');
ylabel('Magnitude Response [dB]');
title('Frequency Domain Response');
grid on; 
sgtitle('Estimation of the IR Using IR2')

%{
%%%%%%%%%%
figure 3 finished
%%%%%%%%%%
%}

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%IR with IR1, ues simout from previous experiment%%%%%%%%%
%%%%%%%%%%%%plot the time response(simout) and frequency resopense(h)%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Initialize script parameters.
% fs = 16000; % Sampling frequency [Hz]
dftsize = 1024; % Discrete Fourier Transform (DFT) size [Samples] 
% Overlap length between subsequent frames in the
% short-time-Fourier-transform (STFT) [samples]
Noverlap = dftsize/2; 

%% Create the signal to be played

t_end = 0.5;
t_start = -0.5;

t =(t_start:1/fs:t_end)';% 2 seconds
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
out_start = find(abs(out) > 0.8*max(abs(out)),1,"first");
length_ir1 = length(sig)/2;
out_ir1 = out(out_start - cast(length_ir1*0.01,"uint32") : out_start + cast(length_ir1*0.99,"uint32") - 1);
% figure;
% plot(out)

%% Calculate the IR by trimming the output
% [max,index] = max(out);
% 
% in = sig;
% tout =(0:1/fs:nbsecs-3)';
h = out_ir1;
H = fft(h,4096);

%% Plot IR.
% Time domain signal
figure; subplot(2,1,1)
t =(0:duration*fs-1)/fs;
plot(h);
xlabel('Time [samples]')
ylabel('Impulse response [arb.]')

% Magnitude response
subplot(2,1,2)
plot(f,mean(pow2db(abs(H)),2));
xlim([0 fs/2]); % limit x-axis
xlabel('Frequency [Hz]');
ylabel('Magnitude Response [dB]');
title('Frequency Domain Response');
grid on; 
sgtitle('Impulse Response by IR1');