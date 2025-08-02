%% Cleanup
    clc;clear; close all;

%% Initialize script parameters
    fs = 16000 ; % Sampling frequency [Hz]
    N = 1024; % Discrete Fourier Transform (DFT) size [Samples] 
    Noverlap = N/2; % Overlap length between subsequent frames in the
    channelLength = 256;
%% Construct signals
    duration = 1; % Duration of the signal in [s]
    sig = wgn(duration*fs,1,0); 

%% Play and record.
    [simin,nbsecs,fs] = initparams(sig,fs);
    sim('recplay');
    out=simout.signals.values(:,1); % Retrieve recorded output
%% Compute and plot the spectrogram
% Input signal
    % sigspec= [zeros(2*fs,1),sig,zeros(fs),1];
    figure;
    subplot(2, 1, 1);                              % First plot for input signal spectrogram
    spectrogram(simin(:,1), hamming(N), Noverlap, N, fs); % Use Hamming window
    title('Generated White Noise Spectrogram');
    % axis([0 duration/4 duration*3/4 duration]);
% Output signal
    subplot(2, 1, 2);                              % Second plot for output signal spectrogram
    spectrogram(out, hamming(N), Noverlap, N, fs); % Use Hamming window
    title('Recorded Generated White Noise Spectrogram');
    sgtitle('Spectrogram of Input and Recorded Output');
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
    grid on;
    title('Generated White Noise, using Welch''s method')
    % Output signal
    subplot(2,2,2)
    plot(fout/1000,mean(pow2db(PSD_Welch_output),2));
    xlabel('Frequency (kHz)');
    ylabel('Power/frequency (dB/Hz)')
    grid on;
    title('Recorded Generated White Noise, using Welch''s method')
    % sgtitle('Power Spectral Density estimate ')
% ...Using Bartlett's method
    % Input signal
   % [s,fin,t,ps1] = spectrogram(in,rectwin(N),0,N,fs);
   [s,fin,t,ps1] = spectrogram(in,rectwin(N),0,N,fs);
    PSD_Bartlett_input = ps1;
    % Output signal
  % [s,fout,t,ps2] = spectrogram(out2,rectwin(N),0,N,fs);
  [s,fout,t,ps2] = spectrogram(out2,rectwin(N),0,N,fs);
    PSD_Bartlett_output = ps2;
    
    % Input signal
    subplot(2,2,3)
    plot(fin/1000,mean(pow2db(PSD_Bartlett_input),2));
    xlabel('Frequency (kHz)');
    ylabel('Power/frequency (dB/Hz)')
    grid on;
    title('Generated White Noise, using Bartlett''s method')
    % Output signal
    subplot(2,2,4)
    plot(fout/1000,mean(pow2db(PSD_Bartlett_output),2));
    xlabel('Frequency (kHz)');
    ylabel('Power/frequency (dB/Hz)')
    grid on;
    title('Recorded Generated White Noise, using Bartlett''s method')
    sgtitle('Power Spectral Density Estimate')
    
%{
%%%%%%%%%%
figure 2 finished
%%%%%%%%%%
%}

%% IR2
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%IR with IR2, ues simout from previous experiment %%%%%%%%%%%%%%%%
%%%%%%%%%%%%plot the time response(simout) and frequency resopense(h)%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Initialize script parameters.
    dftsize = 1024; % Discrete Fourier Transform (DFT) size [Samples] 
    Noverlap = dftsize/2; 
    delay = fs/100; % Positive delay safety margin when aligning input and output [samples]
%% Calculate the impulse response.
     L = channelLength;
     K = duration*fs; %1s
     positiveDelay = K*0.01;
      
     k = positiveDelay;
     out = out(2.25*fs: end);
     yOnset = find(abs(out) > 0.8*max(abs(out)),1,"first") + positiveDelay;    % Determine start of recorded signal [samples]
     y =  out(yOnset-150 : yOnset + K - 1 -150);                                        % Extract the relevant output signal
     matrix_column = [sig(k : end);zeros(k-1,1)];
     matrix_row    = [flip(sig(1 : k));zeros(L-k,1)];
     uMatrix = toeplitz(matrix_column,matrix_row);                             % Toeplitz matrix
     h = uMatrix\y;                                                            % Estimate impulse response
     save('IRest.mat','h');                                                  % Save impulser response

%% Plot IR.
    %% Time domain signal
        figure; subplot(2,1,1)
        plot(h);
        grid on;
        xlabel('Time [samples]')
        ylabel('Impulse response [arb.]')
        title("Time domain Impulse response")
    %% Magnitude response
        subplot(2,1,2)
        fft_order = 4096;
        H = fft(h,4096);
        f = (0:4096-1) * (fs / 4096);                      % Frequency axis
        
        plot(f,mean(pow2db(abs(H)),2));
        xlim([0 fs/2]);                                    % Limit x-axis to Nyquist frequency
        xlabel('Frequency [Hz]');
        ylabel('Magnitude Response [dB]');
        title('Frequency Domain Response');
        grid on; 
        sgtitle('Estimation of the IR Using IR2')

%{
%%%%%%%%%
%figure 3 finished
%%%%%%%%%
%}



%% IR1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%IR with IR1, ues simout from previous experiment%%%%%%%%%%%%%%%%
%%%%%%%%%%%%plot the time response(simout) and frequency resopense(h)%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Initialize script parameters.
    dftsize = 1024; % Discrete Fourier Transform (DFT) size [Samples] 
    Noverlap = dftsize/2; 
 % Create the signal to be played
    t_end = 0.5;
    t_start = -0.5;
    t =(t_start:1/fs:t_end)';% 2 seconds
    impulse = t==0;
    sig = impulse;

%% Play and record.
    % Call to initparams()
    [simin,nbsecs,fs] = initparams(sig,fs);
    % Call to recplay.mdl to play simin and record simout
    sim('recplay');
    % Retrieve recorded output
    out=simout.signals.values(:,1);

%% Calculate the IR by trimming the output
    out_start = find(abs(out) > 0.8*max(abs(out)),1,"first");
    length_ir1 = length(sig)/64;
    out_ir1 = out(out_start - cast(length_ir1*0.2,"uint32") : out_start + cast(length_ir1*0.8,"uint32") - 1);
    h = out_ir1;
    H = fft(h,4096);

%% Plot IR.
% Time domain signal
    figure; subplot(2,1,1)
    t =(0:duration*fs-1)/fs;
    plot(h);
    xlabel('Time [samples]')
    ylabel('Impulse response [arb.]')
    grid on;

% Magnitude response
    subplot(2,1,2)
    plot(f,mean(pow2db(abs(H)),2));
    xlim([0 fs/2]); % limit x-axis
    xlabel('Frequency [Hz]');
    ylabel('Magnitude Response [dB]');
    title('Frequency Domain Response');
    grid on; 
    sgtitle('Impulse Response by IR1');

%% Answers to some questions 
%{
1-2 1.c
    If D = M / 2, the overlap is said to be 50%
    If D = 0, the overlap is said to be 0%. This is the same situation as in the Bartlett's method
    The PSD of Weltch is smoother than the Barlett's as it's has non-zero
    overlap. Meanwhile, the Weltch method can increase the ratio of magnitude 
    between original frequency and harmonics

1-2 2
    There are some harmonics in spectrom, it is clear to see that the PSD
    changes during the process, And the side-band around 400Hz is more.
    Possible way to get rid of this is add a low pass filter at the output
    to filter out the high-frequency components

1-2 3
    the size of DFT can influence the resolution of PSD and spectrogram,
    which look smoother. 

1-2 4
    The difference is some harmonic distortion, maybe due to some delay of
    loudspeaker and some noise

1-2-5
    It is clear to see power at 0Hz
    But also more harmonics and noise

1-2-6

%}