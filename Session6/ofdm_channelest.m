% Training frames for channel estimation and equalization 
%% Cleanup
clear; clc; close all;

%% Parameters
fs = 16000; % Sampling frequency [Hz]
N = 512; % Total number of symbols in a single OFDM frame, i.e., the DFT size
Lcp = N; % Cyclic prefix length [samples]
Nq = 2;
M = 2^Nq; % QAM constellation size
SNR = Inf; % SNR of transmission [dB]
accoustic_transmission = 1; % If 1 acoustic transmission occurs, if 0 a simulated transmission.
bitstream_len = (N/2-1)*Nq;

%% Construct train block.
train_bits = randi([0 1],bitstream_len,1); % Generate a random vector of bits corresponding to a single OFDM frame
train_check = repmat(train_bits,100,1);
train_block = qam_mod(train_bits,M); % QAM modulate that frame
train_stream = repmat(train_block,100,1); % Repeat the training QAM frame
Tx = ofdm_mod(train_stream, N, Lcp); % OFDM modulate the QAM stream %length = 100(N+Lcp)

%% Sync_Pulse
t_sync = (0:1/fs:2)';
f = 1000;
sync_pulse = sin(2*pi*f*t_sync);

%% Transmit train block.
if ~accoustic_transmission % Exercise 5.1
    ch = load('channel_session5.mat');
    h= ch.h;
    h =[h;zeros(N/2-1-length(h),1)];
    aligned_Rx = fftfilt(h,Tx,N);
    aligned_Rx = awgn(aligned_Rx,SNR);
 else % Exercise 5.2
    [simin,nbsecs,fs] = initparams(Tx,fs,sync_pulse);
    sim('recplay');
    Rx = simout.signals.values(:,1);
    aligned_Rx = alignIO(Rx,fs); % Align input and output
    aligned_Rx = awgn(aligned_Rx,SNR);
end

%% OFDM Demodulate
[rx_qam_stream,channel] = ofdm_demod(aligned_Rx,N,Lcp,length(train_stream),0, train_block);

%% QAM Demodulate
rx_bits = qam_demod(rx_qam_stream,M,length(train_check));

%% BER
BER = ber(rx_bits,train_check);

%% Plot (real and) estimated channel.
if ~accoustic_transmission
    H= fft(h,N/2-1);
    
    figure;
    subplot(2,1,1)
    plot(h);
    title('Real impulse response')
    xlabel('time')
    ylabel('voltage')
    subplot(2,1,2)
    f = (0:length(H)-1) * (fs / length(H));                      % Frequency axis
    plot(f,abs(H));                            
    xlabel('Frequency [Hz]');
    ylabel('Magnitude Response [dB]');
    title('Real Channel: Frequency Domain Response');
    grid on; 

end

    figure;
    subplot(2,1,1)   
    channel_real=  [0; channel;0;flip(conj(channel))];
    h_estimated = ifft(channel_real,N);
    h_estimated = h_estimated(1:N/2-1);
    plot(h_estimated);
    title('Estimated impulse response')
    xlabel('time')
    ylabel('voltage')
    subplot(2,1,2)
    f = (0:length(channel_real)-1) * (fs / length(channel_real));                      % Frequency axis
    plot(f,abs(channel_real));
    xlim([0 fs/2]);
    xlabel('Frequency [Hz]');
    ylabel('Magnitude Response [dB]');
    title('Estimated Channel: Frequency Domain Response');
    grid on; 


    %{
    
    change QAM size, not much change

fs smaller, worse. fs high, good

N high, good. N small, shape not good

%% Small N , better BER
    Trade off between accuracy and speed. Lower N , the faster one frame is
    transmitted, the channel is more unlikely to change. So the ber will
    decrease. (Because there are always 100 frames to transimit). And only
    the first frame is always right. 

    %}