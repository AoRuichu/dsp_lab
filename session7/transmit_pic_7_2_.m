% Transmission of a picture across the channel
%% Cleanup
clear; close all; clc;

%% Parameters
% Exercise session 7: DMT-OFDM transmission with DD LMS channel tracking.
N = 1024; % Total number of symbols in a single OFDM frame, i.e., the DFT size
Lcp = 300; % Cyclic prefix length [samples].
Nq = 3;
M = 2^Nq; % QAM constellation size.
SNR = 20; % SNR of transmission [dB].
Lt = 10; % Number of training frames.
fs = 16000; % Sampling frequency [Hz].
channel = "simulation"; % simulation or acoustic
mu = 0.5; % NLMS stepsize
alpha = 1; % NLMS regularization
Nswitch = (Lt)*(N+Lcp); % The simulated channel changes every Nswitch number of samples.
smoothing_factor = 0.99; % Smoothing factor for simulated channel (see simulate_channel.m)
type = 'NLMS';
% bitloading
ON_OFF_mask = ones(N/2-1,1); % Default all bins to one for regular transmission
BW_usage = 0.8; % Fraction of bins to use for on-off bitloading
bitloading_flag = 1; % If 1 then on-off bitloading is enabled.

%% Sync pulse
t_sync = (0:1/fs:2)';
f = 1000;
sync_pulse = sin(2*pi*f*t_sync);

%% intermediate parameters
length_symbol = N/2-1;

%% Determine bit loading
% Channel estimation.
% Construct train block.
train_bits = randi([0 1],length_symbol*Nq,1); % Generate a random vector of bits
trainblock = qam_mod(train_bits,M); % QAM modulate 

if bitloading_flag
    % sending only trainblock through the channel to estimate channel    
    trainStream = ofdm_mod_train(trainblock,N,Lcp,Lt);
    
    if channel == "simulation"
        aligned_Rx = simulate_channel(trainStream, Nswitch,'channel_session7.mat',smoothing_factor); 
        aligned_Rx = awgn(aligned_Rx,SNR,'measured');
    else
       [simin,nbsecs] = initparams(Tx,fs,sync_pulse);
        sim('recplay');
        Rx = simout.signals.values(:,1);
        aligned_Rx = alignIO(Rx,fs,sync_pulse );
    end
    
    % Compute the channel power    
    [~, CHANNEL_MASK] = ofdm_demod_train(aligned_Rx,N,Lcp,length_symbol,ON_OFF_mask,trainblock,Lt,0,0);

    % Only keep bins of high energy
    H_abs = abs(CHANNEL_MASK);
    col_H = size(H_abs,2);
    number_of_good_bins = round(BW_usage*(N/2-1));
    %% ON_OFF_mask
    for i=1:col_H
        [sort_abs,sort_index] = sort(H_abs(:,i),'descend');%by columns
        
        selected_bins = sort_index(1:number_of_good_bins,:);
        ON_OFF_masks(selected_bins,i)=1;
    end
    
    ON_OFF_mask = sum(ON_OFF_masks,2)==col_H;
end

%% Construct QAM symbol stream.
% Data blocks
[bitStream, imageData, colorMap, imageSize, bitsPerPixel] = imagetobitstream('image.bmp');
qamStream = qam_mod(bitStream,M);
streamLength = length(bitStream);
scatterplot(qamStream);
title('tx_qam');
%% OFDM modulation.
[Tx,~] = ofdm_mod(qamStream,N,Lcp,Lt,trainblock,ON_OFF_mask);

%% Transmit OFDM sequence.
if channel == "simulation"
    aligned_Rx = simulate_channel(Tx, Nswitch,'channel_session7.mat',smoothing_factor);
    aligned_Rx = awgn(aligned_Rx,SNR,'measured');
elseif channel == "acoustic"
    [simin,nbsecs] = initparams(Tx,fs,sync_pulse);
    sim('recplay');
    Rx = simout.signals.values(:,1);
    aligned_Rx = alignIO(Rx,fs,sync_pulse );
end

%% OFDM Demodulate
[rx_qam, CHANNELS] = ofdm_demod(aligned_Rx,N,Lcp,Lt,M,trainblock,ON_OFF_mask,mu,alpha,type);
scatterplot(rx_qam);
title('rx_qam');
%% QAM demodulation.
rx_bits = qam_demod(rx_qam,M,streamLength);

%% Bit error rate
BER = ber( rx_bits,bitStream);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% visual demod     %%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
t_packet = (Lt)*(N+Lcp)/fs; % Duration of one packet [s]
% mask = [0;ones(length(ON_OFF_mask),1);0;(length(ON_OFF_mask),1)];
bit_step = (N/2-1)*Nq;% for one frame
if bitloading_flag 
    ON_OFF_mask2 = [0;ON_OFF_mask;0;flip(ON_OFF_mask)];
    numOfZero = sum(ON_OFF_mask == 0);
    bit_step = (N/2-1 - numOfZero) *Nq;
end

idx = 1;
while 1
    try
        figure(3);
        sgtitle(['Index: ', num2str(idx)]);

        
        subplot(2,2,1);
        channel = CHANNELS(:,idx);
        
        channel_real=  [0; channel;0;flip(conj(channel))];
        h_estimated = ifft(channel_real,N);
        h_estimated = h_estimated(1:N/2-1);
        plot(h_estimated);
        title('Estimated impulse response')
        xlabel('time')
        ylabel('voltage')
        
        subplot(2,2,3);
        f = (0:length(channel_real)-1) * (fs / length(channel_real));  % Frequency axis
        if(bitloading_flag) 
            channel_real =  ON_OFF_mask2.* channel_real;
        end
        plot(f,pow2db(abs(channel_real)));
         xlim([0 fs/2]);
        xlabel('Frequency [Hz]');
        ylabel('Magnitude Response [dB]');
        title('Estimated Channel: Frequency Domain Response');
        grid on; 

        subplot(2,2,2);
        colormap(colorMap); image(imageData); axis image; title('Original image'); % the original image
        
        subplot(2,2,4);
        
        if(idx<length(rx_bits)/(bit_step*Lt))
            bits_index =Lt*idx*bit_step;
            demoded_bitstream = rx_bits(1:bits_index); % the bit stream that is received by the receiver so far
            imageRx = bitstreamtoimage(demoded_bitstream, imageSize, bitsPerPixel);
            colormap(colorMap); image(imageRx); axis image; title(['Received image']); drawnow;
            BER_visual = ber( bitStream(1:bits_index),demoded_bitstream);
            title(num2str(BER_visual));
            drawnow;
        else
            bits_index = length(rx_bits);
            demoded_bitstream = rx_bits(1:bits_index); % the bit stream that is received by the receiver so far
            imageRx = bitstreamtoimage(demoded_bitstream, imageSize, bitsPerPixel);
            colormap(colorMap); image(imageRx); axis image; title(['Received image']); drawnow;
            BER_visual = ber( bitStream(1:bits_index),demoded_bitstream);
            title(num2str(BER_visual));
            drawnow;
            break;
        end
    catch
        break;
    end
    
    pause(t_packet);
    idx = idx + 1;
end


