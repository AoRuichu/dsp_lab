% Transmission of a picture across the channel
%% Cleanup
clear; close all; clc;
%{
1024, M = 16, L = 300, Lt = 5, Ld = 5, BWusage = 60%, SNR = 15dB,
Nswitch = (Lt + Ld)(N + L), and smoothing f actor = 0.99 you should
expect BER of around 0.01.
%}
%% Parameters.
N = 1024; % Total number of symbols in a single OFDM frame, i.e., the DFT size
Lcp = 300; % Cyclic prefix length [samples].
Nq = 4;
M = 2^Nq; %  constellation size.
SNR = 15; % SNR of transmission [dB].
Lt = 5; % Number of training frames.
Ld = 5; % Number of data frames.
fs = 16000; % Sampling frequency [Hz].
%channel = "simulation"; % acoustic or simulation
channel = "acoustic"; % acoustic or simulation

% Bitloading
ON_OFF_mask = ones(N/2-1,1); % Default all bins to one for regular transmission
bitloading_flag = 1; % If 1 then on-off/adaptive bitloading is enabled.
% bitloading_flag = 0; % If 1 then on-off/adaptive bitloading is enabled.
%bitloading_type = "on-off" ; % on-off or adaptive 
 bitloading_type = "adaptive" ; % on-off or adaptive 
BW_usage = 0.6; % Fraction of bins to use for on-off bitloading
Nswitch = (Lt+Ld)*(N+Lcp); % The simulated channel changes every Nswitch number of samples.
smoothing_factor = 0.99; % Smoothing factor for simulated channel (see simulate_channel.m)

%% Determine bit loading
% Channel estimation based on a dummy transmission for bitloading
bitstream_len = (N/2-1)*Nq;
train_bits = randi([0 1],bitstream_len,1); % Generate a random vector of bits corresponding to a single OFDM frame
% train_check = repmat(train_bits,Lt,1);
train_block = qam_mod(train_bits,M); % QAM modulate that frame
% train_stream = repmat(train_block,Lt,1); % Repeat the training QAM frame
% Tx = ofdm_mod(train_stream, N, Lcp); % OFDM modulate the QAM stream %length = 100(N+Lcp)

%% sync pulse
    t_sync = (0:1/fs:2)';
    f = 1000;
    sync_pulse = sin(2*pi*f*t_sync);

if bitloading_flag
    % OFDM modulation of the trainblock
    [trainStream, nbPackets] = ofdm_mod(repmat(train_block,Ld,1),N,Lcp,ON_OFF_mask,Lt,Ld,train_block );

    % Dummy transmission
    if channel == "simulation"
        aligned_Rx = simulate_channel(trainStream, Nswitch,'channel_session6.mat',smoothing_factor);
        aligned_Rx = awgn(aligned_Rx,SNR,'measured');
    else
       [simin,nbsecs] = initparams(trainStream,fs,sync_pulse);
       
        sim('recplay');
        Rx = simout.signals.values(:,1);
        aligned_Rx = alignIO(Rx, fs, sync_pulse);

       
    end

    % Extract the estimated channels
    [~, CHANNELS] = ofdm_demod(aligned_Rx, N,Lcp, length(train_block), ON_OFF_mask, train_block, Lt, Ld, nbPackets);

    if bitloading_type == "on-off"
        % Only keep bins of high energy
       
        %% Select good frequency bins

    H_abs = abs(CHANNELS);
    % H_abs = H_abs(1:N/2-1,:);
    col_H = size(H_abs,2);
    number_of_good_bins = round(BW_usage*(N/2-1));
    ON_OFF_masks = zeros(N/2-1,nbPackets);
    %% ON_OFF_mask
    for i=1:col_H
        [sort_abs,sort_index] = sort(H_abs(:,i),'descend');%by columns
        
        selected_bins = sort_index(1:number_of_good_bins,:);
        ON_OFF_masks(selected_bins,i)=1;
    end
    
    ON_OFF_mask = sum(ON_OFF_masks,2)==col_H;
    sum(ON_OFF_mask)
    
    
    elseif bitloading_type == "adaptive"
        %% tau 
        tau= 10;
        % b=[];
        % SNR_bin =[];
        
        H_abs = abs(CHANNELS);
        H_abs = H_abs(1:N/2-1);
        
        Channel_Power= sum(H_abs.^2)/(N/2-1);
        SNR_bin = db2pow(SNR)*(H_abs.^2)/Channel_Power;
        b = log2(1+SNR_bin./tau);
        b(b<1) = 0;
        b = round(b);

             
        M = 2.^b; % Constellation sizes
    end
end

%% Construct QAM symbol stream.
% Data blocks
[bitStream, imageData, colorMap, imageSize, bitsPerPixel] = imagetobitstream('image.bmp');
if (bitloading_type == "adaptive") && (bitloading_flag)
    qamStream = qam_mod_adaptive_s6(bitStream,M,b);
else
    qamStream = qam_mod(bitStream,M);
end

scatterplot(qamStream);
title('tx_qam');
len_qamStream = length(qamStream);
%% OFDM modulation
[ Tx, nbPackets ] = ofdm_mod(qamStream,N,Lcp,ON_OFF_mask,Lt,Ld,train_block );

%% Transmit OFDM sequence.
if channel == "simulation"
    aligned_Rx = simulate_channel(Tx, Nswitch,'channel_session6.mat',smoothing_factor);
    aligned_Rx = awgn(aligned_Rx,SNR,'measured');
elseif channel == "acoustic"

    [simin,nbsecs] = initparams(Tx,fs,sync_pulse);
   
    sim('recplay');
    Rx = simout.signals.values(:,1);
    aligned_Rx = alignIO(Rx, fs, sync_pulse);

    
end

%% OFDM Demodulate
[rx_qam, CHANNELS] = ofdm_demod(aligned_Rx, N,Lcp, len_qamStream, ON_OFF_mask, train_block, Lt, Ld, nbPackets);

scatterplot(rx_qam);
title('rx_qam');
%% QAM Demodulate

if (bitloading_type == "adaptive") && (bitloading_flag)
    rx_bits = qam_demod_adaptive_s6(rx_qam,M,length(b),length(bitStream));
else
    rx_bits = qam_demod(rx_qam,M,length(bitStream));
end
%% Bit error rate
BER = ber( rx_bits,bitStream);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% visual demod     %%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
t_packet = (Lt+Ld)*(N+Lcp)/fs; % Duration of one packet [s]
% mask = [0;ones(length(ON_OFF_mask),1);0;(length(ON_OFF_mask),1)];
bit_step = (N/2-1)*Nq;
if bitloading_flag 
    if(bitloading_type == "on-off")
        ON_OFF_mask2 = [0;ON_OFF_mask;0;flip(ON_OFF_mask)];
        numOfZero = sum(ON_OFF_mask == 0);
        bit_step = (N/2-1 - numOfZero) *Nq;
    else 
        bit_step = sum(b);
    end
end

idx = 1;
while 1
    try
        figure(1);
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
        if(bitloading_flag) && (bitloading_type == "on-off")
        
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
        
        if(idx<nbPackets)
            bits_index =Ld*idx*bit_step;
            demoded_bitstream = rx_bits(1:bits_index); % the bit stream that is received by the receiver so far
        else
            bits_index = length(rx_bits);
            demoded_bitstream = rx_bits(1:bits_index); % the bit stream that is received by the receiver so far
        end
        imageRx = bitstreamtoimage(demoded_bitstream, imageSize, bitsPerPixel);
        colormap(colorMap); image(imageRx); axis image; title(['Received image']); drawnow;
        title(num2str(bits_index));
        drawnow;

        
    catch
        break;
    end
    
    pause(t_packet);
    idx = idx + 1;
end