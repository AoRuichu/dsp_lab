% Transmission of a picture across the channel
%% Cleanup
clear; close all; clc;

%% Parameters.
N = 1024; % Total number of symbols in a single OFDM frame, i.e., the DFT size
Lcp = 300; % Cyclic prefix length [samples].
Nq = 4;
M = 2^Nq; %  constellation size.
SNR = 15; % SNR of transmission [dB].
Lt = 5; % Number of training frames.
Ld = 5; % Number of data frames.
fs = 16000; % Sampling frequency [Hz].
channel = "simulation"; % acoustic or simulation
% channel = "acoustic"; % acoustic or simulation

% Bitloading
ON_OFF_mask = ones(N/2-1,1); % Default all bins to one for regular transmission
bitloading_flag = 1; % If 1 then on-off/adaptive bitloading is enabled.
% bitloading_flag = 0; % If 1 then on-off/adaptive bitloading is enabled.
bitloading_type = "on-off" ; % on-off or adaptive 
%bitloading_type = "adaptive" ; % on-off or adaptive 
BW_usage = 1; % Fraction of bins to use for on-off bitloading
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



if bitloading_flag
    % OFDM modulation of the trainblock
    [train_Tx, nbPackets] = ofdm_mod(repmat(train_block,10,1),N,Lcp,ON_OFF_mask,Lt,Ld,train_block );

    % Dummy transmission
    if channel == "simulation"
        aligned_Rx = simulate_channel(train_Tx, Nswitch,'channel_session6.mat',smoothing_factor);
        aligned_Rx = awgn(aligned_Rx,SNR,'measured');
    else
        [simin,nbsecs] = initparams(train_blcok,fs);
        size(simin)
        sim('recplay');
        Rx = simout.signals.values(:,1);
        aligned_Rx = alignIO();
    end

    % Extract the estimated channels
    [~, CHANNELS] = ofdm_demod(aligned_Rx, N,Lcp, length(train_block), ON_OFF_mask, train_block, Lt, Ld, nbPackets);

    if bitloading_type == "on-off"
        % Only keep bins of high energy
       
        %% Select good frequency bins
    H_abs_1 = abs(CHANNELS(:,1));
    H_abs_2 = abs(CHANNELS(:,2));

    col_H = size(H_abs_1);

    [sort_abs_1,sort_index_1] = sort(H_abs_1,'descend');%by columns
    [sort_abs_2,sort_index_2] = sort(H_abs_2,'descend');%by columns

    number_of_good_bins = round(BW_usage*(N/2-1));

    selected_bins_1 = sort_index_1(1:number_of_good_bins,:);
    selected_bins_2 = sort_index_2(1:number_of_good_bins,:);
  
    
    %% ON_OFF_mask
    ON_OFF_mask_1 = zeros(N/2-1,nbPackets);
    ON_OFF_mask_1(selected_bins_1)=1;
    ON_OFF_mask_2 = zeros(N/2-1,nbPackets);
    ON_OFF_mask_2(selected_bins_2)=1;

    ON_OFF_mask = [ON_OFF_mask_1;ON_OFF_mask_2];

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
    [simin,nbsecs] = initparams(Tx,fs);
    sim('recplay');
    Rx = simout.signals.values(:,1);
    aligned_Rx = alignIO( );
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