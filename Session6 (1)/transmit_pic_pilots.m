%% Cleanup
clear; clc; close all;

%% Parameters.
N = 1024; % Total number of symbols in a single OFDM frame, i.e., the DFT size
Nq= 3;
Lcp = 300; % Cyclic prefix length [samples].
M = 2^Nq; % QAM constellation size.
SNR = 20; % SNR of transmission [dB].
fs = 16000; % Sampling frequency [Hz].
channel = "acoustic" ; % simulation or acoustic
Nswitch = N+Lcp; % The simulated channel changes every Nswitch number of samples.
smoothing_factor = 0.99; % Smoothing factor for simulated channel (see simulate_channel.m)

%% Construct QAM symbol stream.
% Data blocks
[bitStream, imageData, colorMap, imageSize, bitsPerPixel] = imagetobitstream('image.bmp');
qamStream = qam_mod(bitStream,M);
scatterplot(qamStream);
title('tx_qam');

%% Construct train block.
% Channel estimation based on a dummy transmission for bitloading
bitstream_len = (N/4)*Nq; %half of the symbols in a frame will be used for training
train_bits = randi([0 1],bitstream_len,1); % Generate a random vector of bits corresponding to a single OFDM frame
train_block = qam_mod(train_bits,M); % QAM modulate that frame


%% OFDM modulation
[Tx, nbOFDMsymb] = ofdm_mod_pilots(qamStream,N,Lcp,train_block);

%% Transmit OFDM sequence.
if channel == "simulation"
    aligned_Rx = simulate_channel(Tx, Nswitch,'channel_session6.mat',smoothing_factor);
    aligned_Rx = awgn(aligned_Rx,SNR,'measured');
elseif channel == "acoustic"
    t_sync = (0:1/fs:2)';
    f = 1000;
    sync_pulse = sin(2*pi*f*t_sync);

    [simin,nbsecs] = initparams(Tx,fs,sync_pulse); 
   
    sim('recplay');
    Rx = simout.signals.values(:,1);
    aligned_Rx = alignIO(Rx,fs,sync_pulse);
end

%% OFDM Demodulate
[rx_qam, CHANNELS] = ofdm_demod_pilots(aligned_Rx,N,Lcp,length(qamStream),train_block,nbOFDMsymb);
scatterplot(rx_qam);
title('rx_qam');
%% QAM Demodulate
rx_bits = qam_demod(rx_qam,M,length(bitStream));

% %% Bit error rate
 BER = ber(bitStream,rx_bits);


 function [data_seq, CHANNELS] = ofdm_demod_pilots( OFDM_seq, N, Lcp, streamLength, trainblock,nbOFDMsymb)
% OFDM demodulation using pilot tones
% INPUT:
% OFDM_seq      T1X1            Time domain OFDM sequence of length T1 samples.
% N             1X1             Total number of symbols in a single OFDM frame.
% Lcp           1X1             Cyclic prefix length [samples] (you can ignore this until exercise 3.2.4)
% streamLength  1X1             Length of QAM sequence after call to qammod [samples].
% varargin  
% 
% Session 5
% trainblock    T2X1            Training block of T2 QAM symbols (you can
%                               ignore this until exercise 6.1.1)
% nbOFDMsymb    1X1             Number of OFDM frames.
%
% OUTPUT:
% data_seq      T3X1            QAM sequence of T3 symbols.
% CHANNELS      N/2-1XnbOFDMsymbFrequency domain estimated channel for each frame. (
%                               you can ignore this until exercise 5.1.4)   

%% Perform OFDM demodulation

len_frame = N+Lcp;
lenOFDM = length(OFDM_seq);
n_frame = ceil(lenOFDM/len_frame);
lengthZeros = n_frame*len_frame - lenOFDM;
OFDM_seq = [OFDM_seq;zeros(lengthZeros,1)];

% Reshape the received OFDM sequence (serial to parallel conversion)
OFDM_matrix = reshape(OFDM_seq,N+Lcp,[]);
% Remove the cyclic prefix (you can ignore this until exercise 3.2.4)
OFDM_matrix = OFDM_matrix(Lcp+1:end,:);
% Apply fft operation
QAM_matrix = fft(OFDM_matrix,N);
% Remove the redundant parts of QAM_matrix
QAM_matrix = QAM_matrix(2:end/2,:);

data_matrix = zeros(N/4-1,nbOFDMsymb); % Placeholder for data
CHANNELS = zeros(N/4,nbOFDMsymb); % Plaecholder for channels

for pIdx = 1:nbOFDMsymb % Loop across frames
    % Extract packet.
    channelFrame = QAM_matrix(1:2:N/2-1,pIdx);
    
    % Channel estimation by optimal interpolation
     for k=1:N/4
     CHANNELS(k,pIdx) = trainblock(k)\channelFrame(k);
     end
    
    resampled_channel = resample(CHANNELS(:,pIdx),2,1);

    resampled_channel = resampled_channel(1:end-1);
    % Equalization of data frames
    equalized_data = QAM_matrix ./ resampled_channel ;
    data_matrix(:,pIdx) = equalized_data(2:2:N/2-1,pIdx);
end

data_seq = reshape(data_matrix,[],1); % Return data sequence
data_seq = data_seq(1:streamLength);

end





function [OFDM_seq, nbOFDMsymb] = ofdm_mod_pilots(QAM_seq, N, Lcp, trainblock)
% OFDM modulation baed on pilots.
%
% INPUT:
% QAM_seq       T1X1        Sequence containing QAM symbols
% N             1X1         Total number of symbols in a single OFDM frame.
% Lcp           1X1         Cyclic prefix length [samples] (you can ignore this until exercise 3.2.4)
% trainblock    T2X1        Training block of T2 QAM symbols 
%
% OUTPUT:
% data_seq      T3X1        QAM sequence of T3 symbols.
% nbOFDMsymb    1X1         Number of OFDM frames.
%% Extract data

%% parameters

 T1 = length(QAM_seq);
 T2 = length(trainblock);

 length_data_per_frame = N/4-1;
 
 nbOFDMsymb = ceil(T1/length_data_per_frame); % Number of OFDM frames.

 new_length_QAM_seq = nbOFDMsymb*length_data_per_frame;

 QAM_seq = [QAM_seq;zeros(new_length_QAM_seq-T1,1)];

 pilot_indices = 1:2:N/2-1; % odd bins for pilots 128 symbols    
 data_indices  = 2:2:N/2-1; % even bins for datas 127 symbols

%% Construct the OFDM frames

fOFDM_frame = zeros(N/2-1,nbOFDMsymb);

for i_col = 1:nbOFDMsymb
    % Insert pilot tones
    fOFDM_frame(pilot_indices,i_col) = trainblock;

    data_start = 1+(i_col-1)*length_data_per_frame;
    data_end   = i_col*length_data_per_frame;
    
    % Insert data symbols
    fOFDM_frame(data_indices,i_col)  = QAM_seq(data_start:data_end,1);

end
zero_rows = zeros(1,nbOFDMsymb);
fOFDM_frame = [zero_rows;fOFDM_frame;zero_rows;flip(conj(fOFDM_frame))];

% Apply the inverse Fourier transform (IFFT)
OFDM_frame = ifft(fOFDM_frame,N) ;

% Add in the cyclic prefix
OFDM_frame = [OFDM_frame(end-Lcp+1:end,:);OFDM_frame] ;


% Serialize the set of OFDM frames
OFDM_seq = OFDM_frame(:);
end

