function [OFDM_seq, a, b, combined_channel, nbPackets] = ofdm_mod_stereo( QAM_seq, N, Lcp, H, Lt, Ld, trainblock, Equalization)
% Stereo OFDM modulation
% 
% INPUT:
% QAM_seq       T1X1        Sequence containing QAM symbols
% N             1X1         Total number of symbols in a single OFDM frame.
% Lcp           1X1         Cyclic prefix length [samples].
% H             N/2-1X2     Two frequency domain channels for a DFT size of N.
% Lt            1X1         Number of training frames.
% Ld            1X1         Number of data frames.
% trainblock    T2X1        Training block of T2 QAM symbols
% Equalization  String      Equalization mode: If "fixed" (for transmit_pic_stereo_a), training frames are
%                           transmitted first to estimate the channel and
%                           no additional updating of the channel is
%                           performed thereafter as only data frames
%                           follow. If "packet" packet-based equalization should be
%                           used. (for transmit_pic_stereo_b)
% 
% OUTPUT:
% OFDM_seq      T3X2        Two channel time domain OFDM sequence of length T3 samples.
% a             N/2-1X1     Per-bin factor associated with the first stream.
% b             N/2-1X1     Per-bin factor associated with the second stream.
% nbPackets     1X1         Number of packets, where one packet consist of
%                           a training and data frame.

row_QAM_matrix = N/2-1;
column_QAM_matrix = ceil(length(QAM_seq)/row_QAM_matrix);
column_QAM_matrix = ceil(column_QAM_matrix/Ld)*Ld;%for Ld
lengthNew = row_QAM_matrix*column_QAM_matrix;
lengthZeros = lengthNew-length(QAM_seq);
QAM_seq=[QAM_seq;zeros(lengthZeros,1)];
data_matrix = reshape(QAM_seq,row_QAM_matrix,[]);
%% calculate scalars a,b and combined channel
[a,b,combined_channel] = fixed_transmitter_side_beamformer(H);

%% Construct the non-scaled frames according to Equalization type
if Equalization == "fixed"
   % fixed mode, train frame first then data frames
   non_scaled_matrix = [repmat(trainblock,1,Lt),data_matrix];
   nbPackets =2;
elseif Equalization == "packet"
    result = [];
    for i = 1:Ld:size(data_matrix, 2)
    % Append the vector column to the result
    result = [result,repmat(trainblock, 1, Lt), data_matrix(:, i: i + Ld - 1) ];  % Append original column and vector
    end
    nbPackets = column_QAM_matrix/Ld;
    non_scaled_matrix = result;
end

%% Scaling
scaled_matrix_a = a.*non_scaled_matrix;
scaled_matrix_b = b.*non_scaled_matrix;

%% Construct OFDM frames
[~,n_col] = size(scaled_matrix_a);
zero_row = zeros(1,n_col);

%%%%%%%%%% a%%%%%%%%%%%%%%%%%%%%%%%%%%
fOFDM_frame_a = [zero_row; scaled_matrix_a;zero_row;flip(conj(scaled_matrix_a))];
% Apply the inverse Fourier transform (IFFT)
OFDM_frame_a =ifft(fOFDM_frame_a,N);

% Add in the cyclic prefix
OFDM_frame_a = [OFDM_frame_a(end-Lcp + 1:end,:);OFDM_frame_a];

% Serialize the set of OFDM frames
OFDM_seq_a = reshape(OFDM_frame_a,[],1);

%%%%%%%%% b%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fOFDM_frame_b = [zero_row; scaled_matrix_b;zero_row;flip(conj(scaled_matrix_b))];   
% Apply the inverse Fourier transform (IFFT)
OFDM_frame_b =ifft(fOFDM_frame_b,N);

% Add in the cyclic prefix
OFDM_frame_b = [OFDM_frame_b(end-Lcp + 1:end,:);OFDM_frame_b];

% Serialize the set of OFDM frames
OFDM_seq_b = reshape(OFDM_frame_b,[],1);

%% Construct the final OFDM sequences
OFDM_seq = [OFDM_seq_a,OFDM_seq_b];
end

