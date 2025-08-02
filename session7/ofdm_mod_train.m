
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%  ofdm_mod %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ OFDM_seq] = ofdm_mod_train( QAM_seq, N, Lcp, Lt)
% OFDM modulation
%
% INPUT:
% QAM_seq       T1X1        Sequence containing QAM symbols
% N             1X1         Total number of symbols in a single OFDM
%                           1 symbol per N samples of the carrier
% frame.% N element in 1 frame
% Lcp           1X1         Cyclic prefix length [samples] (you can ignore this until exercise 3.2.4)
% varargin
% 
% Session 4 and 5
% ON_OFF_mask   (N/2-1)X1   Mask denoting the bins to use in range (X_1...X_(N/2-1)) with a 1 denothing
%                           that a bin should be used and a 0 denoting that a bin should not be used.
%                           (you can ignore this until exercise 4.3)
%
% Session 6
% ON_OFF_mask   (N/2-1)X1   Mask denoting the bins to use in range (X_1...X_(N/2-1)) with a 1 denothing
%                           that a bin should be used and a 0 denoting that a bin should not be used.
%                           (you can ignore this until exercise 4.3)
% Lt            1X1         Number of training frames (you can ignore this
%                           until exercise 6.1.1)
% Ld            1X1         Number of data frames (you can ignore this
%                           until exercise 6.1.1)
% trainblock    T2X1        Training block of T2 QAM symbols (you can
%                           ignore this until exercise 6.1.1)
% Session 7
% Lt            1X1         Number of training frames 
% trainblock    T2X1        Training block of T2 QAM symbols
% ON_OFF_mask   (N/2-1)X1   Mask denoting the bins to use in range (X_1...X_(N/2-1)) with a 1 denothing
%                           that a bin should be used and a 0 denoting that a bin should not be used.
%
% OUTPUT:
% OFDM_seq      T3X1        Time domain OFDM sequence of length T3 samples.
% nbPackets     1X1         Number of packets, where one packet consist of
%                           a training and data frame. (you can ignore 
%                           this until exercise 6.1.1)

%% Extract data

%% Construct the OFDM sequence
% Put the QAM symbols into matrix of N/2-1 rows
row_QAM_matrix = (N/2-1);

%% Repeat Lt frames
QAM_seq = repmat(QAM_seq,Lt,1);

%% Construct QAM Matrix
column_QAM_matrix = ceil(length(QAM_seq)/row_QAM_matrix);
lengthNew = row_QAM_matrix*column_QAM_matrix;
lengthZeros = lengthNew-length(QAM_seq);
QAM_seq=[QAM_seq;zeros(lengthZeros,1)];
QAM_matrix = reshape(QAM_seq,row_QAM_matrix,[]);

%% Construct the OFDM frames according to Figure 2 in session 3

[~,n_col] = size(QAM_matrix);
zero_row = zeros(1,n_col);
fOFDM_frame = [zero_row; QAM_matrix;zero_row;flip(conj(QAM_matrix))];

% Apply the inverse Fourier transform (IFFT)
OFDM_frame =ifft(fOFDM_frame,N);

% Add in the cyclic prefix
OFDM_frame = [OFDM_frame(end-Lcp + 1:end,:);OFDM_frame];

% Serialize the set of OFDM frames
OFDM_seq = reshape(OFDM_frame,[],1);

end
