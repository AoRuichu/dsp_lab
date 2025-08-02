function [ CHANNELS ] = ofdm_channel_est( OFDM_seq, N, Lcp, trainblock, Lt )
% Stereo OFDM channel estimation
% 
% INPUT:
% QAM_seq       T1X1        Sequence containing QAM symbols
% N             1X1         Total number of symbols in a single OFDM frame.
% Lcp           1X1         Cyclic prefix length [samples]
% trainblock    T2X1        Training block of T2 QAM symbols
% Lt            1X1         Number of training frames
% 
% OUTPUT:
% CHANNELS      N/2-1X2     Two channel frequency transformed estimated channels

% Reshape the received OFDM sequence (serial to parallel conversion)
len_frame = N+Lcp;
lenOFDM = length(OFDM_seq);
n_frame = ceil(lenOFDM/len_frame);
lengthZeros = n_frame*len_frame - lenOFDM;
OFDM_seq = [OFDM_seq;zeros(lengthZeros,1)];
OFDM_matrix = reshape(OFDM_seq,len_frame,[]);

% Remove the cyclic prefix
OFDM_matrix = OFDM_matrix(Lcp+1:end,:);

% Apply fft operation
QAM_matrix = fft(OFDM_matrix,N);

% Remove the redundant parts of QAM_matrix
%Received Train frames from h1
QAM_matrix1 =  QAM_matrix(2:end/2,1:end/2);
%Received Train frames from h2
QAM_matrix2 =  QAM_matrix(2:end/2,end/2+1:end);

Tx_train = repmat(trainblock,1,Lt);
% Channel estimation
CHANNELS1 = zeros(N/2-1,1);
channels1 = zeros(N/2-1,Lt);
CHANNELS2 = zeros(N/2-1,1);
channels2 = zeros(N/2-1,Lt);

for n = 1:N/2-1
    for j =1:Lt
        channels1(n,j) = QAM_matrix1(n,j)./Tx_train(n,j);
        channels2(n,j) = QAM_matrix2(n,j)./Tx_train(n,j);
    end
end

CHANNELS1 = mean(channels1,2);
CHANNELS2 = mean(channels2,2);
% Concatenate CHANNELS1 and CHANNELS2
CHANNELS = [CHANNELS1,CHANNELS2];
symmetric_CHANNEL = [zeros(1,2);CHANNELS;zeros(1,2);zeros(1,2);flip(conj(CHANNELS))];
channels = ifft(symmetric_CHANNEL,N); % Time domain channels
CHANNELS = fft(channels,N);
CHANNELS = CHANNELS(2:end/2,:);
end

