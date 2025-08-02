
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%  ofdm_demod %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ data_seq, CHANNELS ] = ofdm_demod( OFDM_seq, N, Lcp, varargin )
% OFDM demodulation
%
% INPUT:
% OFDM_seq      T1X1            Time domain OFDM sequence of length T1 samples.
% N             1X1             Total number of symbols in a single OFDM frame.
% Lcp           1X1             Cyclic prefix length [samples] (you can ignore this until exercise 3.2.4)
% varargin  
% For Session 3 
% empty
%
% For Session 4
% streamLength  1X1             Length of QAM sequence after call to qammod [samples].
% channel       T2X1            Impulse response of channel.
% ON_OFF_mask   (N/2-1)X1       Mask denoting the bins to use in range (X_1...X_(N/2-1)) with a 1 denothing
%                               that a bin should be used and a 0 denoting that a bin should not be used.
%                               (you can ignore this until exercise 4.3)
% equalization  1X1             If 1 channel equalization is performed, if 0 no
%                               channel equalization is performed.
%
% For session 5
% streamLength  1X1             Length of QAM sequence after call to qammod [samples].
% ON_OFF_mask   (N/2-1)X1       Mask denoting the bins to use in range (X_1...X_(N/2-1)) with a 1 denothing
%                               that a bin should be used and a 0 denoting that a bin should not be used.
%                               (you can ignore this until exercise 4.3)
% trainblock    T3X1            Training block of T3 QAM symbols (you can
%                               ignore this until exercise 6.1.1)
%
% For Session 6
% streamLength  1X1             Length of QAM sequence after call to qammod [samples].
% ON_OFF_mask   (N/2-1)X1       Mask denoting the bins to use in range (X_1...X_(N/2-1)) with a 1 denothing
%                               that a bin should be used and a 0 denoting that a bin should not be used.
%                               (you can ignore this until exercise 4.3)
% trainblock    T3X1            Training block of T3 QAM symbols (you can
%                               ignore this until exercise 6.1.1)
% Lt            1X1             Number of training frames (you can ignore this
%                               until exercise 6.1.1)
% Ld            1X1             Number of data frames (you can ignore this
%                               until exercise 6.1.1)
% nbPackets     1X1             Number of packets, where one packet consist of
%                               a training and data frame. (you can ignore 
%                               this until exercise 6.1.1)
% Session 7
% Lt            1X1             Number of training frames
% M             1X1             QAM-ary constellation size
% trainblock    T3X1            Training block of T3 QAM symbols
% ON_OFF_mask   (N/2-1)X1       Mask denoting the bins to use in range (X_1...X_(N/2-1)) with a 1 denothing
%                               that a bin should be used and a 0 denoting that a bin should not be used.
% mu            1X1             Adaptive filter stepsize
% alpha         1X1             Adaptive filter regularisation factor
% type          1X1             Adaptive filter type (supported: 'NLMS')
%
% OUTPUT:
% data_seq      T4X1            QAM sequence of T4 symbols.
% CHANNELS      N/2-1XP         Frequency domain estiamted channel with P either nbPackets or 1. (
%                               you can ignore this until exercise 5.1.4)    

%% Extract input arguments
if nargin == 7 % Session 4
    streamLength = varargin{1};
    channel = varargin{2};
    ON_OFF_mask = varargin{3};
    equalization = varargin{4};
elseif nargin == 6 % Session 5
    streamLength = varargin{1};
    ON_OFF_mask = varargin{2};
    trainblock = varargin{3};
elseif nargin == 9 % Session 6
    streamLength = varargin{1};
    ON_OFF_mask = varargin{2};
    trainblock = varargin{3};
    Lt = varargin{4};
    Ld = varargin{5};
    nbPackets = varargin{6};
elseif nargin == 10 % Session 7
    Lt = varargin{1};
    M = varargin{2};
    trainblock = varargin{3};
    ON_OFF_mask = varargin{4};
    mu = varargin{5};
    alpha = varargin{6};
    type = varargin{7};
end

%% Perform OFDM demodulation
% Reshape the received OFDM sequence (serial to parallel conversion)
len_frame = N+Lcp;
lenOFDM = length(OFDM_seq);
n_frame = ceil(lenOFDM/len_frame);
lengthZeros = n_frame*len_frame - lenOFDM;
OFDM_seq = [OFDM_seq;zeros(lengthZeros,1)];
OFDM_matrix = reshape(OFDM_seq,len_frame,[]);

% Remove the cyclic prefix (you can ignore this until exercise 3.2.4)
OFDM_matrix = OFDM_matrix(Lcp+1:end,:);

% Apply fft operation
QAM_matrix = fft(OFDM_matrix,N);

% Remove the redundant parts of QAM_matrix
QAM_matrix = QAM_matrix(2:end/2,:);%half
%% get training blocks after channel
result = [];
len_packet = Ld+Lt;
len_qam_needed = nbPackets* len_packet;
%train
cols_train = 1:len_packet:len_qam_needed; 
for i=0:Lt-1
    result = [result,cols_train+i];
end
result = sort(result);

trainblock_after_channel = QAM_matrix(:,result);
% data
result = [];
cols = 1+Lt:len_packet:len_qam_needed;
for i=0:Ld-1
    result = [result,cols+i];
end
result = sort(result);

QAM_matrix = QAM_matrix(:,result);
%% equalization

col = size(trainblock_after_channel,2);
trainmatrix = repmat(trainblock,1,Lt);
numOfPacket = col/Lt;
result = zeros(N/2-1,numOfPacket);

trainblock_per_package = zeros(N/2-1,Lt);
datablock_per_package  = zeros(N/2-1,Ld);
channel_per_package    = zeros(N/2-1,Ld);% for equalization

for i=1:numOfPacket %per package

    trainblock_per_package = trainblock_after_channel(:,1+(i-1)*Lt:i*Lt);
    datablock_per_package  = QAM_matrix(:,1+(i-1)*Ld:i*Ld);

    %estimate channel
    for k=1:N/2-1   
          result(k,i) = trainmatrix(k)\trainblock_per_package(k);
    end

   channel_per_package = repmat(result(:,i),1,Ld);

   QAM_matrix(:,1+(i-1)*Ld:i*Ld) = datablock_per_package ./ channel_per_package; 
end

CHANNELS = result;

%% mask remove
rows_to_delete = ON_OFF_mask == 0;
QAM_matrix(rows_to_delete,:) =[];

% Supply streamLength number of symbols (you can ignore this until exercise 4.2)
data_seq = reshape(QAM_matrix,[],1);
data_seq = data_seq(1:streamLength);

end

%{
Ax=B
Hx=y
x\y-> xH=y
H\y=x
B = 150*6
x 150*Lt
150*150
%}
