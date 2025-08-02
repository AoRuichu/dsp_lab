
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

trainmatrix_Rx = QAM_matrix(:,1:Lt);
trainmatrix_Tx = repmat(trainblock,1,Lt);

datamatrix = QAM_matrix(:,Lt+1:end);
nb_data_frame = size(datamatrix,2);
nb_iteration  = nb_data_frame;


%% estimate the W(:,1) from training package
channel_estimate_per_frame  = zeros(N/2-1,Lt);
CHANNELS = zeros(N/2-1,nb_data_frame);

for k =1:N/2-1
    for j = 1:Lt
     channel_estimate_per_frame(k,j)=  trainmatrix_Rx(k,j)./trainmatrix_Tx(k,j) ;
    end
end

average_channel = mean(channel_estimate_per_frame,2);
initial_estimate = 1./conj(average_channel);

c = [0;average_channel;0;flip(conj(average_channel))];
C = ifft(c,N);


CHANNELS(:,1) = average_channel;


%% update filter per data frame in each freq bin

if type == 'NLMS'
   for k = 1:N/2-1 % for each frequency bin
       %initializatio
       w = zeros(nb_iteration,1);
       rec_Rx = zeros(nb_iteration,1);
       Ek = zeros(nb_iteration,1); 
       Yk = datamatrix(k,:).';
       w(1) = initial_estimate(k,1);
       % start updating
       for n = 1:nb_iteration-1
           est_Tx = w(n)'.*Yk(n+1);
           rec_Rx(n+1) = qam_mod(qam_demod(est_Tx,M),M);
           Ek(n) = rec_Rx(n+1)-est_Tx;
           w(n+1) = w(n)+ mu/(alpha+ Yk(n+1)'.*Yk(n+1)).*Yk(n+1).*conj(Ek(n));
       end
       CHANNELS(k,:) = 1./w';
   end
end
%% equalization

QAM_matrix = datamatrix./CHANNELS;

%% mask remove
rows_to_delete = ON_OFF_mask == 0;
QAM_matrix(rows_to_delete,:) =[];

% Supply streamLength number of symbols (you can ignore this until exercise 4.2)
data_seq = reshape(QAM_matrix,[],1);

end
