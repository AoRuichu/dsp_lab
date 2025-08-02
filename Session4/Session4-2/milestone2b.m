% DMT-OFDM transmission scheme
%% Cleanup
clear; close all; clc;


% Convert BMP image to bitstream
[bitStream, imageData, colorMap, imageSize, bitsPerPixel] = imagetobitstream('image.bmp');
N = 2048; % Total number of symbols in a single OFDM frame, i.e., the DFT size
SNR = 15;
fs=16000;
varargin = 0;
Nq = 4;
M = 2^Nq;
Lcp = 300; %should be longer than length of the impulse response

L_bitStream = length(bitStream);

%% BWusage
BWusage = 0.6;

%% Channel
% h=randi([0 1],3,1);
h=load('channel_session4.mat').h;
h =[h;zeros(N-length(h),1)];
h = h(1:N);

% QAM modulation
qamStream =qam_mod(bitStream,M) ;

% OFDM modulation
ofdmStream = ofdm_mod(qamStream,N,Lcp);

rxOfdmStream = fftfilt(h,ofdmStream);

rxOfdmStream = awgn(rxOfdmStream,SNR,"measured");

% OFDM demodulation
rxQamStream = ofdm_demod(rxOfdmStream,N, Lcp, length(qamStream),h,0,1 );

% QAM demodulation
rxBitStream = qam_demod(rxQamStream,M,L_bitStream);

% Compute BER
berTransmission = ber(bitStream,rxBitStream);

% Construct image from bitstream
imageRx = bitstreamtoimage(rxBitStream, imageSize, bitsPerPixel);

% Channel
h=load('channel_session4.mat').h;
h =[h;zeros(N-length(h),1)];
h=h(1:N);
H = fft(h,N);
lengthH = length(H);

%% Time domain signal
    figure; subplot(2,1,1)
    plot(h);
    grid on;
    xlabel('Time [samples]')
    ylabel('Impulse response [arb.]')
    title("Time domain Impulse response")
%% Magnitude response
    subplot(2,1,2)
    f = (0:lengthH-1) * (fs / lengthH);                      % Frequency axis

    plot(f,abs(H));
    xlim([0 fs/2]);                                    % Limit x-axis to Nyquist frequency
    xlabel('Frequency [Hz]');
    ylabel('Magnitude Response [dB]');
    title('Frequency Domain Response');
    grid on; 
    sgtitle('Estimation of the IR Using IR2')

%% Select good frequency bins

H_abs = abs(H);
H_abs = H_abs(1:N/2-1);
[sort_abs,sort_index] = sort(H_abs,'descend');
number_of_good_bins = round(BWusage*(N/2-1));
selected_bins = sort_index(1:number_of_good_bins);

%% ON_OFF_mask
ON_OFF_mask = zeros(N/2-1,1);
ON_OFF_mask(selected_bins)=1;
% Optionally, you can visualize the ON_OFF_mask
% figure;
% stem(1:N/2-1, ON_OFF_mask, 'filled');
% title('ON_OFF Mask');
% xlabel('Frequency Bin Index');
% ylabel('Mask Value (1 = Use, 0 = Do Not Use)');
% grid on;

%% QAM modulation
qamStream_bl =qam_mod(bitStream,M) ;

% OFDM modulation
ofdmStream_bl = ofdm_mod_bit(qamStream_bl,N,Lcp,ON_OFF_mask);

rxOfdmStream_bl = fftfilt(h,ofdmStream_bl);

rxOfdmStream_bl = awgn(rxOfdmStream_bl,SNR,"measured");

% OFDM demodulation
rxQamStream_bl = ofdm_demod_bit(rxOfdmStream_bl,N, Lcp, length(qamStream_bl),h,ON_OFF_mask,1 );

% QAM demodulation
rxBitStream_bl = qam_demod(rxQamStream_bl,M,length(bitStream));

% Compute BER
berTransmission_bl = ber(bitStream,rxBitStream_bl);

% Construct image from bitstream
imageRx_bl = bitstreamtoimage(rxBitStream_bl, imageSize, bitsPerPixel);

% Plot images
figure
subplot(2,2,1); colormap(colorMap); image(imageData); axis image; title('Original image'); drawnow;
subplot(2,2,2); colormap(colorMap); image(imageRx); axis image; title(['Received image with ber= ',num2str(berTransmission)]); drawnow;
subplot(2,2,3); colormap(colorMap); image(imageRx_bl); axis image; title(['Received image from bit loading with ber= ',num2str(berTransmission_bl),' BWusage = ',num2str(BWusage)]); drawnow;



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%  ber %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ BER ] = ber( input1,input2 )
% Computes the bit error rate (BER) between two bit sequences input1 and
% input2.
%
% INPUT:
% input1    TX1     Bit sequence 1 of T bits.
% input2    TX1     Bit sequence 2 of T bits.
% 
% OUTPUT:
% BER       1X1     Bit error rate, in [0,1].

%% Compute the BER
[~,ber] = biterr(input1,input2);
BER = ber;

%% Assert that the BER is a scalar value
assert(isscalar(BER),'BER is not a scalar.')

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%  qam_mod %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [ QAM_seq ] = qam_mod( bit_seq, M )
% Modulates a bit sequence into M-ary QAM format. 
%
% INPUT:
% bit_seq   T1x1    Bit sequence of T1 bits 
% M         1X1     M-aray QAM format (corresponding to an integer power of 2)
%
% OUTPUT:
% QAM_seq   T2X1    Modulated bit sequence into M-aray QAM format of length
%                   T2 symbols.

%% Check M is an integer power of 2
assert(sum(nextpow2(M)==log2(M))==length(M),'M is not a power of 2.')

%% Append zero-bits to the end of the sequence to make the sequence 
 N = log2(M); % Number of bits per QAM symbol
 len = length(bit_seq);
 if mod(len,N)==0
     padLength = 0;
 else
     padLength = N-mod(len,N);
 end
  % Number of bits to append such that it can be divided nicely into the M-ary QAM format
 bit_seq = [bit_seq;zeros(padLength,1)]; % Padded bit sequence

% Check that the bit sequence is correctly padded
assert( mod(length(bit_seq),sum(N))==0,'Bit sequence should contain a number of bits that is a multiple of log2(M).')

%% Call to qammod() to obtain the M-ary QAM symbols
QAM_seq = qammod(bit_seq,M,UnitAveragePower=true,InputType='bit');
% QAM_seq = qammod(bit_seq,M,PlotConstellation=true);

end



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%  qam_demod %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ bit_seq ] = qam_demod( QAM_seq, M, streamLength)
% Demodulates M-ary QAM symbols to bits. 
%
% INPUT:
% QAM_seq       T2X1    Modulated bit sequence into M-aray QAM format of length
%                       T2 symbols.
% M             1X1     M-aray QAM format (corresponding to an integer power of 2)
% varargin:
% streamLength  1X1     Length of returned bit sequence [samples].
%
% OUTPUT:
% bit_seq       T1x1    Bit sequence of T1 bits 

%% Check M is an integer power of 2
assert(sum(nextpow2(M)==log2(M))==length(M),'M is not a power of 2.')

%% Demoludation by calling qamdemod
bit_seq = qamdemod(QAM_seq,M,UnitAveragePower=true,OutputType='bit');
bit_seq = bit_seq(1:streamLength);

end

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
% OFDM_matrix = [OFDM_seq(1:len_frame,1)];
% 
% 
% for n = 1:n_frame-1
% OFDM_matrix = [OFDM_matrix,OFDM_seq(n*len_frame+1:(n+1)*len_frame,1)];
% end
%%

% Remove the cyclic prefix (you can ignore this until exercise 3.2.4)
OFDM_matrix = OFDM_matrix(Lcp+1:end,:);

% Apply fft operation
QAM_matrix = fft(OFDM_matrix,N);

if equalization == 1 
     H = fft(channel,N);
    QAM_matrix = QAM_matrix ./ H;
end

% Remove the redundant parts of QAM_matrix
QAM_matrix = QAM_matrix(2:end/2,:);%half

% Apply channel equalisation (you can ignore this until exercise 4.2.3)
CHANNELS = 1;

 
% Supply streamLength number of symbols (you can ignore this until exercise 4.2)
data_seq = reshape(QAM_matrix,[],1);
data_seq = data_seq(1:streamLength);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%  ofdm_mod %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ OFDM_seq, nbPackets ] = ofdm_mod( QAM_seq, N, Lcp, varargin)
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
if nargin == 4
    ON_OFF_mask = varargin{1};
elseif nargin == 7
    ON_OFF_mask = varargin{1};
    Lt = varargin{2};
    Ld = varargin{3};
    trainblock = varargin{4};
elseif nargin == 6
    Lt = varargin{1};
    trainblock = varargin{2};
    ON_OFF_mask = varargin{3};
end

%% Construct the OFDM sequence
% Put the QAM symbols into matrix of N/2-1 rows
row_QAM_matrix = (N/2-1);

column_QAM_matrix = ceil(length(QAM_seq)/row_QAM_matrix);
lengthNew = row_QAM_matrix*column_QAM_matrix;
lengthZeros = lengthNew-length(QAM_seq);
QAM_seq=[QAM_seq;zeros(lengthZeros,1)];

QAM_matrix = reshape(QAM_seq,row_QAM_matrix,[]);

%%

% Construct the OFDM frames according to Figure 2 in session 3

[~,n_col] = size(QAM_matrix);
zero_row = zeros(1,n_col);
fOFDM_frame = [zero_row; QAM_matrix;zero_row;flip(QAM_matrix)];

% Explain the necessity of the ‘mirror operation’ in each frame from a signal processing point of view
%   To ensure time_domain signal is real-valued, cause real-value time domain = even symmetry in frequency domain     

% Why are the X0 and X N/2 enforced to be 0 in this acoustic setup?
% first  zero: X^(0)_k modulates a DC  DC signal
% second zero: to make sure time_domain signal is real-valued and accurate

% Apply the inverse Fourier transform (IFFT)
OFDM_frame =ifft(fOFDM_frame,N);

% Add in the cyclic prefix
OFDM_frame = [OFDM_frame(end-Lcp + 1:end,:);OFDM_frame];

% Serialize the set of OFDM frames
OFDM_seq = reshape(OFDM_frame,[],1);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%  ofdm_mod_bit %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ OFDM_seq, nbPackets ] = ofdm_mod_bit( QAM_seq, N, Lcp, varargin)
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
if nargin == 4
    ON_OFF_mask = varargin{1};
elseif nargin == 7
    ON_OFF_mask = varargin{1};
    Lt = varargin{2};
    Ld = varargin{3};
    trainblock = varargin{4};
elseif nargin == 6
    Lt = varargin{1};
    trainblock = varargin{2};
    ON_OFF_mask = varargin{3};
end

%% Construct the OFDM sequence
% Put the QAM symbols into matrix of N/2-1 rows
row_QAM_matrix = (N/2-1);

QAM_seq2 =[];
seq_i = 1;

while seq_i <= length(QAM_seq)
    for i = 1:length(ON_OFF_mask)
        if seq_i > length(QAM_seq)
            break;
        end
        if(ON_OFF_mask(i) == 1)
            QAM_seq2 = [QAM_seq2;QAM_seq(seq_i)];
            seq_i = seq_i + 1;
        else
            QAM_seq2 = [QAM_seq2;0];
        end
    end
end

QAM_seq = QAM_seq2;

column_QAM_matrix = ceil(length(QAM_seq)/row_QAM_matrix);
lengthNew = row_QAM_matrix*column_QAM_matrix;
lengthZeros = lengthNew-length(QAM_seq);
QAM_seq=[QAM_seq;zeros(lengthZeros,1)];

QAM_matrix = reshape(QAM_seq,row_QAM_matrix,[]);

%%

% Construct the OFDM frames according to Figure 2 in session 3

[~,n_col] = size(QAM_matrix);
zero_row = zeros(1,n_col);
fOFDM_frame = [zero_row; QAM_matrix;zero_row;flip(QAM_matrix)];

% Explain the necessity of the ‘mirror operation’ in each frame from a signal processing point of view
%   To ensure time_domain signal is real-valued, cause real-value time domain = even symmetry in frequency domain     

% Why are the X0 and X N/2 enforced to be 0 in this acoustic setup?
% first  zero: X^(0)_k modulates a DC  DC signal
% second zero: to make sure time_domain signal is real-valued and accurate

% Apply the inverse Fourier transform (IFFT)
OFDM_frame =ifft(fOFDM_frame,N);

% Add in the cyclic prefix
OFDM_frame = [OFDM_frame(end-Lcp + 1:end,:);OFDM_frame];

% Serialize the set of OFDM frames
OFDM_seq = reshape(OFDM_frame,[],1);


end

function [ data_seq, CHANNELS ] = ofdm_demod_bit( OFDM_seq, N, Lcp, varargin )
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
% OFDM_matrix = [OFDM_seq(1:len_frame,1)];
% 
% 
% for n = 1:n_frame-1
% OFDM_matrix = [OFDM_matrix,OFDM_seq(n*len_frame+1:(n+1)*len_frame,1)];
% end
%%

% Remove the cyclic prefix (you can ignore this until exercise 3.2.4)
OFDM_matrix = OFDM_matrix(Lcp+1:end,:);

% Apply fft operation
QAM_matrix = fft(OFDM_matrix,N);

if equalization == 1 
     H = fft(channel,N);
    QAM_matrix = QAM_matrix ./ H;
end


% Remove the redundant parts of QAM_matrix
QAM_matrix = QAM_matrix(2:end/2,:);%half

% Apply channel equalisation (you can ignore this until exercise 4.2.3)

CHANNELS = 1;
rows_to_delete = ON_OFF_mask == 0;
QAM_matrix(rows_to_delete,:) =[];

 
% Supply streamLength number of symbols (you can ignore this until exercise 4.2)
data_seq = reshape(QAM_matrix,[],1);
data_seq = data_seq(1:streamLength);

end

