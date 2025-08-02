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
BW_usage = 0.6 ; % Fraction of bins to use for on-off bitloading
Nswitch = (Lt+Ld)*(N+Lcp); % The simulated channel changes every Nswitch number of samples.
smoothing_factor = 0.99; % Smoothing factor for simulated channel (see simulate_channel.m)

%% Determine bit loading
% Channel estimation based on a dummy transmission for bitloading
bitstream_len = (N/2-1)*Nq;
train_bits = randi([0 1],bitstream_len,1); % Generate a random vector of bits corresponding to a single OFDM frame
% train_check = repmat(train_bits,Lt,1);
train_block = qam_mod(train_bits,M); % QAM modulate that frame
% train_stream = repmat(train_block,Lt,1); % R epeat the training QAM frame
% Tx = ofdm_mod(train_stream, N, Lcp); % OFDM modulate the QAM stream %length = 100(N+Lcp)

%% sync pulse
    t_sync = (0:1/fs:2)';
    f = 1000;
    sync_pulse = sin(2*pi*f*t_sync);

if bitloading_flag
    % OFDM modulation of the trainblock
    [trainStream, nbPackets] = ofdm_mod(train_block,N,Lcp,ON_OFF_mask,10,1,train_block );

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
    [~, CHANNELS] = ofdm_demod(aligned_Rx, N,Lcp, length(train_block), ON_OFF_mask, train_block, 10, 1, nbPackets);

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
        figure(2);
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

%% mask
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
column_QAM_matrix = ceil(column_QAM_matrix/Ld)*Ld;%for Ld
lengthNew = row_QAM_matrix*column_QAM_matrix;
lengthZeros = lengthNew-length(QAM_seq);
QAM_seq=[QAM_seq;zeros(lengthZeros,1)];

QAM_matrix = reshape(QAM_seq,row_QAM_matrix,[]);

%% insert qam train block
result = [];

for i = 1:Ld:size(QAM_matrix, 2)
    % Append the vector column to the result
    result = [result,repmat(trainblock, 1, Lt), QAM_matrix(:, i: i + Ld - 1) ];  % Append original column and vector
end
nbPackets = column_QAM_matrix/Ld;
QAM_matrix = result;
%%
% Construct the OFDM frames according to Figure 2 in session 3

[~,n_col] = size(QAM_matrix);
zero_row = zeros(1,n_col);
fOFDM_frame = [zero_row; QAM_matrix;zero_row;flip(conj(QAM_matrix))];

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
channel_per_package_for_estimate     = zeros(N/2-1,Lt);
channel_per_package_for_equalized    = zeros(N/2-1,Ld);% for equalization


for i=1:numOfPacket %per package

    trainblock_per_package = trainblock_after_channel(:,1+(i-1)*Lt:i*Lt);
    datablock_per_package  = QAM_matrix(:,1+(i-1)*Ld:i*Ld);

    %estimate channel
    for k=1:N/2-1   
        
        for j=1:Lt
           channel_per_package_for_estimate(k,j) = trainblock_per_package(k,j)./trainmatrix(k,j);
        end      
    end

   result(:,i)= mean(channel_per_package_for_estimate,2); 

   channel_per_package_for_equalized = repmat(result(:,i),1,Ld);

   QAM_matrix(:,1+(i-1)*Ld:i*Ld) = datablock_per_package ./ channel_per_package_for_equalized; 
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

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%% alignIO%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ out_aligned ] = alignIO( out, fs,varargin )
% Aligns output based on a syncronization pulse.
%
% INPUT:
% out           T1x1    Recorded stream of T1 samples.
% fs            1X1     Sampling frequency [Hz].
% 
% OUTPUT:
% out_aligned   T2X1    Aligned output of T2 samples.

%% Define syncronization pulse
if nargin == 3
    sync_pulse = varargin{1};
end
% t_sync = (0:1/fs:2)';
% f = 1000;
% sync_pulse = 2*sin(2*pi*f*t_sync);
%% Align I/O
safety_margin = 50; % Safety margin [samples]


[value,lags] = xcorr(sync_pulse,out); % Find cross-correlation between output and synchronisation pulse
[~,maxIdx] = max(value); % Find index of maximum cross-correlation
delay = lags(maxIdx); % Find delay corresponding to that lag of maximum cross-correlation
startIdx = -delay+2*length(sync_pulse)-safety_margin*2; % Find start index
out_aligned = out(startIdx:end-fs*0.5); % Align output


figure;
subplot(2,1,1)
plot(out);
title('received output ');
subplot(2,1,2);
plot(out_aligned);
title('aligned output')


end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%% qam_demod_adaptive %%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ bit_seq ] = qam_demod_adaptive_s6( QAM_seq, M, len_b,streamLength)

bit_seq=[];


i= 1;
index = 1;

while i <= length(QAM_seq)
    if (M(index) == 1)
       %skip the 0
    else
       trunk_symbol = QAM_seq(i);
       trunk_bits = qam_demod(trunk_symbol,M(index));
       bit_seq = [bit_seq; trunk_bits];
    end    

    i = i+1;

    if index == len_b
        index =1;
    else
        index = index +1;
    end

end

 bit_seq = bit_seq(1:streamLength);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%% qam_mod_adaptive %%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [QAM_stream] = qam_mod_adaptive_s6(bit_seq,M,b)

%% QAM
QAM_stream = [];

bits_per_frame = sum(b);
number_of_frame = ceil(length(bit_seq)/bits_per_frame);

bits_lengthNew = bits_per_frame*number_of_frame;
length_zeros = bits_lengthNew - length(bit_seq);
bit_seq = [bit_seq;zeros(length_zeros,1)];

%% qam according to symbol size for each bin
% if zero add 0
% if nonzero add qam symbol

i=1;
index=1;
while index< length(bit_seq)

    if M(i) == 1  %not use 
        QAM_stream = [QAM_stream;0];
    else
        trunk_bits = bit_seq(index: index+b(i)-1);
        trunk_symbol = qam_mod(trunk_bits,M(i));
        QAM_stream = [QAM_stream; trunk_symbol];
    end

    index = index+b(i);

    if i == length(b)
       i = 1;
    else
       i = i+1;
    end

end
end



function [ simin,nbsecs,fs ] = initparams( toplay, fs, varargin )
% Creates simin from toplay that will be supplied to recplay.mdl
%
% INPUT:
% toplay    T1X1    Signal supplied as a column vector of T1 samples.
% fs        1X1     Sampling frequency [Hz].
% varargin:
% sync_puls T2X1    Synchronization pulse (you can ignore this until
%                   exercise 5.2.1)
%
% OUTPUT:
% simin     T2X2   Signal to be supplied to recplay.mdl consisting of a
%                  signal to be played in column 1 and zeros in column 2.
% nbsecs    1X1    Length of simin [s].
% fs        1X1    Sampling frequency [Hz].

%% Extract inputs
if nargin == 3
    sync_pulse = varargin{1};
end

%% Asserting assumption of toplay being a column vector
[r,c] = size(toplay);
assert(c==1,'toplay is not a column vector');

%% Add a synchronisation pulse
% you can ignore this until exercise 5.2.1
if nargin == 3
    % Append the synchronisation pulse and zeros at least equal to the length
    % of the IR before toplay
   toplay = [sync_pulse;zeros(length(sync_pulse),1);toplay];
end

%% Append silence to toplay

% Scale toplay to be between [-1,1] -
% -> You can leave this commented until exercise 1.2.7
toplay = max(min(toplay, 1), -1);

% Insert 2s of silence at the beginning of toplay and 1s of silcence at the end of toplay
toplay = [zeros(2*fs,1); toplay; zeros(fs,1)];




%% Create simin
% Two column matrix: one column is toplay, one column is silence
simin = [toplay,zeros(length(toplay),1)];

%% Calculate number of seconds in simin
nbsecs = length(toplay)/fs ;

%% Asserting correctness of the dimensions of simin
% nbsecs should be a scalar
assert(max(size(nbsecs))==1,'nbsecs is the wrong dimension');
% simin should be at least the length of toplay and 3s of silence 
assert(length(simin(1,:))==2 || length(simin) >= (r+3*fs),'simin has the wrong dimensions');
end


