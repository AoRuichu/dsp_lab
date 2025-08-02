function [ data_seq, CHANNELS] = ofdm_demod_stereo( OFDM_seq, N, Lcp, trainblock, Lt, Ld, M, nbPackets, Equalization, mu, alpha )
% Performs stereo OFDM demodulation
% 
% INPUT:
% OFDM_seq      T1X1            Time domain OFDM sequence of length T samples.
% N             1X1             Total number of symbols in a single OFDM frame.
% Lcp           1X1             Cyclic prefix length [samples].
% trainblock    T2X1            Training block of T2 QAM symbols 
% Lt            1X1             Number of training frames 
% Ld            1X1             Number of data frames 
% M             1X1             QAM-ary constellation size
% Lt            1X1             Number of training frames
% Ld            1X1             Number of data frames
% nbPackets     1X1             Number of packets, where one packet consist of
%                               a training and data frame.
% Equalization  String          Equalization mode: If "fixed" (for transmit_pic_stereo_a), training frames are
%                               transmitted first to estimate the channel and
%                               no additional updating of the channel is
%                               performed thereafter as only data frames
%                               follow. If "packet" packet-based equalization should be
%                               used. (for transmit_pic_stereo_b)
% mu            1X1             NLMS stepsize
% alpha         1X1             NLMS regularization factor
% 
% OUTPUT:
% data_seq      T3X1            QAM sequence of T3 symbols.
% CHANNELS      N/2-1XP         Frequency domain estimated combined channel for each 1..P. 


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
%% train block + data block with adaptive filter
if Equalization == "fixed"
    
    trainmatrix_Rx = QAM_matrix(:,1:Lt);
    trainmatrix_Tx = repmat(trainblock,1,Lt);
    datamatrix = QAM_matrix(:,Lt+1:end);
    nb_data_frame = size(datamatrix,2);
    nb_iteration  = nb_data_frame;
    
    
    %% estimate the W(:,1) from training package
    channel_estimate_per_frame  = zeros(N/2-1,Lt);
    CHANNELS = zeros(N/2-1,nb_data_frame);
    
    
    channel_estimate_per_frame= trainmatrix_Rx./trainmatrix_Tx;
        
    
    average_channel = mean(channel_estimate_per_frame,2);
    initial_estimate = 1./conj(average_channel);
    
    CHANNELS(:,1) = average_channel;
    
    
    %% update filter per data frame in each freq bin
    for k = 1:N/2-1 % for each frequency bin
       %initialization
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
    %% equalization
    
    QAM_matrix = datamatrix./CHANNELS;

%% packet 
elseif Equalization == "packet"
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
             for j = 1:Lt
               channel_per_package_for_estimate(k,j) = trainblock_per_package(k,j)./trainmatrix(k,j);           
             end 
        end
    
       result(:,i)=mean(channel_per_package_for_estimate,2); 
       channel_per_package_for_equalized = repmat(result(:,i),1,Ld);
       QAM_matrix(:,1+(i-1)*Ld:i*Ld) = datablock_per_package ./ channel_per_package_for_equalized; 
    end
    
    CHANNELS = result;

end


% Supply streamLength number of symbols (you can ignore this until exercise 4.2)
data_seq = reshape(QAM_matrix,[],1);




end

