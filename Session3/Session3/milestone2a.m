%% Cleanup
clear; clc; close all;

%% Parameters
L = 1000; % Scalar length of binary sequence [samples]
          % With larger Length, the BER is smaller 
SNRmax = 25;
SNRstep = SNRmax/100;
SNRs = (0:SNRstep:SNRmax)'; % List of SNR values to consider [dB]
lenSNR = length(SNRs);
N = 6; % List of number of bits per QAM symbol to consider% N is 1 to 6

%% Calculate BER for each constellation-SNR combination.
 
BERs = zeros(lenSNR,N); % Placeholder for BERs




 for n = 1:1:N % Loop across values of N %%differentQAM
%     % for SNRidx = 0:20:SNRs % Loop across SNR values
     for SNRidx = 1:1:lenSNR % Loop across SNR values
        % Initialize simulation parameters.
        M = 2^n; % QAM constellation size %2^4 16QAM
        SNR = (SNRidx-1)*SNRstep; % SNR
        
        % Generate a pseudo random binary sequence of a user defined length.
        bit_seq = randi([0 1],L,1);
        
        % Modulate bit sequence.
        QAM_seq = qam_mod( bit_seq, M );
        
        %check constellation diagram
         % scatterplot(QAM_seq)
         % avgPower = mean(abs(QAM_seq).^2);
         % title("QAM"+M+"power"+avgPower)
        % 
        % Add white Gaussian noise.
        req_QAM_seq  = awgn(QAM_seq,SNR); 

        %check constellation diagram
        %  scatterplot(req_QAM_seq)
        %  avgPower = mean(abs(req_QAM_seq).^2);
        %  title("QAM:"+M+" power:"+avgPower+" SNR: "+SNR)
        % %
        % Demodulate QAM sequence.
        rec_bit_seq = qam_demod( req_QAM_seq, M, L);%remember unit power since mod as unitpower
        
        % Calculate BER.
        BERs(SNRidx,n) = ber( bit_seq,rec_bit_seq);
     end
 end
%% 

% Plot results.
figure;
semilogy(SNRs,[BERs(:,1) BERs(:,2) BERs(:,3) BERs(:,4) BERs(:,5) BERs(:,6)],'-*');
legend('2qam','4qam','8qam','16qam','32qam','64qam','location','best')
xlabel('Eb/No,SNR (dB)')
ylabel('Bit Error Rate')
title('BER vs SNR for different QAM size')


%{

Q4,
QAM64,2
32,1.5
16,1.6
8,1
4,1
2,1

K =suqareroot(3/(M-1))

Q5 for high QAM it is easier to mix with other simbol if SNR is not high
(distance closer). But the power is higher.

Low QAM is more difficult to be identified as wrong symbol but low power

The closer the constellation points are each other, the higher bit error
rate
%}