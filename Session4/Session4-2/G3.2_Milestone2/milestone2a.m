%% Cleanup
clear; clc; close all;

%% Parameters
L = 10000; % Scalar length of binary sequence [samples]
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

