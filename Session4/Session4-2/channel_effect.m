%% Cleanup
clear; close all; clc;

%% Parameters
Nq=6;
M = 2^Nq; % QAM constellation size
% channel = ; % Impulse response of channel

N = 256; % Total number of symbols in a single OFDM frame, i.e., the DFT size
SNR = 50;
Lcp = 4; %should be longer than length of the impulse response
varargin = 0;
%% Channel effect experiment
% bit stream 
bitSeq = randi([0 1],Nq,1); % Generate the bit sequence corresponding to 1 QAM symbol
bitStream = repmat(bitSeq,N/2-1,1); % Repeat this bit sequence to fill 1 OFDM frame
L = length(bitStream);
%% QAM modulation
qamStream = qam_mod(bitStream,M); % Should be of length N/2-1X1. Each symbol should be the same
 % Demodulate QAM sequence.
rec_bit_seq = qam_demod( qamStream, M, L);%remember unit power since mod as unitpower
%% Check Correctness of QAM function
% Calculate BER.
BER_QAM = ber( bitStream,rec_bit_seq);
assert(BER_QAM==0,'BER of QAM is not 0, something wrong in QAM  function');
% QAM constellation visualization
% scatterplot(qamStream); % 
%% OFDM modulation
ofdmStream = ofdm_mod(qamStream,N,Lcp,varargin); % Should be of length N+LcpX1

%% Channel
%H(z) = h0+h1z−1+h2z−2
h=rand(3,1);

rxOfdmStream = fftfilt(h,ofdmStream);
% rxOfdmStream = awgn(ofdmStream,SNR);
% rxOfdmStream = awgn(rxOfdmStream,SNR);
%% Question
% Make sure you have added the cyclic prefix after the OFDM
% frames with a length longer than the length of the channel impulse re
%sponse (Why?)
%  Adding a cyclic prefix to the OFDM signal is essential because it helps
%  to mitigate inter-symbol interference(ISI) caused by the channel

%% OFDM demodulation
rxQamStream = ofdm_demod(rxOfdmStream,N, Lcp, length(qamStream),h,0,1 );

% QAM constellation visualization
% scatterplot(rxQamStream);

% QAM demodulation
rxBitStream = qam_demod(rxQamStream,M,L);

% Compute BER
berTransmission = ber(rxBitStream,bitStream);

scatfig = scatterplot(qamStream,1,0); % Create scatter plot for the transmitted stream

hold on; % Keep the current plot in the figure
scatterplot(rxQamStream, 1,0, 'r.', scatfig); % Plot received stream in the same figure
hold off;

title('TX and RX: QAM Streams');
legend('TX: QAMStream', 'RX: QAMStream');
%{
Q3
OFDM belongs to the class of multicarrier modulation schemes. Because the 
operation can transmit multiple carriers simultaneously, noise does not 
influence OFDM to the same degree as single-carrier modulation.

OFDM operation divides a high-rate data stream into low-rate data substreams
 by decomposing the transmission frequency band into a number of contiguous 
individually modulated subcarriers. This set of parallel and orthogonal subcarriers 
carry the data stream occupying almost the same bandwidth as a wideband channel. 
By using narrow orthogonal subcarriers, the OFDM signal gains robustness over 
a frequency-selective fading channel and eliminates adjacent subcarrier interference. 
Intersymbol interference (ISI) is reduced because the lower data rate substreams have 
symbol durations larger than the channel delay spread.

This image shows a frequency domain representation of orthogonal subcarriers 
in an OFDM waveform.

Q4
Adding a cyclic prefix to the OFDM signal is essential because it helps
%  to mitigate inter-symbol interference(ISI) caused by the channel
(channel effect)
and makes the convolution circular

https://rfengineer.net/orthogonal-frequency-division-multiplexing-ofdm/ofdm-and-cyclic-prefix/#:~:text=The%20cyclic%20prefix%20adds%20another%20layer%20of%20complexity,by%20pesky%20multipath%20channel%20effects%20where%20symbols%20overlap.
https://www.youtube.com/watch?v=I087FUvW2ys

Q5
same

Q6
magnitude double,x,y


Q7
e^jwt t is different so different phase shift
[1 0.2 0.5]  magnitude smaller so spiral

Q9
yes, when we do not have h, it is good
%}