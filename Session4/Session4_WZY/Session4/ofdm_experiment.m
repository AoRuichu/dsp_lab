%% Cleanup
clear; clc; close all;

%% Parameters
SNR = 100; % Signal-to-noise ratio [dB]
Nq = 6;
M = 2^Nq; % QAM constellation size
N = 128; % Number of symbols per OFDM frame, i.e., the DFT size
L = 1000; % Binary sequence length [samples]
Lcp = 2; % Cyclic prefix length [Samples] (you can ignore this until exercise 3.2.4)
varargin = 0;
%% OFDM experiment
% Generate a pseudo random binary sequence of a user defined length.
bit_seq = randi([0 1],L,1);

% Modulate bit sequence.
QAM_seq = qam_mod( bit_seq, M );
scatterplot(QAM_seq);

% Modulate QAM sequence using OFDM.
OFDM_seq = ofdm_mod( QAM_seq, N, Lcp, varargin);

% Add white Gaussian noise.
rec_OFDM_seq  = awgn(OFDM_seq,SNR);

% Demodulate OFDM sequence.
[rec_QAM_seq, CHANNELS ] = ofdm_demod( rec_OFDM_seq, N, Lcp, length(QAM_seq),0,0,0 );

scatterplot(rec_QAM_seq);

% Demodulate QAM sequence.
rec_bit_seq = qam_demod( rec_QAM_seq, M, L);

% Calculate BER.
BER = ber(bit_seq,rec_bit_seq);


%{
EX3-2
Q1  mirror x0 is DC so set it to 0
To ensure time-domain signal is real-valued, have to choose this mirrow
thing

%}