% DMT-OFDM transmission scheme
%% Cleanup
clear; close all; clc;


% Convert BMP image to bitstream
[bitStream, imageData, colorMap, imageSize, bitsPerPixel] = imagetobitstream('image.bmp');
N = 512; % Total number of symbols in a single OFDM frame, i.e., the DFT size
SNR = 50;

varargin = 0;
Nq = 6;
M = 2^Nq;
L_bitStream = length(bitStream);

% Channel
% h=randi([0 1],3,1);
h=load('IRest.mat').h;
H = fft(h);
Lcp = length(H); %should be longer than length of the impulse response

% QAM modulation
qamStream =qam_mod(bitStream,M) ;

% OFDM modulation
ofdmStream = ofdm_mod(qamStream,N,Lcp);



rxOfdmStream = fftfilt(h,ofdmStream);

rxOfdmStream = awgn(rxOfdmStream,SNR);

% OFDM demodulation
rxQamStream = ofdm_demod(rxOfdmStream,N, Lcp, length(qamStream),h,0,1 );

% QAM demodulation
rxBitStream = qam_demod(rxQamStream,M,L_bitStream);

% Compute BER
berTransmission = ber(bitStream,rxBitStream);

% Construct image from bitstream
imageRx = bitstreamtoimage(rxBitStream, imageSize, bitsPerPixel);

% Plot images
subplot(2,1,1); colormap(colorMap); image(imageData); axis image; title('Original image'); drawnow;
subplot(2,1,2); colormap(colorMap); image(imageRx); axis image; title(['Received image']); drawnow;
