% DMT-OFDM transmission scheme
%% Cleanup
clear; close all; clc;

% Convert BMP image to bitstream
[bitStream, imageData, colorMap, imageSize, bitsPerPixel] = imagetobitstream('image.bmp');
N = 2048; % Total number of symbols in a single OFDM frame, i.e., the DFT size
SNR = 15;

varargin = 0;
Nq = 4;
M = 2^Nq;
tau =10;
L_bitStream = length(bitStream);

% Channel
h=load('channel_session4.mat').h;
h =[h;zeros(N-length(h),1)];
h=h(1:N);
H = fft(h,N);
Lcp = 300; %should be longer than length of the impulse response
lengthH = length(H);

fs=16000;

%% Calculate b(k)
b=[];
SNR_bin =[];

H_abs = abs(H);
H_abs = H_abs(1:N/2-1);

Channel_Power= sum(H_abs.^2)/(N/2-1);
SNR_bin = db2pow(SNR)*(H_abs.^2)/Channel_Power;
b = round(log2(1+SNR_bin./tau));

%% Magnitude response
    figure;
    subplot(2,1,1)
    f = (0:lengthH-1) * (fs / lengthH);                      % Frequency axis
    plot(f,abs(H));
    xlim([0 fs/2]);                                    % Limit x-axis to Nyquist frequency
    xlabel('Frequency [Hz]');
    ylabel('Magnitude Response [dB]');
    title('Frequency Domain Response');
    grid on; 
    sgtitle('Estimation of the IR Using IR2')
    subplot(2,1,2)
    f = (1:lengthH/2-1) * (fs / lengthH);                      % Frequency axis
    plot(f,b);
    xlim([0 fs/2]);                                    % Limit x-axis to Nyquist frequency
    xlabel('Frequency [Hz]');
    ylabel('Size of symbol');
    title('Size of Symbol per bin');
    grid on; 
  
%% QAM modulation
qamStream =qam_mod_adaptive(bitStream,b) ;

% OFDM modulation
ofdmStream = ofdm_mod(qamStream,N,Lcp);

rxOfdmStream = fftfilt(h,ofdmStream);

rxOfdmStream = awgn(rxOfdmStream,SNR,"measured");

% OFDM demodulation
rxQamStream = ofdm_demod(rxOfdmStream,N, Lcp, length(qamStream),h,0,1 );

% QAM demodulation
rxBitStream = qam_demod_adaptive(rxQamStream,b,length(bitStream));

% Compute BER
berTransmission = ber(bitStream,rxBitStream);

% Construct image from bitstream
imageRx = bitstreamtoimage(rxBitStream, imageSize, bitsPerPixel);

% Plot images
figure
subplot(2,1,1); colormap(colorMap); image(imageData); axis image; title('Original image'); drawnow;
subplot(2,1,2); colormap(colorMap); image(imageRx); axis image; title('Received image'); drawnow;
