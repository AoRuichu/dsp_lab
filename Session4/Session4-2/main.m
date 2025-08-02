% DMT-OFDM transmission scheme
%% Cleanup
clear; close all; clc;


% Convert BMP image to bitstream
[bitStream, imageData, colorMap, imageSize, bitsPerPixel] = imagetobitstream('image.bmp');
N = 1024; % Total number of symbols in a single OFDM frame, i.e., the DFT size
SNR = 20;
fs=16000;
varargin = 0;
Nq = 6;
M = 2^Nq;
L_bitStream = length(bitStream);

%% BWusage
BWusage = 0.3;

%% Channel
% h=randi([0 1],3,1);
h=load('channel.mat').h;
h =[h;zeros(N-length(h),1)];
h = h(1:N);
Lcp = length(h); %should be longer than length of the impulse response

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
Lcp = 300; %should be longer than length of the impulse response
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
rxBitStream_bl = qam_demod(rxQamStream_bl,M,L_bitStream);

% Compute BER
berTransmission_bl = ber(bitStream,rxBitStream_bl);

% Construct image from bitstream
imageRx_bl = bitstreamtoimage(rxBitStream_bl, imageSize, bitsPerPixel);

% Plot images
figure
subplot(2,2,1); colormap(colorMap); image(imageData); axis image; title('Original image'); drawnow;
subplot(2,2,2); colormap(colorMap); image(imageRx); axis image; title(['Received image with ber= ',num2str(berTransmission)]); drawnow;
subplot(2,2,3); colormap(colorMap); image(imageRx_bl); axis image; title(['Received image from bit loading with ber= ',num2str(berTransmission_bl),' BWusage = ',num2str(BWusage)]); drawnow;
