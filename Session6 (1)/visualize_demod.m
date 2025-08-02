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
        figure(1);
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