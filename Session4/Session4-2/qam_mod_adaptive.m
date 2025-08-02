function [QAM_stream] = qam_mod_adaptive(bit_seq,b)

QAM_stream = [];

%% zero-padding bit stream
bits_per_frame = sum(b);
number_of_frame = ceil(length(bit_seq)/bits_per_frame);

bits_lengthNew = bits_per_frame*number_of_frame;
length_zeros = bits_lengthNew - length(bit_seq);
bit_seq = [bit_seq;zeros(length_zeros+10,1)];

%% qam according to symbol size for each bin
% if zero add 0
% if nonzero add qam symbol
M = 2.^b;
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

