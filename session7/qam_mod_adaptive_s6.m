%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%% qam_mod_adaptive %%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [QAM_stream] = qam_mod_adaptive_s6(bit_seq,M,b)

%% QAM
QAM_stream = [];

bits_per_frame = sum(b);
number_of_frame = ceil(length(bit_seq)/bits_per_frame);

bits_lengthNew = bits_per_frame*number_of_frame;
length_zeros = bits_lengthNew - length(bit_seq);
bit_seq = [bit_seq;zeros(length_zeros,1)];

%% qam according to symbol size for each bin
% if zero add 0
% if nonzero add qam symbol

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
end
