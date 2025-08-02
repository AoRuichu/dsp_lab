%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%% qam_demod_adaptive %%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [ bit_seq ] = qam_demod_adaptive_s6( QAM_seq, M, len_b,streamLength)

bit_seq=[];


i= 1;
index = 1;

while i <= length(QAM_seq)
    if (M(index) == 1)
       %skip the 0
    else
       trunk_symbol = QAM_seq(i);
       trunk_bits = qam_demod(trunk_symbol,M(index));
       bit_seq = [bit_seq; trunk_bits];
    end    

    i = i+1;

    if index == len_b
        index =1;
    else
        index = index +1;
    end

end

 bit_seq = bit_seq(1:streamLength);

end
