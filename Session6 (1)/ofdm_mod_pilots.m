function [OFDM_seq, nbOFDMsymb] = ofdm_mod_pilots(QAM_seq, N, Lcp, trainblock)
% OFDM modulation baed on pilots.
%
% INPUT:
% QAM_seq       T1X1        Sequence containing QAM symbols
% N             1X1         Total number of symbols in a single OFDM frame.
% Lcp           1X1         Cyclic prefix length [samples] (you can ignore this until exercise 3.2.4)
% trainblock    T2X1        Training block of T2 QAM symbols 
%
% OUTPUT:
% data_seq      T3X1        QAM sequence of T3 symbols.
% nbOFDMsymb    1X1         Number of OFDM frames.
%% Extract data

%% parameters

 T1 = length(QAM_seq);
 T2 = length(trainblock);

 length_data_per_frame = N/4-1;
 
 nbOFDMsymb = ceil(T1/length_data_per_frame); % Number of OFDM frames.

 new_length_QAM_seq = nbOFDMsymb*length_data_per_frame;

 QAM_seq = [QAM_seq;zeros(new_length_QAM_seq-T1,1)];

 pilot_indices = 1:2:N/2-1; % odd bins for pilots 128 symbols    
 data_indices  = 2:2:N/2-1; % even bins for datas 127 symbols

%% Construct the OFDM frames

fOFDM_frame = zeros(N/2-1,nbOFDMsymb);

for i_col = 1:nbOFDMsymb
    % Insert pilot tones
    fOFDM_frame(pilot_indices,i_col) = trainblock;

    data_start = 1+(i_col-1)*length_data_per_frame;
    data_end   = i_col*length_data_per_frame;
    
    % Insert data symbols
    fOFDM_frame(data_indices,i_col)  = QAM_seq(data_start:data_end,1);

end
zero_rows = zeros(1,nbOFDMsymb);
fOFDM_frame = [zero_rows;fOFDM_frame;zero_rows;flip(conj(fOFDM_frame))];

% Apply the inverse Fourier transform (IFFT)
OFDM_frame = ifft(fOFDM_frame,N) ;

% Add in the cyclic prefix
OFDM_frame = [OFDM_frame(end-Lcp+1:end,:);OFDM_frame] ;


% Serialize the set of OFDM frames
OFDM_seq = OFDM_frame(:);
end

