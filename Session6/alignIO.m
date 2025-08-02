function [ out_aligned ] = alignIO( out, fs,varargin )
% Aligns output based on a syncronization pulse.
%
% INPUT:
% out           T1x1    Recorded stream of T1 samples.
% fs            1X1     Sampling frequency [Hz].
% 
% OUTPUT:
% out_aligned   T2X1    Aligned output of T2 samples.

%% Define syncronization pulse
if nargin == 3
    sync_pulse = varargin{1};
end
% t_sync = (0:1/fs:2)';
% f = 1000;
% sync_pulse = 2*sin(2*pi*f*t_sync);
%% Align I/O
safety_margin = 50; % Safety margin [samples]


[value,lags] = xcorr(sync_pulse,out); % Find cross-correlation between output and synchronisation pulse
[~,maxIdx] = max(value); % Find index of maximum cross-correlation
delay = lags(maxIdx); % Find delay corresponding to that lag of maximum cross-correlation
startIdx = -delay+2*length(sync_pulse)-safety_margin*2; % Find start index
out_aligned = out(startIdx:end-fs*0.5); % Align output


figure;
subplot(2,1,1)
plot(out);
title('received output ');
subplot(2,1,2);
plot(out_aligned);
title('aligned output')


end


