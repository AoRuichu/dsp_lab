% Tests the functionality of initparams() and recplay.mdl

%% Generate a sinewave
fs = 16000; % Sampling rate [Hz]
f0 = 1500; % Frequency of sinewave [Hz]
t_max = 2 ; % Length of the signal [s]

% Generate sinewave
t=0:1/fs:t_max;
sinewave = sin(f0*2*pi*t);


% Call to initparams()
toplay = sinewave(:);
[simin,nbsecs,fs] = initparams(toplay,fs);

%% Play and record signal
% Call to recplay.mdl to play simin and record simout
sim('recplay'); 

% Retrieve recorded output
out=simout.signals.values; 

%% Playback
% Play the sound using sound() or soundsc()
soundsc(out,fs);

