% y = rand(4,1); 
% x = y; 
% [val,lags] = xcorr(x,y);
% figure;plot(lags,val);
% 
% y1= rand(4,1);
% x1 = [zeros(4,1);y1];
% [val1,lags1] = xcorr(x1,y1);
% figure;plot(lags1,val1);


fs=16000;
t_sync = (0:1/fs:2)';
f = 150;
sync_pulse = sin(2*pi*f*t_sync);

toplay = sin(2*pi*0.5*t_sync);

out = [zeros(fs/2,1);sync_pulse;zeros(length(sync_pulse),1);toplay;zeros(fs,1)];

[out_aligned] = alignIO(out,fs);

figure;
plot(out_aligned);