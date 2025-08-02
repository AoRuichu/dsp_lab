load('channel.mat');

% Create the first figure for capacities
figure;
subplot(2,1,1);
plot(distances, capacities, '-o', 'LineWidth', 2);
title('Channel Capacities vs. Distances with Method PSD');
xlabel('Distance (m)');
ylabel('Capacity (bps)');
grid on;

% Create the second figure for capacities2
subplot(2,1,2);
plot(distances, capacities2, '-o', 'LineWidth', 2, 'Color', 'r');
title('Channel Capacities vs. Distances with Method SNR');
xlabel('Distance (m)');
ylabel('Capacity (bps)');
grid on;