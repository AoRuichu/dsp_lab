function [a,b,combined_channel] = fixed_transmitter_side_beamformer(H)
%{
    input : H  511X2
    output: 
            a  511X1
            b  511X1
            combined_channel Hk transfer function 511X1
%}
   H1 = H(:,1);
   H2 = H(:,2);

   %% calculate a and b    
   combined_channel = sqrt(H1.*conj(H1)+H2.*conj(H2));
   a = conj(H1)./(combined_channel);
   b = conj(H2)./(combined_channel);

   %% Plotting
    % Frequency axis (assuming evenly spaced samples)
    N = length(H1); % Number of frequency points
    freq = linspace(0, 1, N); % Normalized frequency [0, 1]
    
    % Plot the magnitude responses
    figure;
    plot(freq, abs(H1), 'b', 'LineWidth', 1.5); hold on;
    plot(freq, abs(H2), 'r', 'LineWidth', 1.5);
    plot(freq, abs(combined_channel), 'k--', 'LineWidth', 1.5);
    hold off;

    
    
    % Add labels and legend
    title('Channel Transfer Functions');
    xlabel('Normalized Frequency');
    ylabel('Magnitude');
    legend('|H1_k|', '|H2_k|', '|H_{1+2,k}|');
    grid on;
   %c =sqrt(a.*conj(a) + b.*conj(b));

   % Plot the magnitude responses
    figure;
    plot(freq, abs(a.*conj(a)), 'b', 'LineWidth', 1.5); hold on;
    plot(freq, abs(b.*conj(b)), 'r', 'LineWidth', 1.5);
    plot(freq, abs(sqrt(a.*conj(a)+b.*conj(b))), 'k--', 'LineWidth', 1.5);
    
    hold off;

    title('Channel Power Distribution');
    xlabel('Normalized Frequency');
    ylabel('Power');
    legend('|H1_k|', '|H2_k|', '|H_{1+2,k}|');
    grid on;
   
end

