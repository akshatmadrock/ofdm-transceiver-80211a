close all; clc;

%% Parameters for channel distortion 
idle_zeros = 100; % number of zeros to prepend (idle before packet)
attenuation = 1e-5; % magnitude attenuation factor
phase_shift = -3*pi/4; % constant phase shift (radians)
freq_offset_rate = 0.00017; % per-sample frequency offset term in exp(-j*2*pi*rate*k)
noise_var = 1e-14; % variance of complex AWGN (per complex sample)
rng(1); % reproducible noise

%% 1) Prepend idle zeros
zero_vector = zeros(idle_zeros, 1);
tx_with_idle = [zero_vector; tx_packet];

%% 2) Apply magnitude attenuation
r1 = attenuation * tx_with_idle;

%% 3) Apply constant phase rotation
r2 = r1 * exp(1j * phase_shift);  % multiply entire signal by e^{j*phase_shift}

%% 4) Apply per-sample frequency offset (phase drift)
% For sample index k = 0..(L-1), multiply by exp(-j*2*pi*freq_offset_rate*k)
L = length(r2);
k = (0:(L-1)).';  % column vector of sample indices starting at 0
phase_drift = exp(-1j * 2 * pi * freq_offset_rate .* k);
r3 = r2 .* phase_drift;

%% 5) Add complex AWGN with given variance
% For complex AWGN with total variance = noise_var, real and imag parts each have variance noise_var/2
sigma = sqrt(noise_var / 2);
noise = sigma * (randn(L,1) + 1j*randn(L,1));
rx_signal = r3 + noise;

%% Save received signal
save('ofdm_part2_rx.mat', 'rx_signal', 'idle_zeros');
fprintf('Saved rx_signal and idle_zeros to ofdm_part2_rx.mat\n');

%% 6) Extract and plot STF magnitude after channel
% Assuming STF_time is the known STF time-domain vector from Part (1).
% In our transmit packet constructed earlier: tx_packet = [STF_time; LTF_time; tx_signal]
% So STF_start_index in tx_with_idle is idle_zeros + 1
stf_len = length(STF_time);
stf_start = idle_zeros + 1;
stf_end = stf_start + stf_len - 1;

% Extract received STF samples (after channel)
rx_stf = rx_signal(stf_start:stf_end);

% Plot magnitude of received STF
figure('color','white');
plot(abs(rx_stf), '-o', 'MarkerSize', 4, 'LineWidth', 1);
grid on;
xlabel('Sample index');
ylabel('Magnitude');
title('STF magnitude after channel distortion');
saveas(gcf, 'stf_after_channel.png');
fprintf('Saved figure: stf_after_channel.png\n');

%% 7) Plot comparison: original vs received STF
figure('color','white');
subplot(2,1,1);
plot(abs(STF_time), '-o'); grid on;
xlabel('Sample index'); ylabel('Magnitude');
title('Original STF magnitude (transmitted)');

subplot(2,1,2);
plot(abs(rx_stf), '-o'); grid on;
xlabel('Sample index'); ylabel('Magnitude');
title('Received STF magnitude (after channel + noise)');
saveas(gcf, 'stf_orig_vs_rx.png');
fprintf('Saved figure: stf_orig_vs_rx.png\n');

%% 8) Quick diagnostic prints
% Compute approximate SNR on STF (signal power / noise power)
sig_power = mean(abs(attenuation * exp(1j*phase_shift) * STF_time).^2);
noise_power_est = mean(abs(rx_stf - attenuation*exp(1j*phase_shift).*phase_drift(stf_start:stf_end).*STF_time).^2);
fprintf('Approx STF signal power (post-attenuation): %.3e\n', sig_power);
fprintf('Approx noise+residual power on received STF: %.3e\n', noise_power_est);
