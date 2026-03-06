% Part 4: Synchronization, CFO correction, and LTF-based channel estimation
clear; close all; clc;

% Load received signal and known training fields
W2 = load('ofdm_part2_rx.mat','rx_signal','idle_zeros');
rx = W2.rx_signal;
idle_zeros = W2.idle_zeros;

W1 = load('ofdm_part1_workspace.mat','STF_time','LTF_time');
STF_time = W1.STF_time;
LTF_time = W1.LTF_time;

% Params
N = 64;
len_STF = length(STF_time);   % should be 160
len_LTF = length(LTF_time);   % should be 128

% 1) Fine packet start using cross-correlation with known STF
c = abs(conv(rx, flipud(conj(STF_time)), 'valid'));
[~, stf_start] = max(c);
ltf_start = stf_start + len_STF;

% 2) Extract LTF rx symbols
if ltf_start + len_LTF - 1 > length(rx)
    error('LTF region exceeds rx length');
end
ltf1 = rx(ltf_start : ltf_start + N - 1);
ltf2 = rx(ltf_start + N : ltf_start + 2*N - 1);

% 3) CFO estimate from LTF pair
phi = angle(sum(conj(ltf1) .* ltf2));
est_freq_norm = phi / (2 * pi * N);

% 4) Correct CFO on full rx
n = (0:length(rx)-1).';
rx_corrected = rx .* exp(-1j * 2*pi*est_freq_norm * n);

% 5) Build known transmitted LTF frequency vector in centered order
data_theory = [(-26:-22), (-20:-8), (-6:-1), (1:6), (8:20), (22:26)];
pilot_theory = [-21, -7, 7, 21];
active_theory = [data_theory, pilot_theory];
active_idx = active_theory + 33; % MATLAB indices

% deterministic BPSK pattern used at TX
alt2 = repmat([1; -1], ceil(length(active_idx)/2), 1);
alt2 = alt2(1:length(active_idx));
S_LTF = zeros(N,1);
S_LTF(active_idx) = alt2;   % S_LTF is centered-frequency vector

% 6) FFT of received LTF symbols using fftshift (centered bins)
Y1 = fftshift(fft(rx_corrected(ltf_start : ltf_start + N - 1), N));
Y2 = fftshift(fft(rx_corrected(ltf_start + N : ltf_start + 2*N - 1), N));
Y_avg = 0.5 * (Y1 + Y2);

% 7) Compute H_est only on active bins (S_LTF non-zero
tol_small = 1e-12;
active_bins = find(abs(S_LTF) > tol_small);
H_est = zeros(N,1);
H_est(active_bins) = Y_avg(active_bins) ./ S_LTF(active_bins);

% 8) Protect against tiny/zero H and normalize on data tones
data_idx = data_theory + 33;
% adaptive floor: 0.1% of mean magnitude on data tones or absolute min
mean_H = mean(abs(H_est(data_idx)));
floor_val = max(1e-9, mean_H * 1e-3);
mask = abs(H_est) < floor_val;
if any(mask)
    H_est(mask) = floor_val .* exp(1j * angle(H_est(mask)));
end
% normalize so average |H| on data tones is 1 (makes equalization stable)
scale_H = mean(abs(H_est(data_idx)));
if scale_H ~= 0
    H_est = H_est / scale_H;
end

% Plot and save channel magnitude estimatess
figure('Color','w');
stem(1:N, abs(H_est), 'Marker','none'); hold on;
% mark active data tone indices for clarity
plot(data_idx, abs(H_est(data_idx)), 'ro', 'MarkerSize',4, 'LineWidth',1);
xlabel('FFT bin (MATLAB index)'); ylabel('|H[k]|');
title('Coarse channel magnitude estimate |H[k]| (from LTF)');
legend({'|H[k]| (all bins)', 'Active data tones'}, 'Location','northeast');
xlim([1 N]);
grid on;
saveas(gcf, 'ltf_channel_est.png');
close(gcf);
% --- end plot ---


% Save outputs for part5
save('ofdm_part4_sync.mat','rx_corrected','ltf_start','H_est','stf_start','est_freq_norm');
fprintf('Saved ofdm_part4_sync.mat | stf_start=%d ltf_start=%d est_freq_norm=%.6e\n', stf_start, ltf_start, est_freq_norm);
