close all; clc;

S = load('ofdm_part2_rx.mat', 'rx_signal', 'idle_zeros');
rx = S.rx_signal;
idle_zeros = S.idle_zeros;
N = length(rx);
fprintf('Loaded rx_signal (length=%d). idle_zeros=%d\n', N, idle_zeros);

% 1) Parameters
L = 16; % STF short repetition length (from HW / slides)
n_max = N - 2*L; % last n (0-based) where P[n] defined
if n_max <= 0
    error('Received signal too short for detection.');
end

% Preallocate
P = zeros(n_max+1,1); % complex correlation values
R = zeros(n_max+1,1); % energy normalization
M = zeros(n_max+1,1); % metric

% 2) Compute P[n], R[n], M[n]
% Use direct loop
for n = 0:n_max
    idx1 = n + (0:(L-1)) + 1; % MATLAB indices for first block
    idx2 = n + L + (0:(L-1)) + 1; % MATLAB indices for second block
    a = rx(idx1); b = rx(idx2);
    P(n+1) = sum( a .* conj(b) );
    R(n+1) = sum( abs(b).^2 );
    if R(n+1) > 0
        M(n+1) = (abs(P(n+1))^2) / (R(n+1)^2);
    else
        M(n+1) = 0;
    end
end

% 3) Plot metric and |P|
t = 0:n_max; % 0-based
figure;
subplot(2,1,1); plot(t, abs(P), '-'); grid on;
xlabel('n (0-based)'); ylabel('|P[n]|'); title('Autocorrelation magnitude |P[n]|');
subplot(2,1,2); plot(t, M, '-'); grid on;
xlabel('n (0-based)'); ylabel('M[n]'); title('Detection metric M[n]');
saveas(gcf, 'stf_selfcorr_metric_simple.png');

% 4) Detect peaks (local maxima)
% find local maxima that exceed threshold*max(M)
threshold = 0.5 * max(M); % start with 0.5; adjust if needed
is_peak = false(size(M));
for k = 2:length(M)-1
    if M(k) > M(k-1) && M(k) > M(k+1) && M(k) >= threshold
        is_peak(k) = true;
    end
end
peak_inds = find(is_peak) - 1; % convert back to 0-based n
if isempty(peak_inds)
    % fallback: global maximum
    [~, imax] = max(M);
    peak_inds = imax - 1;
    warning('No local maxima above threshold. Using global max.');
end

% 5) Report results
fprintf('Detected %d peak(s) in M\n', length(peak_inds));
for i=1:length(peak_inds)
    n0 = peak_inds(i); % 0-based
    matlab_idx = n0 + 1; % MATLAB index for first STF block
    fprintf(' Peak %d: n = %d (MATLAB index = %d), M = %.4f\n', i, n0, matlab_idx, M(n0+1));
end
fprintf(' Expected STF start (idle zeros + 1) = %d (MATLAB index)\n', idle_zeros + 1);

% 6) Visualize detections on received magnitude
figure;
plot(abs(rx)); hold on; grid on;
yl = ylim();
for i=1:length(peak_inds)
    xline(peak_inds(i)+1, '--r', ['det' num2str(i)]);
end
xlabel('Sample index (MATLAB)'); ylabel('|r[n]|'); title('Received magnitude with detection indices');
saveas(gcf, 'stf_detection_results_simple.png');

% Save outputs for later parts
save('ofdm_part3_detection_simple.mat', 'P', 'R', 'M', 'peak_inds', 'idle_zeros');
fprintf('Saved stf_selfcorr_metric_simple.png and stf_detection_results_simple.png\n');