% ofdm_part5_fixed.m
% Part 5: Equalization, demodulation and BER
clear; close all; clc;

% Load TX bits if available and part4 outputs
W1 = load('ofdm_part1_workspace.mat');
if isfield(W1,'bits')
    tx_bits = W1.bits(:);
else
    tx_bits = [];
end
W4 = load('ofdm_part4_sync.mat','rx_corrected','ltf_start','H_est');
rx_corrected = W4.rx_corrected;
ltf_start = W4.ltf_start;
H_est = W4.H_est;

% Params
N = 64; CP = 16;
samples_per_symbol = N + CP;
data_theory = [(-26:-22), (-20:-8), (-6:-1), (1:6), (8:20), (22:26)];
data_matlab_idx = data_theory + 33;

% Extract data region
LTF_len = 128;
data_start = ltf_start + LTF_len;
rx_data = rx_corrected(data_start:end);
N_ofdm_rx = floor(length(rx_data) / samples_per_symbol);
fprintf('Detected %d full OFDM symbols in data region\n', N_ofdm_rx);
if N_ofdm_rx < 1, error('No OFDM symbols found'); end

% Guard H_est (tiny floor) - keep already-normalized H_est but protect any tiny bins
H_safe = H_est;
tiny = abs(H_safe) < 1e-6;
if any(tiny)
    H_safe(tiny) = 1e-6 .* exp(1j * angle(H_safe(tiny)));
    fprintf('Applied floor to %d H bins\n', sum(tiny));
end

% Allocate
N_data = length(data_matlab_idx);
rx_eq_syms = complex(zeros(N_ofdm_rx, N_data));

% Loop through OFDM symbols
for sym_idx = 1:N_ofdm_rx
    start_idx = (sym_idx-1)*samples_per_symbol + 1;
    block = rx_data(start_idx : start_idx + samples_per_symbol - 1);
    ofdm_no_cp = block(CP+1 : CP+N);
    % Use fftshift to match H_est ordering
    Y = fftshift(fft(ofdm_no_cp, N));
    X_eq = Y ./ H_safe;
    rx_eq_syms(sym_idx, :) = X_eq(data_matlab_idx).';
end

% Flatten and demap QPSK
rx_eq_flat = rx_eq_syms.'; rx_eq_flat = rx_eq_flat(:);
% normalize for decision (global)
rx_eq_flat = rx_eq_flat / mean(abs(rx_eq_flat));

sym_map = [1+0j, 0+1j, 0-1j, -1+0j].';
bit_map = [0 0; 0 1; 1 0; 1 1];
N_sym = length(rx_eq_flat);
rx_bits = zeros(2*N_sym,1);
for i=1:N_sym
    d2 = abs(rx_eq_flat(i) - sym_map).^2;
    [~, idx] = min(d2);
    rx_bits(2*i-1:2*i) = bit_map(idx,:).';
end
fprintf('Recovered %d QPSK symbols -> %d bits\n', N_sym, length(rx_bits));

% BER
if ~isempty(tx_bits)
    N_comp = min(length(tx_bits), length(rx_bits));
    bit_errors = sum(tx_bits(1:N_comp) ~= rx_bits(1:N_comp));
    ber = bit_errors / N_comp;
    fprintf('Bit errors = %d / %d (BER = %.3e)\n', bit_errors, N_comp, ber);
else
    fprintf('No tx bits found -> skipping BER\n');
end

% save and plot
figure('Color','w'); plot(real(rx_eq_flat), imag(rx_eq_flat), '.', 'MarkerSize',6); grid on; axis equal;
xlabel('I'); ylabel('Q'); title('Equalized QPSK Constellation');
saveas(gcf,'equalized_constellation.png');
save('ofdm_part5_results.mat','ber','bit_errors','rx_bits','rx_eq_syms');
fprintf('Saved ofdm_part5_results.mat and equalized_constellation.png\n');
