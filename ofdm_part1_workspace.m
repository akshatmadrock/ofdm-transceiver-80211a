clear; close all; clc;

N = 64;              % IFFT/FFT size
CP = 16;             % Cyclic prefix length
N_bits = 4160;       % # bits to generate
bps = 2;             % bits per symbol for QPSK
N_data = 48;         % number of data subcarriers per OFDM symbol
pilot_theory = [-21, -7, 7, 21];   % pilot subcarrier indices in IEEE theoretical numbering

%% 1) Generate bits and map to QPSK 
bits = randi([0 1], N_bits, 1);

% reshape into pairs (each row is [b1 b2])
bitPairs = reshape(bits, 2, []).';   % size -> (N_bits/2) x 2

% Symbol mapping (mapping used in discussion slides)
% Bits -> index mapping: [b1 b2] -> index = b1*2 + b2 + 1
% symbol_map: idx=1 -> 00, idx=2 -> 01, idx=3 -> 10, idx=4 -> 11
symbol_map = [1+0j, 0+1j, 0-1j, -1+0j];  % chosen QPSK mapping
idx = bitPairs(:,1)*2 + bitPairs(:,2) + 1;
qpsk_symbols = symbol_map(idx).' ;   % column vector (complex)

%% 2) Group QPSK symbols into OFDM data frames
num_symbols = length(qpsk_symbols);
N_ofdm = ceil(num_symbols / N_data); % number of OFDM symbols needed
pad_len = N_ofdm * N_data - num_symbols % zero-pad to fill last OFDM symbol
qpsk_symbols = [qpsk_symbols; zeros(pad_len,1)]; % pad with zeros

% reshape into matrix: each column contains the 48 data symbols for one OFDM symbol
data_matrix = reshape(qpsk_symbols, N_data, N_ofdm);  % size 48 x N_ofdm

%% 3) Create full 64-bin OFDM symbol 
% matlab_idx = theory_idx + 33  (since theory -32 -> matlab 1; theory 0 -> matlab 33)

% Build the list of data subcarrier theoretical indices
% Data occupy: -26..-1 and +1..+26 but remove pilot locations
data_theory = [(-26:-22), (-20:-8), (-6:-1), (1:6), (8:20), (22:26)];
data_idx = data_theory + 33; % shift to MATLAB indices

% Pilots
pilot_idx = pilot_theory + 33;

% Preallocate OFDM frequency-domain array: 64 x N_ofdm
OFDM_freq = zeros(N, N_ofdm);

% Insert data and pilots for each OFDM symbol
pilot_value = 1+0j;   % use 1 (BPSK) for pilots for simplicity
for k = 1:N_ofdm
    OFDM_freq(data_idx, k) = data_matrix(:, k); % place 48 data symbols
    OFDM_freq(pilot_idx, k) = pilot_value; % set pilots
end

%% 4) IFFT and cyclic prefix
% Preallocate tx signal:
samples_per_symbol = N + CP;
tx_len = N_ofdm * samples_per_symbol;
tx_signal = zeros(tx_len,1);

ptr = 1;
for k = 1:N_ofdm
    % NOTE: our OFDM_freq columns are arranged as [-32 ... -1 0 +1 ... +31] in indices 1..64
    % ifft expects DC at index 1, so use ifftshift before ifft
    x_time = ifft(ifftshift(OFDM_freq(:,k)), N);   % 64 time-domain samples
    % Extract cyclic prefix
    cp_part = x_time(end-CP+1:end);
    tx_sym_with_cp = [cp_part; x_time];  % 80 samples
    tx_signal(ptr:ptr+samples_per_symbol-1) = tx_sym_with_cp;
    ptr = ptr + samples_per_symbol;
end

% Verify length
fprintf('Total tx samples: expected %d, actual %d\n', tx_len, length(tx_signal));

%% 5) STF and LTF  (Manual minimal setup, no WLAN toolbox)

% Build STF: create frequency-domain tones spaced so time-domain repeats every 16 samples
S_short = zeros(N,1);
% pick 16 evenly spaced frequency bins (every 4th bin) to force 16-sample periodicity
freq_bins = 1:4:N;  % MATLAB indices 1,5,9,...,61 (16 bins)
% assign alternating phases (+1, -1) so time-domain magnitude is not constant
alt = repmat([1; -1], ceil(length(freq_bins)/2), 1);
alt = alt(1:length(freq_bins));
S_short(freq_bins) = alt;

% convert to time domain and extract one 16-sample block
tmp = ifft(ifftshift(S_short), N); % length-N time-domain vector
short_block = tmp(1:16); % one period (16 samples)
% repeat 10 times to form a 160-sample STF (like 802.11)
STF_time = repmat(short_block, 10, 1);  

% Build LTF: fill active subcarriers (−26..+26 excluding DC) with deterministic ±1 pattern
S_LTF = zeros(N,1);
active_theory = [data_theory, pilot_theory]; % uses earlier variables
active_idx = active_theory + 33; % MATLAB indices
% deterministic alternating +1/-1 pattern for reproducibility
alt2 = repmat([1; -1], ceil(length(active_idx)/2), 1);
alt2 = alt2(1:length(active_idx));
S_LTF(active_idx) = alt2;

% Convert to time domain to get one long symbol (64 samples).
ltf_single = ifft(ifftshift(S_LTF), N);

% LTF in 802.11 is two identical long symbols.
LTF_time = [ltf_single; ltf_single];

% Build transmit packet with these preambles
tx_packet = [STF_time; LTF_time; tx_signal];

%% 6) Plots and images
% Plot magnitude of STF (time domain)
figure;
plot(abs(STF_time));
xlabel('Sample index'); ylabel('Magnitude');
title('STF magnitude (time domain) - simplified example');
saveas(gcf, 'stf_magnitude.png');

% PSD of OFDM data (use tx_signal only, not STF/LTF)
figure;
pwelch(tx_signal, hamming(256), [], 256, 'centered');
title('Power Spectral Density of OFDM data');
saveas(gcf, 'ofdm_psd.png');

fprintf('Saved figures: stf_magnitude.png, ofdm_psd.png\n');

save('ofdm_part1_workspace.mat','bits','tx_signal','STF_time','LTF_time','tx_packet');
