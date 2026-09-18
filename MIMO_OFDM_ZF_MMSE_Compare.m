% MIMO_OFDM_ZF_MMSE_Compare.m
% 5G New Radio (NR) Downlink Physical Layer Simulation
% 2x2 MIMO-OFDM with Scalable Numerology over TDL-A Channel

clear; clc; close all;

% 5G NR Simulation Parameters
N_iter = 1000;       % Number of OFDM symbols per SNR (reduced for speed)
N_fft = 512;         % FFT size (standard for 5G)
N_tx = 2;            % Number of transmit antennas
N_rx = 2;            % Number of receive antennas
SNR_dB = 0:5:30;     % SNR range
mod_order = 16;      % 16-QAM for 5G downlink
M = mod_order;
k = log2(M);

% Numerology parameters (mu = 0 and mu = 1)
mu_values = [0, 1];
numerology_names = {'\mu = 0 (15 kHz)', '\mu = 1 (30 kHz)'};

% Physical Channel: 3GPP TDL-A Approximation (Delay Spread = 300ns)
DS = 300e-9; 

% Initialize BER arrays
BER_ZF = zeros(length(mu_values), length(SNR_dB));
BER_MMSE = zeros(length(mu_values), length(SNR_dB));

figure('Position', [100, 100, 800, 600]);

for mu_idx = 1:length(mu_values)
    mu = mu_values(mu_idx);
    
    % Subcarrier spacing and sampling rate
    delta_f = (2^mu) * 15e3; 
    Fs = N_fft * delta_f;
    Ts = 1 / Fs;
    
    % 5G CP Length (approx 7% of symbol duration)
    N_cp = round(0.07 * N_fft);
    
    % Calculate number of channel taps based on Delay Spread and Ts
    L = max(1, ceil(DS / Ts)); 
    % For TDL-A we use an exponential power delay profile
    pdp = exp(- (0:L-1)); 
    pdp = pdp / sum(pdp); % Normalize power
    
    for snr_idx = 1:length(SNR_dB)
        snr = SNR_dB(snr_idx);
        SNR_linear = 10^(snr/10);
        
        errors_zf = 0;
        errors_mmse = 0;
        total_bits = 0;
        
        for iter = 1:N_iter
            % Generate random bits
            tx_bits = randi([0 1], N_fft * N_tx * k, 1);
            
            % 16-QAM Modulation
            tx_sym_stream = qammod(tx_bits, M, 'InputType', 'bit', 'UnitAveragePower', true);
            tx_sym = reshape(tx_sym_stream, N_fft, N_tx);
            
            % OFDM Mod (IFFT)
            tx_time = ifft(tx_sym, N_fft) * sqrt(N_fft);
            
            % Add CP
            tx_time_cp = [tx_time(end-N_cp+1:end, :); tx_time];
            
            % 3GPP TDL-A Fading Channel Matrix Generation
            H_time = zeros(N_rx, N_tx, L);
            for rx = 1:N_rx
                for tx = 1:N_tx
                    % i.i.d Rayleigh fading per tap, scaled by PDP
                    H_time(rx, tx, :) = sqrt(pdp/2) .* (randn(1, L) + 1i*randn(1, L));
                end
            end
            
            % Initialize receive signal
            rx_time_cp = zeros(size(tx_time_cp, 1) + L - 1, N_rx);
            
            % Pass through channel
            for rx = 1:N_rx
                for tx = 1:N_tx
                    rx_time_cp(:, rx) = rx_time_cp(:, rx) + conv(tx_time_cp(:, tx), squeeze(H_time(rx, tx, :)));
                end
            end
            
            % Add AWGN
            noise_var = N_tx / SNR_linear; 
            noise = sqrt(noise_var/2) * (randn(size(rx_time_cp)) + 1i*randn(size(rx_time_cp)));
            rx_time_cp = rx_time_cp + noise;
            
            % Receiver: Remove CP
            rx_time = rx_time_cp(N_cp+1:N_cp+N_fft, :);
            
            % OFDM Demod (FFT)
            rx_sym = fft(rx_time, N_fft) / sqrt(N_fft);
            
            % Frequency Domain Equalization
            H_freq = zeros(N_rx, N_tx, N_fft);
            for rx = 1:N_rx
                for tx = 1:N_tx
                    H_freq(rx, tx, :) = fft(squeeze(H_time(rx, tx, :)), N_fft);
                end
            end
            
            sym_eq_zf = zeros(N_fft, N_tx);
            sym_eq_mmse = zeros(N_fft, N_tx);
            
            for f = 1:N_fft
                H_f = squeeze(H_freq(:, :, f));
                y_f = rx_sym(f, :).';
                
                % ZF
                W_zf = pinv(H_f);
                sym_eq_zf(f, :) = (W_zf * y_f).';
                
                % MMSE
                W_mmse = inv(H_f' * H_f + (N_tx / SNR_linear) * eye(N_tx)) * H_f';
                sym_eq_mmse(f, :) = (W_mmse * y_f).';
            end
            
            % Demodulate
            bits_zf = qamdemod(sym_eq_zf(:), M, 'OutputType', 'bit', 'UnitAveragePower', true);
            errors_zf = errors_zf + sum(tx_bits ~= bits_zf(:));
            
            bits_mmse = qamdemod(sym_eq_mmse(:), M, 'OutputType', 'bit', 'UnitAveragePower', true);
            errors_mmse = errors_mmse + sum(tx_bits ~= bits_mmse(:));
            
            total_bits = total_bits + length(tx_bits);
        end
        
        BER_ZF(mu_idx, snr_idx) = errors_zf / total_bits;
        BER_MMSE(mu_idx, snr_idx) = errors_mmse / total_bits;
        
        fprintf('5G NR Numerology: %s, SNR: %2d dB, BER ZF: %e, BER MMSE: %e\n', numerology_names{mu_idx}, snr, BER_ZF(mu_idx, snr_idx), BER_MMSE(mu_idx, snr_idx));
    end
end

% Plotting
semilogy(SNR_dB, BER_ZF(1,:), 'b-o', 'LineWidth', 2, 'MarkerSize', 8); hold on;
semilogy(SNR_dB, BER_MMSE(1,:), 'b--s', 'LineWidth', 2, 'MarkerSize', 8);
semilogy(SNR_dB, BER_ZF(2,:), 'r-^', 'LineWidth', 2, 'MarkerSize', 8);
semilogy(SNR_dB, BER_MMSE(2,:), 'r--d', 'LineWidth', 2, 'MarkerSize', 8);

grid on;
xlabel('SNR (dB)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Bit Error Rate (BER)', 'FontSize', 12, 'FontWeight', 'bold');
title('5G NR MIMO-OFDM: Scalable Numerology (TDL-A Channel)', 'FontSize', 14, 'FontWeight', 'bold');
legend('ZF (\mu=0, 15kHz)', 'MMSE (\mu=0, 15kHz)', 'ZF (\mu=1, 30kHz)', 'MMSE (\mu=1, 30kHz)', 'Location', 'southwest', 'FontSize', 12);
set(gca, 'FontSize', 12);
ylim([1e-5 1]);

% Save plot
saveas(gcf, '5G_NR_MIMO_OFDM_Performance.png');
disp('Simulation complete. Plot saved as 5G_NR_MIMO_OFDM_Performance.png');
