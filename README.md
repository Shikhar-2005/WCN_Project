# 5G NR Downlink Physical Layer: MIMO-OFDM Simulation

This repository contains a comprehensive MATLAB simulation of a 5G New Radio (NR) Downlink Physical Layer. The simulation evaluates the performance of a 2x2 Multiple-Input Multiple-Output (MIMO) Orthogonal Frequency Division Multiplexing (OFDM) architecture under 3GPP standards.

## Key Features
- **Scalable Numerology ($\mu$)**: Supports flexible subcarrier spacing (e.g., $\mu=0$ for 15 kHz and $\mu=1$ for 30 kHz).
- **MIMO-OFDM Architecture**: Implements 2x2 spatial multiplexing with a 512-point FFT and 16-QAM modulation.
- **3GPP TDL-A Channel Model**: Simulates a realistic highly frequency-selective multipath fading channel (300ns delay spread) instead of a generic Rayleigh channel.
- **Linear Equalization**: Compares the Bit Error Rate (BER) performance of Zero-Forcing (ZF) and Minimum Mean Square Error (MMSE) equalizers over a range of Signal-to-Noise Ratios (SNR).

## How to Run
1. Open MATLAB.
2. Navigate to the project directory.
3. Run the primary simulation script:
   ```matlab
   run('MIMO_OFDM_ZF_MMSE_Compare.m')
   ```
4. The script will output empirical BER data to the console and automatically generate a plot visualizing the performance comparison.

## Contributor
- Shikhar Srivastava (@Shikhar-2005)
