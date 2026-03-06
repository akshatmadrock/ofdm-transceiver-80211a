# OFDM Transceiver — IEEE 802.11a (MATLAB)

Full implementation of an OFDM physical layer transceiver following the IEEE 802.11a standard, written in MATLAB for ECE 257A at UC San Diego.

---

## What It Does

This project builds a complete OFDM communication chain from scratch:

1. **Bit generation and QPSK modulation** — Random bit stream mapped to QPSK symbols across 48 data subcarriers
2. **OFDM framing** — IEEE 802.11a Short Training Field (STF) and Long Training Field (LTF) preamble generation
3. **Channel simulation** — Multipath fading channel with configurable delay taps
4. **Synchronization** — STF-based packet detection using auto-correlation (Schmidl-Cox style)
5. **Channel estimation** — LTF-based least-squares channel estimation per subcarrier
6. **Equalization** — Zero-forcing equalization using estimated channel
7. **BER analysis** — Bit error rate vs. SNR curves across modulation schemes

---

## Files

| File | Description |
|------|-------------|
| `ofdm_part1_workspace.m` | QPSK bit mapping, OFDM symbol construction, cyclic prefix |
| `ofdm_part2.m` | STF and LTF preamble generation |
| `ofdm_part3.m` | Multipath channel simulation |
| `ofdm_part4.m` | Packet detection via STF auto-correlation |
| `ofdm_part5.m` | LTF channel estimation, equalization, and BER |
| `HW_1_MATLAB_Files.zip` | Supporting starter files |

---

## Key Results

<img src="equalized_constellation.png" width="400" alt="Equalized QPSK constellation"/>
<img src="ofdm_psd.png" width="400" alt="OFDM power spectral density"/>
<img src="stf_selfcorr_metric_simple.png" width="400" alt="STF synchronization metric"/>
<img src="ltf_channel_est.png" width="400" alt="LTF channel estimation"/>

---

## IEEE 802.11a Parameters

| Parameter | Value |
|-----------|-------|
| FFT size | 64 |
| Cyclic prefix | 16 samples |
| Data subcarriers | 48 |
| Pilot subcarriers | 4 (at ±7, ±21) |
| Guard subcarriers | 12 |
| Modulation | QPSK (BPSK/16-QAM tested) |
| Preamble | 10× STF symbols + 2× LTF symbols |

---

## How to Run

Open any of the `ofdm_partN.m` files in MATLAB (R2022a or later) and press Run. Parts build on each other sequentially — run them in order (1 through 5) for the full chain.

---

## Course

ECE 257A — Digital Communications, UC San Diego
MS Computer Engineering, 2025

**Akshat Gupta** · [Portfolio](https://akshatmadrock.github.io)
