# VSDBabySoC: Task 20, VCD Post-Processing and Spectrum

## Overview
The **VSDBabySoC** is a simple SoC (System-on-Chip) design incorporating a RISC-V processor (`rvmyth`), a PLL (`avsdpll`) and a DAC (`avsddac`). This task simulates it (pre-synthesis, Icarus Verilog + GTKWave), then post-processes the VCD in Python: it extracts the real-valued DAC output `OUT` versus time, resamples it uniformly, plots it and computes an FFT. The prediction was made **by hand before simulating**.

The first run showed a peak of 0.925 V instead of the predicted 3.05 V. The cause was a 1-bit `VREFH` port in the top module. It was fixed and re-run (see section 5), and both sets of results are kept in the repo.

- Verilog source: https://github.com/manili/VSDBabySoC
- Hint repo: https://github.com/hemanthkumardm/SFAL-VSD-SoC-Journey/tree/main/12.%20VSDBabySoC%20Project

## Project Structure
```txt
VSDBabySoC/
├── src/
│   ├── include/                 # sandpiper.vh and other header files
│   └── module/                  # vsdbabysoc.v (fixed), vsdbabysoc_before_fix.v (original),
│                                # avsdpll.v, avsddac.v, rvmyth.tlv, testbench.v ...
├── output/
│   ├── compiled_tlv/            # rvmyth.v, rvmyth_gen.v (generated from rvmyth.tlv)
│   └── pre_synth_sim/           # pre_synth_sim.vcd (after fix), pre_synth_sim_before_fix.vcd
├── scripts/
│   └── vcd_spectrum.py          # Task 20: VCD parser + resampler + FFT
├── analysis/                    # plots, resampled CSV and log, run after the fix
├── analysis_before_fix/         # same outputs from the first (original) run
├── screenshots/                 # hand-drawn pages, terminal and GTKWave screenshots
└── README.md
```

## Requirements
Icarus Verilog, GTKWave, Python 3 with `numpy` and `matplotlib`, and `sandpiper-saas` (installed in a venv) to generate `rvmyth.v` from `rvmyth.tlv`. Unix-like environment (tested on WSL Ubuntu).

---

## 1. Hand-drawn block diagram / pictorial explanation
![Hand-drawn block diagram](screenshots/block_diagram.jpeg)

**Notes on the diagram**

- **PLL:** CLK period = REF period / 8, so f_REF = 3.53 MHz gives f_CLK = 28.24 MHz.
- **rvmyth:** register r17 changes every 5 clocks, so the DAC input steps every 177 ns. The peak value on `RV_TO_DAC[9:0]` is D = 946.
- **DAC:** OUT = D / 1023 × VREFH, with VREFL = 0 V. The `.VREFL` port connection is commented out in `vsdbabysoc.v`, so it reads 0.
- **VREFH bug (before the fix):** the testbench drives a real 3.3 V, but the top-level port was declared `input wire VREFH`, a 1-bit wire. The value was cut to 1, so the DAC saw 1.0 V and OUT peaked at 0.925 V.
- **VREFH fix (after):** the port is now `input wire real VREFH`, so the DAC sees 3.3 V and OUT peaks at 3.05 V. The original file is kept as `src/module/vsdbabysoc_before_fix.v`.

## 2. Hand-drawn solution: predictions, calculations, Step 4 answers

**Calculations and predictions (made before simulating):**
![Expected calculation](screenshots/expected_calculation.jpeg)

**Expected graph of OUT:**
![Expected graph](screenshots/expected_graph.jpeg)

**Answers to Step 4 (why a stepped DAC output has energy near the clock frequency; resampling rate that avoids aliasing):**
![Step 4 answers](screenshots/step4_answers.jpeg)

Summary of the predictions (sources in brackets):

| Quantity | Predicted | Source |
|---|---|---|
| f_REF | 3.53 MHz | `testbench.v`: REF flips every 141.665 ns (`#100` + `#(83.33/2)`) |
| f_CLK | 28.2 MHz | `avsdpll.v`: `period = refpd / 8` |
| Program output (r17) | 0, 1, 3, 6 … 946 … back to 0: parabola with a cusp at the peak | `rvmyth.tlv` assembly |
| Cycles per loop pass | 5 (a taken branch costs 2 extra cycles) | `rvmyth.tlv`, `$valid` logic |
| N (clocks per period) | about 421 | 208 + 208 + 5 |
| Fundamental f0 | about 67 kHz | f_CLK / N |
| Peak of OUT | 3.05 V | 946/1023 × 3.3 V (assumed VREFH = 3.3 V) |
| Harmonics | strong, falling as 1/n² (H2 about −12 dB, H3 about −19 dB), even and odd | Fourier series of t² |
| Images | near multiples of f_CLK/5, about 5.65 MHz | output held for 5 clocks |

---

## 3. Code
All code is in this repo: `src/module/*.v`, `src/module/rvmyth.tlv`, `src/module/testbench.v`, `src/include/*.vh`, `scripts/vcd_spectrum.py`.

**Python script:** [`scripts/vcd_spectrum.py`](scripts/vcd_spectrum.py)

**What `vcd_spectrum.py` does:** parses the VCD (no external library), picks the real-valued `OUT` of the DAC, measures f_CLK and f_REF from rising edges, resamples `OUT` at 32 × f_CLK with a zero-order hold (each sample takes the last value at or before its time), removes DC, applies a Hann window, computes the FFT, prints the top peaks and saves plots and a CSV. The optional `--f0` argument sets where the harmonic markers are drawn.

### Module descriptions

<details>
<summary><strong>vsdbabysoc.v (Top-Level SoC Module)</strong></summary>

Top-level module that integrates the rvmyth, pll and dac modules. [VSDBabySoC](https://github.com/manili/VSDBabySoC.git)

- Inputs: `reset` (resets the core), `VCO_IN`, `ENb_CP`, `ENb_VCO`, `REF` (PLL control signals), `VREFH` (DAC reference voltage, declared `input wire real` after the fix).
- Outputs: `OUT` (analog output from the DAC).
- Internal connections: `RV_TO_DAC` (10-bit bus from the RISC-V core to the DAC), `CLK` (clock generated by the PLL).
</details>

<details>
<summary><strong>rvmyth (RISC-V core, TL-Verilog)</strong></summary>

A simple RISC-V based processor producing a 10-bit digital output (`OUT`) for the DAC. [rvmyth](https://github.com/kunalg123/rvmyth/)

- Inputs: `CLK` (from the PLL), `reset`.
- Output: `OUT[9:0]`, taken from register r17 of the running program.
</details>

<details>
<summary><strong>avsdpll.v (PLL model)</strong></summary>

Behavioural phase-locked loop model that generates the clock for the core: CLK period = REF period / 8. [Introduction](https://github.com/ireneann713/PLL.git), [avsdpll](https://github.com/lakshmi-sathi/avsdpll_1v8.git)

- Inputs: `VCO_IN`, `ENb_CP`, `ENb_VCO`, `REF`.
- Output: `CLK`.
</details>

<details>
<summary><strong>avsddac.v (DAC model)</strong></summary>

Converts the 10-bit value to a real-valued voltage: `OUT = VREFL + (D/1023) × (VREFH − VREFL)`. [avsddac](https://github.com/vsdip/rvmyth_avsddac_interface.git)

- Inputs: `D[9:0]`, `VREFH`, `VREFL`.
- Output: `OUT` (real).
</details>

### Testbench
`testbench.v` initialises the signals, generates REF, and dumps the waveform (`pre_synth_sim.vcd` or `post_synth_sim.vcd`). Stimulus: `reset` high at 20 ns and low at 120 ns, `VREFH = 3.3`, REF toggled every 141.665 ns for 600 iterations (about 85 µs), then `$finish`.

---

## 4. Simulation: inputs and outputs (baseline run, before the VREFH fix)

This is the first run, made with the original `vsdbabysoc.v`. Its VCD is kept as `output/pre_synth_sim/pre_synth_sim_before_fix.vcd` and its analysis outputs are in `analysis_before_fix/`.

### Step 1: Baseline pre-synthesis simulation

**INPUT (commands):**
```bash
python3 -m venv ~/vsd-venv && source ~/vsd-venv/bin/activate
pip install pyyaml click sandpiper-saas

mkdir -p output/compiled_tlv output/pre_synth_sim
sandpiper-saas -i src/module/rvmyth.tlv -o rvmyth.v \
    --bestsv --noline -p verilog --outdir output/compiled_tlv

iverilog -o output/pre_synth_sim/pre_synth_sim.out -DPRE_SYNTH_SIM \
    src/module/testbench.v \
    -I src/include -I src/module -I output/compiled_tlv
cd output/pre_synth_sim
./pre_synth_sim.out
ls -lh
gtkwave pre_synth_sim.vcd
```
`-DPRE_SYNTH_SIM` defines the macro used for conditional compilation in the testbench.

**OUTPUT, terminal log:** the simulation finishes at 84999000 ps (about 85 µs) and writes `pre_synth_sim.vcd` (1.5 MB).
![Terminal commands](screenshots/terminal_commands.png)

**OUTPUT, GTKWave, full run (0 to 85 µs):** REF, reset, CLK, RV_TO_DAC and the real-valued DAC `OUT`. Six humps are visible, each about 14.9 µs wide.
![Full run](screenshots/85microseconds.png)

**OUTPUT, GTKWave, first 20 µs:** the first hump of `OUT` peaks at about 8 µs.
![First period](screenshots/0_to_16_microseconds.png)

**OUTPUT, GTKWave, end of run (about 84.5 to 85 µs):** 8 CLK cycles per REF cycle. `RV_TO_DAC` (hex) steps down through 0x210, 0x1F0, 0x1D1, 0x1B3, 0x196 (528, 496, 465, 435, 406). Each value lasts about 177 ns = 5 CLK cycles, and the step size shrinks by one each time (32, 31, 30, 29), as the down loop of the program predicts.
![8 CLK cycles per REF](screenshots/8cycle.png)

### Step 2: Python analysis (baseline run)

**INPUT:**
```bash
python3 scripts/vcd_spectrum.py output/pre_synth_sim/pre_synth_sim.vcd --list
python3 scripts/vcd_spectrum.py output/pre_synth_sim/pre_synth_sim.vcd \
    --scope dac --f0 67070 --outdir analysis | tee analysis/analysis_log.txt
```
(The outputs of this run now live in `analysis_before_fix/`.)

**OUTPUT, log (`analysis_before_fix/analysis_log.txt`):**
```
Analog signal: vsdbabysoc_tb.uut.dac.OUT
f_CLK = 28.2358 MHz, f_REF = 3.5295 MHz (CLK/REF = 8.00)
Resampled at fs = 903.546 MHz (32 x f_CLK), N = 76767, window = 84.96 us, df = 11770.0 Hz

Measured fundamental ~ 70.620 kHz
Top spectral peaks:
        11.770 kHz    -42.58 dB   (=   0.17 x fund)
        70.620 kHz     -9.28 dB   (=   1.00 x fund)
       129.470 kHz    -22.04 dB   (=   1.83 x fund)
       200.090 kHz    -27.90 dB   (=   2.83 x fund)
       270.710 kHz    -33.37 dB   (=   3.83 x fund)
       329.560 kHz    -38.03 dB   (=   4.67 x fund)
       400.179 kHz    -40.33 dB   (=   5.67 x fund)
       470.799 kHz    -42.51 dB   (=   6.67 x fund)
       541.419 kHz    -46.01 dB   (=   7.67 x fund)
      5637.823 kHz    -46.89 dB   (=  79.83 x fund)

Strongest component near f_CLK: 22.5984 MHz, -58.83 dB (-49.5 dB vs fundamental)
```
Time-domain check on the resampled CSV: min 0.0 V, max 0.9247 V, mean 0.313 V, peaks at 7.95, 22.86, 37.77, 52.68, 67.59 and 82.50 µs, **period 14.91 µs = 67.07 kHz = 421 clocks**.

**OUTPUT, plots (baseline run):**

DAC output versus time (raw VCD steps and the uniform resampling) and the full spectrum:
![OUT and spectrum](analysis_before_fix/out_time_and_spectrum.png)

Zoom on the fundamental and harmonics (green lines at multiples of 67.07 kHz):
![Harmonics zoom](analysis_before_fix/spectrum_harmonics_zoom.png)

Zoom 0 to 35 MHz showing the images at multiples of f_CLK/5:
![Images zoom](analysis_before_fix/spectrum_images_zoom.png)

Digital signals extracted from the same VCD:
![Digital signals](analysis_before_fix/digital_signals.png)

---

## 5. Follow-up after feedback

### 5.1 Finding and fixing the VREFH problem
The baseline run showed a peak of 0.925 V, which is exactly 946/1023 × 1.0 V. The cause was in `src/module/vsdbabysoc.v`:

```verilog
// line 12, original
input  wire VREFH
// line 12, fixed
input  wire real VREFH
```

The testbench drives `VREFH` as a real 3.3 V, but the original top-level port was a 1-bit wire, so the DAC received 1.0 V. `avsddac.v` already declares `VREFH` as `wire real`, so the same style works at the top level. The port `VREFL` is still commented out in `vsdbabysoc.v`, so it reads 0, which matches the measured minimum of exactly 0 V. The original file is kept as `src/module/vsdbabysoc_before_fix.v`.

**INPUT (commands for the re-run):**
```bash
cp src/module/vsdbabysoc.v src/module/vsdbabysoc_before_fix.v
sed -i '12s/input  wire VREFH/input  wire real VREFH/' src/module/vsdbabysoc.v

mv analysis analysis_before_fix
mv output/pre_synth_sim/pre_synth_sim.vcd output/pre_synth_sim/pre_synth_sim_before_fix.vcd
mkdir -p analysis

iverilog -o output/pre_synth_sim/pre_synth_sim.out -DPRE_SYNTH_SIM \
    src/module/testbench.v \
    -I src/include -I src/module -I output/compiled_tlv
cd output/pre_synth_sim && ./pre_synth_sim.out && cd ../..

python3 scripts/vcd_spectrum.py output/pre_synth_sim/pre_synth_sim.vcd \
    --scope dac --f0 67070 --outdir analysis | tee analysis/analysis_log.txt
```

**OUTPUT, terminal after the fix:**
![Terminal after fix](screenshots/after_fix_terminal.png)

**OUTPUT, GTKWave after the fix:** a hump of `OUT` with the cursor on the peak, reading about 3.05 V. `VREFH` now shows 3.3 and `RV_TO_DAC` reaches 946 at the peak.
![Peak after fix](screenshots/after_fix_peak.png)

**OUTPUT, log after the fix (`analysis/analysis_log.txt`):**
```
Analog signal: vsdbabysoc_tb.uut.dac.OUT
f_CLK = 28.2358 MHz, f_REF = 3.5295 MHz (CLK/REF = 8.00)
Resampled at fs = 903.546 MHz (32 x f_CLK), N = 76767, window = 84.96 us, df = 11770.0 Hz

Measured fundamental ~ 70.620 kHz
Top spectral peaks:
        11.770 kHz    -32.21 dB   (=   0.17 x fund)
        70.620 kHz      1.09 dB   (=   1.00 x fund)
       129.470 kHz    -11.67 dB   (=   1.83 x fund)
       200.090 kHz    -17.53 dB   (=   2.83 x fund)
       270.710 kHz    -23.00 dB   (=   3.83 x fund)
       329.560 kHz    -27.66 dB   (=   4.67 x fund)
       400.179 kHz    -29.96 dB   (=   5.67 x fund)
       470.799 kHz    -32.14 dB   (=   6.67 x fund)
       541.419 kHz    -35.64 dB   (=   7.67 x fund)
      5637.823 kHz    -36.52 dB   (=  79.83 x fund)

Strongest component near f_CLK: 22.5984 MHz, -48.46 dB (-49.5 dB vs fundamental)
```
Time-domain check on the new resampled CSV: min 0.0 V, max 3.0516 V, mean 1.034 V.

**OUTPUT, plots (after the fix):**

![OUT and spectrum, after fix](analysis/out_time_and_spectrum.png)

![Harmonics zoom, after fix](analysis/spectrum_harmonics_zoom.png)

![Images zoom, after fix](analysis/spectrum_images_zoom.png)

![Digital signals, after fix](analysis/digital_signals.png)

### 5.2 Before and after comparison
Harmonic and image levels are given relative to the fundamental.

| Item | Before fix | After fix |
|---|---|---|
| OUT maximum | 0.9247 V | 3.0516 V |
| OUT mean | 0.313 V | 1.034 V (3.30 times larger) |
| Fundamental (FFT bin) | −9.28 dBV | +1.09 dBV (up 10.37 dB) |
| H2 | −12.8 dB | −12.8 dB |
| H3 | −18.6 dB | −18.6 dB |
| H4 | −24.1 dB | −24.1 dB |
| H5 / H6 / H7 / H8 | −28.8 / −31.1 / −33.2 / −36.7 dB | −28.8 / −31.1 / −33.2 / −36.7 dB |
| Image near f_CLK/5 (5.638 MHz) | −37.6 dB | −37.6 dB |
| 11.77 kHz line | −33.3 dB | −33.3 dB |
| Peak spacing, f_CLK | 14.91 µs, 28.2358 MHz | 14.91 µs, 28.2358 MHz |

The rise of 10.37 dB equals 20·log10(3.3), the ratio of the two reference voltages. Timing and all harmonic ratios are unchanged, so the fix changed only the amplitude scale, as expected. The measured peak of 3.0516 V now agrees with the hand prediction of 3.05 V (946/1023 × 3.3 V).

### 5.3 The 11.77 kHz component
The 11.77 kHz line equals 1 / 85 µs, the lowest non-zero FFT bin. A signal that repeats every 14.91 µs has no real energy there, so the line is not part of the periodic signal. The 85 µs record holds 5.7 periods, so its end does not join its start, and the energy leaks into the low bins. To test this, exactly 5 whole periods (5 × 421 clocks = 74.6 µs, starting at the first peak at 7.95 µs) were analysed:

```
1 13.41 kHz -240.0 dB
2 26.83 kHz -240.0 dB
3 40.24 kHz -240.0 dB
4 53.65 kHz -240.0 dB
5 67.07 kHz    0.0 dB   (fundamental)
6 80.48 kHz -240.0 dB
7 93.90 kHz -240.0 dB
8 107.31 kHz -240.0 dB
9 120.72 kHz -240.0 dB
10 134.14 kHz -12.4 dB  (second harmonic)
```
With a whole number of periods, the fundamental falls exactly on bin 5 (67.07 kHz, the predicted value) and the second harmonic on bin 10. Every other bin sits at the numerical floor of the script (−240 dB). So the 11.77 kHz line is a leakage artefact of the non-integer record length. The start-up segment (reset and the 40 MHz clock before the PLL settles) is part of the 85 µs record and may also contribute, but the two effects were not separated.

![Leakage test](screenshots/leakage_test.png)

---

## 6. Prediction vs measurement

| Item | Predicted | Measured |
|---|---|---|
| f_REF | 3.53 MHz | 3.5295 MHz |
| f_CLK | 28.2 MHz | 28.2358 MHz (CLK/REF = 8.00) |
| N (clocks per period) | 421 | 14.91 µs / 35.42 ns = 421 |
| Fundamental f0 | about 67 kHz | 67.07 kHz (peak spacing and 5-period FFT); FFT bin of the 85 µs record 70.62 kHz |
| H2 / H3 / H4 (relative to f0) | −12 / −19 / −24 dB | −12.8 / −18.6 / −24.1 dB |
| H5 / H6 / H7 / H8 | −28 / −31 / −34 / −36 dB | −28.8 / −31.1 / −33.2 / −36.7 dB |
| Image near f_CLK/5 | about 5.65 MHz | 5.638 MHz, 37.6 dB below f0 |
| Peak of OUT | 3.05 V | 0.925 V before the fix, **3.05 V (3.0516 V) after the fix** |

---

## 7. Conclusion
1. Predicted f_CLK = 28.2 MHz, N = 421 clocks and f0 about 67 kHz. The simulation gave f_CLK = 28.236 MHz (exactly 8 × f_REF) and a peak spacing of 14.91 µs, which is 421 clocks and 67.07 kHz. The FFT bin of the full record reads 70.62 kHz only because the 85 µs run holds 5.7 periods (11.77 kHz resolution, leakage).
2. Harmonics H2 to H8 measured −12.8 to −36.7 dB relative to f0, close to the predicted 1/n² decay, which confirms the parabola-with-a-cusp shape. Image energy appears near multiples of f_CLK/5 (measured 5.638 MHz) because each value is held for 5 clocks.
3. The first run gave a 0.925 V peak instead of the predicted 3.05 V. The top module declared `VREFH` as a 1-bit wire, so the testbench's real 3.3 V reached the DAC as 1.0 V. After changing the port to `input wire real VREFH`, the peak is 3.05 V and the fundamental rose by 10.37 dB, while frequencies and harmonic ratios stayed the same.
4. The 11.77 kHz line is leakage from the non-integer record length. An FFT over exactly 5 periods puts the fundamental on one bin at 67.07 kHz and leaves every other non-harmonic bin empty.
