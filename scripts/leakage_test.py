#!/usr/bin/env python3
"""
leakage_test.py - FFT of OUT over a whole number of periods (no window).

Reads the resampled CSV written by vcd_spectrum.py (columns: time_s, OUT_V),
cuts exactly N_PERIODS periods starting at the first peak, takes the FFT with
a rectangular window (no tapering) and prints each low bin relative to the
fundamental.  If the record holds a whole number of periods, only the
fundamental (bin = N_PERIODS) and its harmonics (multiples of N_PERIODS)
should be non-zero.

Usage:
  python3 scripts/leakage_test.py analysis/out_resampled.csv
  python3 scripts/leakage_test.py analysis/out_resampled.csv --periods 5 --clocks 421 --oversample 32
"""
import argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("csv")
ap.add_argument("--periods", type=int, default=5, help="whole periods to analyse")
ap.add_argument("--clocks", type=int, default=421, help="CLK cycles per period")
ap.add_argument("--oversample", type=int, default=32,
                help="samples per CLK cycle used when the CSV was made")
ap.add_argument("--bins", type=int, default=10, help="how many bins to print")
a = ap.parse_args()

d = np.loadtxt(a.csv, delimiter=",", skiprows=1)
t, v = d[:, 0], d[:, 1]
dt = np.median(np.diff(t))
fs = 1.0 / dt

# start at the first peak (first sample at the maximum of the first 12 us)
first = t < 12e-6
i0 = int(np.argmax(v[first]))
n = a.periods * a.clocks * a.oversample          # exactly N whole periods
x = v[i0:i0 + n]
if len(x) < n:
    raise SystemExit("Record too short for that many periods.")
x = x - x.mean()

X = np.fft.rfft(x)                               # rectangular window
amp = 2 * np.abs(X) / n
f = np.fft.rfftfreq(n, dt)

ref = amp[a.periods]                             # fundamental sits on bin = periods
floor = 1e-12                                    # same display floor as vcd_spectrum.py
print(f"fs = {fs/1e6:.3f} MHz, start = {t[i0]*1e6:.2f} us, "
      f"window = {n*dt*1e6:.2f} us = {a.periods} periods, df = {f[1]/1e3:.2f} kHz")
for k in range(1, a.bins + 1):
    db = 20 * np.log10(max(amp[k], floor) / ref)
    tag = ""
    if k == a.periods:
        tag = "  (fundamental)"
    elif k == 2 * a.periods:
        tag = "  (second harmonic)"
    print(f"{k} {f[k]/1e3:.2f} kHz {db:7.1f} dB{tag}")
