#!/usr/bin/env python3
"""
vcd_spectrum.py - Task 20: VCD post-processing and spectrum for VSDBabySoC.

Parses a VCD file (no external VCD library), extracts the real-valued DAC
output OUT vs time, resamples it uniformly (zero-order hold, i.e. exactly what
a DAC does), plots it and computes an FFT.

Usage:
  python3 scripts/vcd_spectrum.py output/pre_synth_sim/pre_synth_sim.vcd --list
  python3 scripts/vcd_spectrum.py output/pre_synth_sim/pre_synth_sim.vcd \
          --oversample 32 --outdir analysis

Requires: numpy, matplotlib   (pip install numpy matplotlib)
"""
import argparse
import re
import sys
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

UNIT = {"fs": 1e-15, "ps": 1e-12, "ns": 1e-9, "us": 1e-6, "ms": 1e-3, "s": 1.0}


# ----------------------------------------------------------------- VCD parser
def parse_vcd(path):
    """Return (timescale_seconds, vars, changes).
    vars:    id -> dict(name, path, type, size)   (aliases share an id)
    changes: id -> list of (time_in_timescale_units, value)
    value is float for real vars, int (or None if x/z) for vectors/scalars.
    """
    with open(path, "r", errors="replace") as f:
        tok = f.read().split()

    timescale = 1e-9
    scope, vars_, changes = [], {}, {}
    i, n, t = 0, len(tok), 0
    in_defs = True

    while i < n:
        w = tok[i]
        if in_defs:
            if w == "$timescale":
                j = tok.index("$end", i)
                m = re.match(r"(\d+)\s*([a-z]+)", "".join(tok[i + 1:j]))
                if m:
                    timescale = int(m.group(1)) * UNIT[m.group(2)]
                i = j + 1
            elif w == "$scope":
                scope.append(tok[i + 2])
                i = tok.index("$end", i) + 1
            elif w == "$upscope":
                scope.pop()
                i = tok.index("$end", i) + 1
            elif w == "$var":
                j = tok.index("$end", i)
                vtype, size, vid, name = tok[i + 1], int(tok[i + 2]), tok[i + 3], tok[i + 4]
                full = ".".join(scope + [name])
                # keep every alias as its own entry, but share the id
                vars_.setdefault(vid, []).append(
                    dict(name=name, path=full, type=vtype, size=size))
                changes.setdefault(vid, [])
                i = j + 1
            elif w == "$enddefinitions":
                in_defs = False
                i = tok.index("$end", i) + 1
            else:
                i += 1
            continue

        # ---- value-change section
        if w.startswith("#"):
            t = int(w[1:])
            i += 1
        elif w.startswith("$"):          # $dumpvars, $end, ...
            i += 1
        elif w[0] in "rR":
            vid = tok[i + 1]
            try:
                changes[vid].append((t, float(w[1:])))
            except (ValueError, KeyError):
                pass
            i += 2
        elif w[0] in "bB":
            vid = tok[i + 1]
            bits = w[1:]
            val = int(bits, 2) if re.fullmatch(r"[01]+", bits) else None
            if vid in changes:
                changes[vid].append((t, val))
            i += 2
        elif w[0] in "01xXzZ" and len(w) > 1:
            vid = w[1:]
            val = int(w[0]) if w[0] in "01" else None
            if vid in changes:
                changes[vid].append((t, val))
            i += 1
        else:
            i += 1
    return timescale, vars_, changes


def find_var(vars_, name, want_real=None, contains=None):
    """Find (id, info) by exact signal name, optionally real-only / path filter."""
    hits = []
    for vid, infos in vars_.items():
        for info in infos:
            if info["name"] != name:
                continue
            if want_real is True and info["type"] != "real":
                continue
            if contains and contains not in info["path"]:
                continue
            hits.append((vid, info))
    return hits[0] if hits else (None, None)


# ----------------------------------------------------------------- helpers
def to_arrays(ch, ts):
    pts = [(t * ts, v) for t, v in ch if v is not None]
    return np.array([p[0] for p in pts]), np.array([p[1] for p in pts], dtype=float)


def estimate_clk_freq(vars_, changes, ts):
    vid, _ = find_var(vars_, "CLK")
    if vid is None:
        return None
    t, v = to_arrays(changes[vid], ts)
    rises = t[1:][(v[1:] == 1) & (v[:-1] == 0)]
    if len(rises) < 3:
        return None
    return 1.0 / np.median(np.diff(rises))


def zoh_resample(t, v, fs, t0, t1):
    grid = np.arange(t0, t1, 1.0 / fs)
    idx = np.clip(np.searchsorted(t, grid, side="right") - 1, 0, len(v) - 1)
    return grid, v[idx]


def top_peaks(f, mag_db, k=10, min_sep_bins=3):
    order = np.argsort(mag_db)[::-1]
    chosen = []
    for o in order:
        if o == 0:
            continue
        if all(abs(o - c) > min_sep_bins for c in chosen):
            chosen.append(o)
        if len(chosen) == k:
            break
    return sorted(chosen)


# ----------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vcd")
    ap.add_argument("--list", action="store_true", help="list all signals and exit")
    ap.add_argument("--out-name", default="OUT", help="analog signal name (real type)")
    ap.add_argument("--scope", default=None, help="substring of hierarchical path, e.g. dac")
    ap.add_argument("--fclk", type=float, default=None, help="CLK freq in Hz (else measured)")
    ap.add_argument("--oversample", type=float, default=32,
                    help="resample rate as multiple of f_CLK (default 32)")
    ap.add_argument("--tstart", type=float, default=0.0, help="discard before this time [s]")
    ap.add_argument("--tstop", type=float, default=None, help="stop time [s]")
    ap.add_argument("--outdir", default="analysis")
    ap.add_argument("--f0", type=float, default=None, help="fundamental [Hz] for harmonic markers")
    a = ap.parse_args()

    ts, vars_, changes = parse_vcd(a.vcd)
    print(f"timescale = {ts:g} s, {len(vars_)} VCD ids")

    if a.list:
        for vid, infos in vars_.items():
            for i in infos:
                print(f"{i['type']:6s} [{i['size']:>2d}]  {i['path']}  ({len(changes[vid])} changes)")
        return

    vid, info = find_var(vars_, a.out_name, want_real=True, contains=a.scope)
    if vid is None:
        sys.exit(f"No real-valued signal '{a.out_name}' found. Run with --list.")
    print(f"Analog signal: {info['path']}")
    t, v = to_arrays(changes[vid], ts)
    if len(t) < 10:
        sys.exit("Too few value changes on OUT - did the simulation run long enough?")

    fclk = a.fclk or estimate_clk_freq(vars_, changes, ts)
    if fclk is None:
        sys.exit("Could not measure CLK; pass --fclk.")
    # reference clock too (informational)
    rid, _ = find_var(vars_, "REF")
    fref = None
    if rid:
        tr, vr = to_arrays(changes[rid], ts)
        r = tr[1:][(vr[1:] == 1) & (vr[:-1] == 0)]
        if len(r) > 2:
            fref = 1.0 / np.median(np.diff(r))
    print(f"f_CLK = {fclk/1e6:.4f} MHz" + (f", f_REF = {fref/1e6:.4f} MHz (CLK/REF = {fclk/fref:.2f})" if fref else ""))

    fs = a.oversample * fclk
    t0 = max(a.tstart, t[0])
    t1 = a.tstop if a.tstop else t[-1]
    tg, vg = zoh_resample(t, v, fs, t0, t1)
    N = len(vg)
    print(f"Resampled at fs = {fs/1e6:.3f} MHz ({a.oversample:g} x f_CLK), N = {N}, "
          f"window = {(t1-t0)*1e6:.2f} us, df = {fs/N:.1f} Hz")

    # FFT: remove DC, Hann window, single-sided amplitude spectrum
    x = vg - vg.mean()
    w = np.hanning(N)
    X = np.fft.rfft(x * w)
    f = np.fft.rfftfreq(N, 1.0 / fs)
    amp = 2 * np.abs(X) / w.sum()
    amp_db = 20 * np.log10(np.maximum(amp, 1e-12))

    pk = top_peaks(f, amp_db, k=10)
    fund = f[pk[np.argmax(amp[pk])]]
    print(f"\nMeasured fundamental ~ {fund/1e3:.3f} kHz")
    print("Top spectral peaks:")
    for p in pk:
        print(f"  {f[p]/1e3:12.3f} kHz   {amp_db[p]:7.2f} dB   (= {f[p]/fund:6.2f} x fund)")

    near = (f > 0.8 * fclk) & (f < 1.2 * fclk)
    if near.any():
        j = np.argmax(amp_db * near - 1e9 * ~near)
        print(f"\nStrongest component near f_CLK: {f[j]/1e6:.4f} MHz, {amp_db[j]:.2f} dB "
              f"({amp_db[j]-amp_db[pk[np.argmax(amp[pk])]]:+.1f} dB vs fundamental)")

    os.makedirs(a.outdir, exist_ok=True)

    # ---- plots
    fig, ax = plt.subplots(2, 1, figsize=(11, 7))
    m = (t >= t0) & (t <= t1)
    ax[0].step(t[m] * 1e6, v[m], where="post", lw=0.8, label="OUT (raw VCD)")
    ax[0].plot(tg * 1e6, vg, ".", ms=1.5, label=f"resampled ({a.oversample:g}x f_CLK)")
    ax[0].set_xlabel("time [us]"); ax[0].set_ylabel("OUT [V]")
    ax[0].set_title("DAC output vs time"); ax[0].legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2); ax[0].grid(alpha=.3)

    ax[1].plot(f / 1e6, amp_db, lw=0.8)
    for k in range(1, int(f[-1] // fclk) + 1):
        ax[1].axvline(k * fclk / 1e6, color="r", ls="--", lw=0.7,
                      label="k x f_CLK" if k == 1 else None)
    ax[1].set_xlabel("frequency [MHz]"); ax[1].set_ylabel("amplitude [dBV]")
    ax[1].set_title("Single-sided spectrum (Hann, DC removed)")
    ax[1].set_ylim(max(amp_db.max() - 100, -140), amp_db.max() + 5)
    ax[1].legend(); ax[1].grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(os.path.join(a.outdir, "out_time_and_spectrum.png"), dpi=150)

    # zoomed low-frequency view for harmonics
    fig2, ax2 = plt.subplots(figsize=(11, 4))
    f0m = a.f0 or fund
    lim = min(20 * f0m, f[-1]) if f0m > 0 else f[-1]
    mm = f <= lim
    ax2.plot(f[mm] / 1e3, amp_db[mm], lw=0.9)
    for h in range(1, 11):
        ax2.axvline(h * f0m / 1e3, color="g", ls=":", lw=0.7)
    ax2.set_xlabel("frequency [kHz]"); ax2.set_ylabel("amplitude [dBV]")
    ax2.set_title("Zoom: fundamental and harmonics (green = n x f0)")
    ax2.grid(alpha=.3); fig2.tight_layout()
    fig2.savefig(os.path.join(a.outdir, "spectrum_harmonics_zoom.png"), dpi=150)

    fig4, ax4 = plt.subplots(figsize=(11, 4))
    mm4 = f <= 35e6
    ax4.plot(f[mm4] / 1e6, amp_db[mm4], lw=0.8)
    for k in range(1, 7):
        ax4.axvline(k * fclk / 5 / 1e6, color="r", ls="--", lw=0.7,
                    label="k x f_CLK/5" if k == 1 else None)
    ax4.set_xlabel("frequency [MHz]"); ax4.set_ylabel("amplitude [dBV]")
    ax4.set_title("Zoom 0-35 MHz: images at multiples of f_CLK/5 (red)")
    ax4.legend(); ax4.grid(alpha=.3); fig4.tight_layout()
    fig4.savefig(os.path.join(a.outdir, "spectrum_images_zoom.png"), dpi=150)

    # digital bus / control signals for the report
    fig3, ax3 = plt.subplots(4, 1, figsize=(11, 7), sharex=True)
    for axx, nm in zip(ax3, ["REF", "CLK", "reset", "RV_TO_DAC"]):
        sid, si = find_var(vars_, nm)
        if sid is None:
            axx.set_ylabel(nm + "\n(missing)"); continue
        ts_, vs_ = to_arrays(changes[sid], ts)
        mk = (ts_ >= t0) & (ts_ <= t1)
        axx.step(ts_[mk] * 1e6, vs_[mk], where="post", lw=0.8)
        axx.set_ylabel(nm); axx.grid(alpha=.3)
    ax3[-1].set_xlabel("time [us]")
    fig3.tight_layout(); fig3.savefig(os.path.join(a.outdir, "digital_signals.png"), dpi=150)

    np.savetxt(os.path.join(a.outdir, "out_resampled.csv"),
               np.column_stack([tg, vg]), delimiter=",", header="time_s,OUT_V", comments="")
    print(f"\nSaved plots + CSV in {a.outdir}/")


if __name__ == "__main__":
    main()
