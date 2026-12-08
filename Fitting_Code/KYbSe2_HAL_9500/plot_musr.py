#!/usr/bin/env python3
"""
Overlay muSR asymmetry A(t) and its Fourier transform for PSI MusrRoot (.root) files
(HAL, GPS, FLAME, Dolly, LEM ...).  A(t) = (F - alpha*B) / (F + alpha*B)

Header info (run number, sample temperature/field, time resolution, t0 per detector)
is parsed directly from the RunHeader record, so it works for TFolder and TDirectory files.

Command line examples
    python plot_musr.py run1.root --list                       # histograms + header
    python plot_musr.py r1.root r2.root --fwd 2 --bwd 6        # asymmetry overlay
    python plot_musr.py *.root --fwd 2 --bwd 6 --fft --apod 3  # + FFT overlay
Run with no arguments (VS Code Run button / Interactive Window) -> uses CONFIG below.
Requires: pip install uproot numpy matplotlib
"""
import argparse, re, sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import uproot

if "ipykernel" in sys.modules:          # Interactive Window: use a separate zoomable window
    try:
        get_ipython().run_line_magic("matplotlib", "tk")   # noqa: F821
    except Exception:
        pass

# ---- CONFIG: used when run with no arguments (Run button, Interactive Window). Edit here.
NORM_FIELD = "ratio"  # x axis: "none" = Field (G) | "ratio" = B/B0 | "shift" = (B-B0)/B0 in %
                        # B0 = applied field from each run header; use when overlaying different fields
NORM_WINDOW = ["0.985", "1.075"]   # with NORM_FIELD: plotted window in B/B0, per run (replaces --bmin/--bmax)
NORM_REF = False      # divide each run's spectrum by its own reference (Ag, B0) peak height -> Ag peak = 1
                      # (also hides any change in the Ag fraction, e.g. from beam spot size)
NORM_SIGNAL = 6.5     # Tesla, or None: divide each run by its total initial oscillation amplitude (Ag + sample,
                      # first SIGNAL_WINDOW us) relative to the mean of the runs at this field. Removes the
                      # instrument's field-dependent scale but keeps changes in the Ag/sample split (spot size).
SIGNAL_WINDOW = 0.01  # us after --tmin used to measure the initial amplitude
N0_WINDOW = 0.01      # us: N0 = mean lifetime-corrected counts over the first good points (tmin .. tmin+N0_WINDOW)
                      # None -> mean over the whole tmin..tmax window (old behaviour, matches the musrfit Norm)
                      # background is always the pre-t0 region (t < t0)
FIT_DIST = True       # time-domain fit of every run here (no .msr) + figures: field distribution and fit check
FIT_SHOW_AG = False   # include the narrow Ag line in the field-distribution figure (fraction always in legend)
FIT_WINDOW = ["0.001", "3"]   # us, time range of the fit
FIT_PACK = 5          # packing for the fit (5 x 0.0244 ns = 0.12 ns bins, <2% damping of the 0.9-1.2 GHz signal)
FIT_NSAMPLE = "auto-field"   # sample lines (plus Ag): a number, "auto" (BIC per run) or "auto-field" (BIC, one
                             # number shared by all runs at the same field, so they are compared with one model)
FIT_NMAX = 4          # with "auto": 1..FIT_NMAX sample lines are fitted and compared
REFIT = False         # False: reuse cached fits (tdfit_cache.json in DATA) when settings are unchanged
FIX_BKG = True        # refit with the Ag (+ Ag-like bkg) field and rate fixed to the mean over the temperatures at
                      # each field, so only the sample lines vary with T (the line count is chosen on the free fits)
FFT_AUTO = True       # with FIT_DIST: choose the FFT window (tmax), apodisation and zero padding from the fitted lines
                      # (overrides --tmax / --apod-type below; see choose_fft and the _fft_choice.png figure)
SUB_AG = False        # subtract the Ag line from a(t) before the FFT (fitted per run on AG_WINDOW, where only Ag
AG_WINDOW = ["0.2", "2"]   # is left), so a longer --tmax sharpens the sample lines without Ag swamping them
MIN_FIELD = 1.0       # Tesla: runs below this are skipped (10 mT = weak TF: no B0-referenced lines, B/B0 meaningless)
PLOTS = ["stacks", "trends", "fft_map"]   # figures to make, any of:
                      #  "stacks"       per field, runs offset by T: fitted P(B) and data FFT vs model FFT, B/B_Ag axis
                      #  "trends"       K, lambda, fraction of each line vs T (+ one line fewer/more as a check)
                      #  "fft_map"      colour map of the FFT, one row per run, B/B_Ag axis
                      #  "fit_check"    data and fit in the time domain           "components"  Lorentzians per run
                      #  "distribution" all runs' P(B) overlaid                   "fft_choice"  window/apod/padding
                      #  "fft"          FFT overlay of all runs                   "per_det"     FFT of each detector
DATA = r"C:\Users\TBrogan\strain-cell\Fitting_Code\KYbSe2_HAL_9500"
RUNS = [1766, 1767, 1768, 1769, 1770, 1771, 1772, 1773, 1774, 1775, 1776]   # 1766-1769: 6.5 T at 0.02-1 K;  1770: 9 T at 0.02 K
INTERACTIVE_ARGS = [rf"{DATA}\deltat_tdc_hifi_2026_{r}.root" for r in RUNS] + [
    "--single", "--dets", "2", "3", "4", "5", "6", "7", "8", "9",   # single-histogram FFTs, averaged
    "--fwd", "2", "--bwd", "6",      # only used without --single
    "--alpha", "1.0",
    # 0.001-0.1 us, view_packing 1, MEDIUM: reproduces the musrview Fourier of 1768 (time view zoomed to ~0.1 us).
    # Short window -> line heights follow the amplitudes (fast sample lines not swamped by Ag), ~1000 G resolution
    "--pack", "1", "--tmin", "0.001", "--tmax", "0.1",   # time window used (time panel + FFT)
    # "--time", "--tzoom", "0.02",   # also show A(t) panel (first 20 ns)
    "--fft", "--apod-type", "medium",   # musrfit apodisation: none|weak|medium|strong, or gauss (uses --apod sigma)
    # "--tmax", "0.5", "--apod-type", "none",   # previous: 0.5 us, no apodisation (sharp, ~150 G ripples)
    # "--pack", "10", "--apod-type", "medium",   # previous settings (old .msr: view_packing 10, MEDIUM)
    # "--fft", "--apod-type", "gauss", "--apod", "1",   # old setting: 0-2 us, pack 1, 1 us Gaussian
    "--bmin", "64000", "--bmax", "69000",   # Gauss window, 6.5 T = 65 kG (only used when NORM_FIELD = "none")
    # "--list",                      # print histograms + header and exit
    "--norm-field", NORM_FIELD, "--norm-window", *NORM_WINDOW,
] + (["--norm-ref"] if NORM_REF else []) \
  + (["--norm-signal", str(NORM_SIGNAL), "--signal-window", str(SIGNAL_WINDOW)] if NORM_SIGNAL else []) \
  + (["--n0-window", str(N0_WINDOW)] if N0_WINDOW else []) \
  + (["--fit-dist", "--fit-window", *FIT_WINDOW, "--fit-pack", str(FIT_PACK), "--fit-nsample", str(FIT_NSAMPLE),
      "--fit-nmax", str(FIT_NMAX)] if FIT_DIST else []) + (["--fft-auto"] if FIT_DIST and FFT_AUTO else []) \
  + (["--fit-show-ag"] if FIT_SHOW_AG else []) + (["--refit"] if REFIT else []) \
  + (["--sub-ag", "--ag-window", *AG_WINDOW] if SUB_AG else [])   + (["--fix-bkg"] if FIX_BKG else []) + ["--min-field", str(MIN_FIELD), "--plots", *PLOTS] + (["--per-det"] if "per_det" in PLOTS else [])

GAMMA_MU = 135.538817  # MHz/T
GAMMA_G = GAMMA_MU * 1e-4  # MHz/G
TAU_MU = 2.1969811         # us
TO_GAUSS = {"g": 1.0, "oe": 1.0, "kg": 1e3, "mt": 10.0, "t": 1e4}
NORM_XLABEL = {"none": "Field (G)", "ratio": r"$B/B_0$", "shift": r"$(B-B_0)/B_0$ (%)"}
FIT_LAM_MIN, FIT_LAM_MAX = 0.5, 300.0   # 1/us, bounds on the sample-line relaxation rates
FIT_MIN_FRAC = 0.02    # a fit whose weakest sample line has < 2% of the signal is rejected (line not resolved)
AG_EXCLUDE = 0.004     # choose_fft: +- this * B0 around the Ag line left out of the spectrum error
BKG_LAM_MAX = 10.0     # 1/us: a component this slow within AG_EXCLUDE of the Ag line counts as background
ALT_MATCH = 0.003      # trends: a line of the +-1 model is matched to a chosen line if K agrees within 0.3%
PAD_TOL = 0.005        # choose_fft: zero padding until the plotted spectrum is within 0.5% of the highest peak


def applied_field_gauss(h):
    """Applied field B0 from a parsed header, in Gauss (None if absent)."""
    if "B" not in h:
        return None
    return h["B"] * TO_GAUSS.get(h.get("Bunit", "G").lower(), 1.0)


def norm_x(Bg, B0, mode):
    """Field axis in Gauss -> normalised to applied field B0."""
    if mode == "none":
        return Bg
    if not B0:
        raise SystemExit("--norm-field needs the applied field: not found in header")
    return Bg / B0 if mode == "ratio" else (Bg - B0) / B0 * 100


# ================================================================ reading
def _children(obj):
    cls = getattr(obj, "classname", "")
    if isinstance(obj, str) or cls.startswith("TH") or cls == "TObjString":
        return []
    if isinstance(obj, uproot.reading.ReadOnlyDirectory):
        return [(k.split(";")[0], obj[k]) for k in obj.keys(recursive=False, cycle=False)]
    for member in ("fFolders", "fObjects"):
        try:
            return [(_name(c), c) for c in obj.member(member)]
        except Exception:
            pass
    if cls in ("TList", "THashList", "TObjArray", "TOrdCollection"):
        try:
            return [(_name(c), c) for c in obj]
        except Exception:
            pass
    return []


def _name(o):
    try:
        return o.member("fName")
    except Exception:
        return ""


def walk(obj, path=""):
    kids = _children(obj)
    if not kids:
        yield path, obj
        return
    for name, child in kids:
        yield from walk(child, f"{path}/{name}" if path else name)


def header_strings(f):
    """All printable strings inside the RunHeader record(s), in file order."""
    out = []
    cn = f.classnames()
    for k in f.keys(recursive=True, cycle=False):
        if "runheader" not in k.lower() and cn.get(k) != "TObjString":
            continue
        try:
            chunk, _ = f.key(k).get_uncompressed_chunk_cursor()
            raw = bytes(np.asarray(chunk.raw_data, dtype=np.uint8))
        except Exception:
            continue
        out += [s.decode("latin-1") for s in re.findall(rb"[\x20-\x7e]{3,}", raw)]
    return out


NUM = r"([-+]?\d+\.?\d*(?:[eE][-+]?\d+)?)"


def parse_header(strings):
    h = {"t0": {}}
    rec, recs = None, []
    for s in strings:
        if (m := re.search(r"Run Number\s*:\s*(\d+)", s)) and "run" not in h:
            h["run"] = m.group(1)
        if (m := re.search(r"Time Resolution\s*:\s*" + NUM + r"\s*([a-zA-Z]*)", s)) and "res" not in h:
            scale = {"ps": 1e-3, "us": 1e3, "mus": 1e3}.get(m.group(2).lower(), 1.0)
            h["res"] = float(m.group(1)) * scale                         # ns
        if (m := re.search(r"Sample Temperature\s*:\s*" + NUM + r"(?:\s*\+-\s*" + NUM + r")?\s*([a-zA-Z]*)", s)) and "T" not in h:
            h["T"], h["dT"], h["Tunit"] = float(m.group(1)), m.group(2), m.group(3) or "K"
        if (m := re.search(r"Sample Magnetic Field\s*:\s*" + NUM + r"(?:\s*\+-\s*" + NUM + r")?\s*([a-zA-Z]*)", s)) and "B" not in h:
            h["B"], h["Bunit"] = float(m.group(1)), m.group(3) or "G"
        # detector blocks: "DetectorNNN", "Histo Number: n", "Time Zero Bin: x"
        if m := re.fullmatch(r".?Detector(\d{3})", s):
            rec = {"det": int(m.group(1))}; recs.append(rec)
        if m := re.search(r"Histo Number\s*:\s*(\d+)", s):
            if rec is None or "hn" in rec:
                rec = {}; recs.append(rec)
            rec["hn"] = int(m.group(1))
        if m := re.search(r"Time Zero Bin\s*:\s*" + NUM, s):
            if rec is None or "t0" in rec:
                rec = {}; recs.append(rec)
            rec["t0"] = float(m.group(1))
    for i, r in enumerate(recs):
        if "t0" in r:
            h["t0"][r.get("hn", r.get("det", i + 1))] = r["t0"]
    return h


def load_run(fname, pattern):
    f = uproot.open(fname)
    hists = {}
    for path, obj in walk(f):
        if getattr(obj, "classname", "").startswith("TH1"):
            m = re.search(pattern, path.split("/")[-1])
            if m:
                hists[int(m.group(1))] = obj.values(flow=False).astype(float)
    strings = header_strings(f)
    return hists, parse_header(strings), strings


# ================================================================ physics
def pack(x, n):
    m = len(x) // n * n
    return x[:m].reshape(-1, n).sum(axis=1)


def asymmetry(hists, t0map, fwd, bwd, alpha, res_ns, t0_arg, packing, use_bkg):
    """Returns t (us), A, dA, valid-mask, t0 list. Uniform time grid starting at t0."""
    used = []

    def group(dets):
        tot = var = None
        for d in dets:
            h = hists[d]
            t0 = t0_arg if t0_arg is not None else t0map.get(d)
            if t0 is None:
                t0 = float(np.argmax(h))
                print(f"  WARNING: hist {d}: t0 not in header, using max bin {t0:.0f}; check / pass --t0")
            used.append(t0)
            bvar = 0.0
            if use_bkg and t0 > 50:
                i0, i1 = int(0.1 * t0), int(0.9 * t0)
                b = h[i0:i1].mean()
                bvar = b / (i1 - i0)
            else:
                b = 0.0
            s = int(round(t0))
            hc, v = h[s:] - b, h[s:] + bvar
            if tot is None:
                tot, var = hc, v
            else:
                n = min(len(tot), len(hc))
                tot, var = tot[:n] + hc[:n], var[:n] + v[:n]
        return tot, var

    F, vF = group(fwd)
    B, vB = group(bwd)
    n = min(len(F), len(B))
    F, vF, B, vB = (pack(x[:n], packing) for x in (F, vF, B, vB))
    den = F + alpha * B
    with np.errstate(divide="ignore", invalid="ignore"):
        A = (F - alpha * B) / den
        dA = 2 * alpha / den**2 * np.sqrt(B**2 * vF + F**2 * vB)
    t = (np.arange(len(A)) + 0.5) * packing * res_ns * 1e-3
    ok = np.isfinite(A) & np.isfinite(dA) & (dA > 0)
    return t, A, dA, ok, used


def reduce_hist(h, t0, res_ns, packing, use_bkg, tmin, tmax, n0_window=None):
    """Background, lifetime correction and N0 for one raw histogram.
    bkg : mean counts/raw bin of the pre-t0 region (bins 10%..90% of t0, clear of the histogram start and of t0).
    N0  : mean of (N(t) - bkg) e^{t/tau} over the first good points, t = tmin .. tmin + n0_window
          (n0_window None -> whole tmin..tmax window). Averaged rather than one bin: a single raw bin has
          ~18% Poisson noise and still contains the oscillation 1 + A(t).
    Returns t (us, from t0), raw packed counts, y = (N - bkg) e^{t/tau}, e^{t/tau}, N0, bkg."""
    b = h[int(0.1 * t0):int(0.9 * t0)].mean() if (use_bkg and t0 > 50) else 0.0
    s = int(round(t0))
    raw = pack(h[s:], packing)
    t = (np.arange(len(raw)) + 0.5) * packing * res_ns * 1e-3
    e = np.exp(t / TAU_MU)
    y = (raw - b * packing) * e
    hi = tmax if n0_window is None else tmin + n0_window
    N0 = y[(t >= tmin) & (t <= hi)].mean()
    return t, raw, y, e, N0, b


def single_hist(h, t0, res_ns, packing, use_bkg, tmin, tmax, n0_window=None):
    """Single-histogram reduction: a(t) = (N(t)-bkg) e^{t/tau} / N0 - 1 (see reduce_hist for bkg and N0)."""
    t, raw, y, e, N0, b = reduce_hist(h, t0, res_ns, packing, use_bkg, tmin, tmax, n0_window)
    a = y / N0 - 1.0
    return t, a, np.isfinite(a)


def musrfit_apodisation(n, kind):
    """musrfit PFourier::ApodizeData window: polynomial in (i/n)^2, falls from 1 to ~0 over the window."""
    if kind == "weak":
        cw = (0.384093, -0.087577, 0.703484)
        c = [sum(cw), -(cw[1] + 2 * cw[2]), cw[2]]
    elif kind == "medium":
        cm = (0.152442, -0.136176, 0.983734)
        c = [sum(cm), -(cm[1] + 2 * cm[2]), cm[2]]
    else:  # strong
        cs = (0.045335, 0.554883, 0.399782)
        c = [sum(cs), -2 * (cs[1] + 2 * cs[2]), cs[1] + 6 * cs[2], -4 * cs[2], cs[2]]
    x = np.arange(n) / n
    return sum(cj * x ** (2 * j) for j, cj in enumerate(c))


def fourier(t, A, ok, tmin, tmax, apod, mode, apod_type="gauss", pad=None, nfft=None):
    """FFT of A(t) on [tmin, tmax]; mean removed (musrfit dc-corrected), then apodisation:
    apod_type "gauss" = Gaussian sigma=apod (us, 0 = none), or musrfit "none"/"weak"/"medium"/"strong".
    Zero padding: nfft points, or pad x the data length (next power of 2), else the default rule below."""
    m = (t >= tmin) & (t <= tmax)
    y = np.where(ok, A, 0.0)[m]
    tt = t[m]
    y = y - y[ok[m]].mean()
    if apod_type == "gauss":
        if apod:
            y = y * np.exp(-0.5 * ((tt - tt[0]) / apod) ** 2)
    elif apod_type != "none":
        y = y * musrfit_apodisation(len(y), apod_type)
    dt = tt[1] - tt[0]
    # zero padding: at least 4x the data and a total length >= 16 us (grid 0.0625 MHz = 4.6 G, whatever the packing)
    if nfft:
        N = int(nfft)
    elif pad:
        N = 1 << int(np.ceil(np.log2(pad * len(y))))
    else:
        N = max(1 << int(np.ceil(np.log2(4 * len(y)))), 1 << int(np.ceil(np.log2(16.0 / dt))))
    F = np.fft.rfft(y, N) * dt
    f = np.fft.rfftfreq(N, dt)                            # MHz
    F = F * np.exp(2j * np.pi * f * tt[0])               # reference phase to t0
    val = {"mag": np.abs(F), "power": np.abs(F) ** 2, "real": F.real}[mode]
    return f, val


# ================================================================ main
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("files", nargs="+")
    p.add_argument("--fwd", type=int, nargs="+", default=[2], help="forward histogram numbers")
    p.add_argument("--bwd", type=int, nargs="+", default=[6], help="backward histogram numbers")
    p.add_argument("--alpha", type=float, default=1.0)
    p.add_argument("--res", type=float, help="time resolution in ns (default: header)")
    p.add_argument("--t0", type=float, help="t0 bin for all detectors (default: header, else max bin)")
    p.add_argument("--pack", type=int, default=1, help="rebinning factor")
    p.add_argument("--tmin", type=float, default=0.0, help="us")
    p.add_argument("--tmax", type=float, default=10.0, help="us")
    p.add_argument("--offset", type=float, default=0.0, help="vertical offset between runs")
    p.add_argument("--no-bkg", action="store_true", help="no pre-t0 background subtraction")
    p.add_argument("--pattern", default=r"hDecay(\d+)$", help="regex for histogram names")
    p.add_argument("--fft", action="store_true", help="also plot the Fourier transform")
    p.add_argument("--fft-mode", choices=["mag", "power", "real"], default="mag")
    p.add_argument("--apod", type=float, default=0.0, help="with --apod-type gauss: Gaussian sigma (us), 0 = none")
    p.add_argument("--apod-type", choices=["gauss", "none", "weak", "medium", "strong"], default="gauss",
                   help="apodisation: gauss (sigma --apod) or musrfit's none/weak/medium/strong window")
    p.add_argument("--bmin", type=float, default=0.0, help="FFT window min, Gauss")
    p.add_argument("--bmax", type=float, help="FFT window max, Gauss (default: Nyquist)")
    p.add_argument("--norm-ref", action="store_true",
                   help="divide each spectrum by its reference peak height (max within --ref-halfwidth of B0)")
    p.add_argument("--ref-halfwidth", type=float, default=4.0, help="reference peak search window, +- MHz around B0")
    p.add_argument("--norm-signal", type=float, metavar="TESLA",
                   help="divide each run by its initial total oscillation amplitude relative to the runs at this field")
    p.add_argument("--signal-window", type=float, default=0.01, help="with --norm-signal: us after --tmin used")
    p.add_argument("--fit-dist", action="store_true",
                   help="fit every run in the time domain (Ag + sample lines) and plot the field distribution")
    p.add_argument("--fit-show-ag", action="store_true", help="with --fit-dist: also draw the narrow Ag line")
    p.add_argument("--fit-window", type=float, nargs=2, default=[0.001, 3.0], metavar=("LO", "HI"),
                   help="time range of the fit (us)")
    p.add_argument("--fit-pack", type=int, default=5, help="packing used for the fit")
    p.add_argument("--fit-nsample", default="2",
                   help="sample lines in the fit (plus Ag): a number, 'auto' (BIC per run) or 'auto-field'")
    p.add_argument("--fit-nmax", type=int, default=4, help="with --fit-nsample auto: most sample lines tried")
    p.add_argument("--fft-auto", action="store_true",
                   help="with --fit-dist: FFT window, apodisation and padding chosen from the fitted lines")
    p.add_argument("--pad", type=float, help="zero padding factor (default: >= 4x and >= 16 us total)")
    p.add_argument("--refit", action="store_true", help="ignore cached fits")
    p.add_argument("--sub-ag", action="store_true",
                   help="subtract the Ag line (fitted on --ag-window, where only Ag remains) before the FFT")
    p.add_argument("--ag-window", type=float, nargs=2, default=[0.2, 2.0], metavar=("LO", "HI"),
                   help="time window (us) used to fit the Ag line for --sub-ag")
    p.add_argument("--n0-window", type=float,
                   help="N0 from the first good points: mean over tmin..tmin+this (us); default: whole tmin..tmax")
    p.add_argument("--norm-window", type=float, nargs=2, metavar=("LO", "HI"),
                   help="with --norm-field: FFT window in units of B/B0 for each run (overrides --bmin/--bmax)")
    p.add_argument("--tzoom", type=float, help="x-limit of time panel in us (default: tmax)")
    p.add_argument("--time", action="store_true", help="with --fft: also show the A(t) panel")
    p.add_argument("--single", action="store_true", help="single-histogram FFT per detector, averaged")
    p.add_argument("--dets", type=int, nargs="+", default=[2, 3, 4, 5, 6, 7, 8, 9], help="detectors for --single")
    p.add_argument("--fix-bkg", action="store_true",
                   help="refit with the Ag/background lines fixed to their mean over the runs at each field")
    p.add_argument("--min-field", type=float, default=0.0, help="skip runs below this applied field (T)")
    p.add_argument("--plots", nargs="+", default=["stacks", "fft"],
                   help="figures: stacks fit_check components distribution fft_choice fft per_det")
    p.add_argument("--per-det", action="store_true", help="with --single: extra figure with each detector's FFT")
    p.add_argument("--labels", nargs="+", help="legend labels (one per file)")
    p.add_argument("--norm-field", choices=["none", "ratio", "shift"], default="none",
                   help="FFT x axis: Field (G), B/B0, or (B-B0)/B0 in %% (B0 = applied field from header)")
    p.add_argument("--list", action="store_true", help="print histograms + header of each file and exit")
    p.add_argument("-o", "--out", default="musr_overlay.png")
    a = p.parse_args(INTERACTIVE_ARGS if ("ipykernel" in sys.modules or len(sys.argv) == 1) else None)

    runs = []
    for fname in a.files:
        hists, h, strings = load_run(fname, a.pattern)
        if not hists:
            raise SystemExit(f"{fname}: no histograms matching '{a.pattern}'")
        if a.list:
            print(f"\n=== {fname}")
            for d, x in sorted(hists.items()):
                print(f"hist {d:3d}: {len(x)} bins, {x.sum():.3g} counts, max at bin {np.argmax(x)}")
            print("parsed:", {k: v for k, v in h.items()})
            print("header strings with ':' ->")
            for s in strings:
                if ":" in s:
                    print("   ", s)
            continue
        runs.append((fname, hists, h))
    if a.list:
        return

    keep = [r for r in runs if (applied_field_gauss(r[2]) or 0) >= a.min_field * 1e4]
    for f, _, h in runs:
        if (applied_field_gauss(h) or 0) < a.min_field * 1e4:
            print(f"  skipped {Path(f).name}: B0 = {applied_field_gauss(h):g} G < MIN_FIELD = {a.min_field:g} T")
    runs = keep
    # sort by field, then temperature, if available
    if all("T" in h for _, _, h in runs):
        runs.sort(key=lambda r: (applied_field_gauss(r[2]) or 0, r[2]["T"]))
    a.multi_field = len({applied_field_gauss(h) for _, _, h in runs}) > 1   # then B goes in the legend
    a.signal_scale = signal_scales(a, runs)
    if a.fit_dist:
        fits = get_fits(a, runs)
        if "distribution" in a.plots:
            plot_fit_distribution(a, runs, fits)
        if "components" in a.plots:
            plot_fit_components(a, runs, fits)
        if "fit_check" in a.plots:
            plot_fit_check(a, runs, fits)
        if a.fft_auto:
            choose_fft(a, runs, fits)        # sets a.tmax, a.apod_type, a.pad
        if "stacks" in a.plots:
            plot_temperature_stacks(a, runs, fits)
        if "trends" in a.plots:
            plot_trends(a, runs, fits)
        if "fft_map" in a.plots:
            plot_fft_map(a, runs, fits)
    if "fft" not in a.plots and not a.per_det:
        plt.show()
        return
    if a.single:
        return single_mode(a, runs)
    show_t = (not a.fft) or a.time
    nplots = int(show_t) + int(a.fft)
    fig, axs = plt.subplots(nplots, 1, figsize=(8, 4.5 * nplots), squeeze=False)
    axt = axs[0, 0] if show_t else None
    axf = axs[-1, 0] if a.fft else None
    colors = plt.cm.plasma(np.linspace(0, 0.85, len(runs)))

    for i, ((fname, hists, h), c) in enumerate(zip(runs, colors)):
        res = a.res or h.get("res")
        if res is None:
            raise SystemExit(f"{fname}: time resolution not found in header, pass --res (ns)")
        t, A, dA, ok, t0s = asymmetry(hists, h["t0"], a.fwd, a.bwd, a.alpha, res, a.t0, a.pack, not a.no_bkg)
        run = h.get("run") or Path(fname).stem
        if a.labels:
            label = a.labels[a.files.index(fname)]
        else:
            parts = [f"run {run}"]
            if "T" in h:
                parts.append(f"T = {h['T']:g} {h['Tunit']}")
            if "B" in h:
                parts.append(f"B = {h['B']:g} {h['Bunit']}")
            label = ", ".join(parts)
        print(f"{label}: res={res} ns, t0={t0s}, {ok.sum()} valid bins")

        m = ok & (t >= a.tmin) & (t <= a.tmax)
        if not show_t:
            pass
        elif m.sum() > 3000:   # too many points for error bars
            axt.plot(t[m], A[m] + i * a.offset, lw=0.5, color=c, label=label)
        else:
            axt.errorbar(t[m], A[m] + i * a.offset, dA[m], fmt="o", ms=2.5, lw=0.8, color=c, label=label)

        if a.fft:
            f, P = fourier(t, A, ok, a.tmin, a.tmax, a.apod, a.fft_mode, a.apod_type, pad=a.pad)
            Bg = f / GAMMA_G
            fm = field_window(a, Bg, applied_field_gauss(h))
            P = P / ref_scale(a, Bg[fm], P[fm], applied_field_gauss(h), label) / a.signal_scale.get(fname, 1.0)
            axf.plot(norm_x(Bg[fm], applied_field_gauss(h), a.norm_field), P[fm] + i * a.offset * (P[fm].max() if a.offset else 0), lw=1, color=c, label=label)

    if show_t:
        axt.set(xlabel=r"Time ($\mu$s)", ylabel="Asymmetry")
        if a.tzoom:
            axt.set_xlim(a.tmin, a.tzoom)
        axt.axhline(0, color="0.6", lw=0.6)
        axt.legend(fontsize=8, frameon=False)
    if a.fft:
        ylab = {"mag": "|FFT|", "power": "Power", "real": "Re FFT"}[a.fft_mode]
        fft_axes(axf, a, ylab + " (arb.)")
        axf.legend(fontsize=8, frameon=False)
        axf.set_title(f"FFT of {a.tmin}-{a.tmax} µs, " + apod_text(a), fontsize=9)
    fig.tight_layout()
    fig.savefig(a.out, dpi=200)
    print("saved", a.out)
    plt.show()


def apod_text(a):
    if a.apod_type == "gauss":
        txt = f"Gaussian apodisation σ = {a.apod} µs" if a.apod else "no apodisation"
    else:
        txt = "no apodisation" if a.apod_type == "none" else f"{a.apod_type} apodisation (musrfit)"
    return txt + (f", padding x{a.pad:g}" if a.pad else "") + (" (auto from fits)" if a.fft_auto else "")


def run_label(a, fname, h):
    if a.labels:
        return a.labels[a.files.index(fname)]
    parts = [f"run {h.get('run') or Path(fname).stem}"]
    if "T" in h:
        parts.insert(0, f"T = {h['T']:g} {h['Tunit']}")
    if getattr(a, "multi_field", False) and applied_field_gauss(h):
        parts.insert(0, f"B = {applied_field_gauss(h) / 1e4:g} T")
    return ", ".join(parts)


def initial_amplitude(a, hists, h):
    """Total oscillation amplitude (all components) just after t0, mean over --dets:
    sqrt(2 * (variance of a(t) - counting-noise variance)) over [tmin, tmin + signal_window]."""
    amps = []
    for d in a.dets:
        if d not in hists:
            continue
        t0 = a.t0 if a.t0 is not None else h["t0"].get(d, float(np.argmax(hists[d])))
        t, raw, y, e, N0, b = reduce_hist(hists[d], t0, a.res or h["res"], a.pack, not a.no_bkg,
                                          a.tmin, a.tmax, a.n0_window)          # same N0 and bkg as the FFT
        w = (t >= a.tmin) & (t <= a.tmin + a.signal_window)
        sig, var_noise = y[w] / N0 - 1, np.mean(raw[w] * e[w] ** 2) / N0 ** 2
        amps.append(np.sqrt(2 * max(sig.var() - var_noise, 0.0)))
    return np.mean(amps)


def signal_scales(a, runs):
    """{fname: initial amplitude / mean initial amplitude of the runs at --norm-signal field}; empty if off."""
    if not a.norm_signal:
        return {}
    if a.norm_ref:
        raise SystemExit("use either --norm-ref or --norm-signal, not both")
    amp = {fname: initial_amplitude(a, hists, h) for fname, hists, h in runs}
    ref = [amp[f] for f, _, h in runs if abs((applied_field_gauss(h) or 0) - a.norm_signal * 1e4) < 1]
    if not ref:
        raise SystemExit(f"--norm-signal {a.norm_signal} T: no run at that field")
    for f, _, h in runs:
        print(f"  {run_label(a, f, h)}: initial amplitude {amp[f]:.3f} -> scale {amp[f] / np.mean(ref):.3f}")
    return {f: amp[f] / np.mean(ref) for f in amp}


def ref_scale(a, Bg, P, B0, label=""):
    """Height of the reference (unshifted) peak near B0, to divide the spectrum by; 1 if --norm-ref is off."""
    if not a.norm_ref:
        return 1.0
    w = np.abs(Bg - B0) < a.ref_halfwidth / GAMMA_G if B0 else np.zeros(len(Bg), bool)
    if not w.any():
        raise SystemExit(f"{label}: --norm-ref needs B0 inside the plotted window")
    print(f"  {label}: reference peak height {P[w].max():.4g} at {Bg[w][P[w].argmax()] - B0:+.0f} G from B0")
    return P[w].max()


def field_window(a, Bg, B0):
    """Mask of the FFT field axis to plot: B0 * norm_window when normalising, else --bmin/--bmax (Gauss)."""
    if a.norm_field != "none" and a.norm_window and B0:
        lo, hi = B0 * a.norm_window[0], B0 * a.norm_window[1]
    else:
        lo, hi = a.bmin, a.bmax or Bg[-1]
    if hi > Bg[-1]:
        print(f"  WARNING: window top {hi:.0f} G above Nyquist {Bg[-1]:.0f} G -> reduce --pack")
    return (Bg >= lo) & (Bg <= hi)


def fft_axes(ax, a, ylab):
    ax.set(xlabel=NORM_XLABEL[a.norm_field], ylabel=ylab)
    if a.norm_field == "none":         # frequency axis only meaningful for an absolute field axis
        sec = ax.secondary_xaxis("top", functions=(lambda B: B * GAMMA_G, lambda f: f / GAMMA_G))
        sec.set_xlabel("Frequency (MHz)", fontsize=8)
    ax.ticklabel_format(axis="x", useOffset=False, style="plain")


def fit_ag(a, hists, h, label=""):
    """Fit the Ag (unshifted, slowly relaxing) line in a(t) on --ag-window, where the sample lines have gone:
    a_Ag(t) = exp(-lam t) [c1 cos(w t) + c2 sin(w t)], w and lam shared by all detectors, c1, c2 per detector.
    w from the |FFT| peak near B0 (parabolic refinement), lam from a grid, c1/c2 by linear least squares."""
    lo, hi = a.ag_window
    res, B0 = a.res or h["res"], applied_field_gauss(h)
    data = {}
    for d in a.dets:
        if d in hists:
            t, sig, ok = single_hist(hists[d], h["t0"][d] if a.t0 is None else a.t0, res, a.pack, not a.no_bkg,
                                     a.tmin, a.tmax, a.n0_window)
            m = ok & (t >= lo) & (t <= hi)
            data[d] = (t[m], sig[m] - sig[m].mean())
    dt = res * a.pack * 1e-3
    N = 1 << int(np.ceil(np.log2(64.0 / dt)))                       # 64 us -> 0.016 MHz grid
    P = sum(np.abs(np.fft.rfft(y, N)) ** 2 for _, y in data.values())
    f = np.fft.rfftfreq(N, dt)
    w = np.abs(f - B0 * GAMMA_G) < 0.03 * B0 * GAMMA_G
    k = np.flatnonzero(w)[np.argmax(P[w])]
    y0, y1, y2 = P[k - 1:k + 2]
    f_ag = f[k] + 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2) * (f[1] - f[0])
    om = 2 * np.pi * f_ag
    best = None
    for lam in np.arange(0.0, 4.0001, 0.05):
        tot, coefs = 0.0, {}
        for d, (t, y) in data.items():
            e = np.exp(-lam * t)
            X = np.vstack([e * np.cos(om * t), e * np.sin(om * t), np.ones_like(t)]).T
            c, r, *_ = np.linalg.lstsq(X, y, rcond=None)
            tot += r[0] if len(r) else np.sum((X @ c - y) ** 2); coefs[d] = c[:2]
        if best is None or tot < best[0]:
            best = (tot, lam, coefs)
    _, lam, coefs = best
    amp = np.mean([np.hypot(*c) for c in coefs.values()])
    print(f"  {label}: Ag line fitted on {lo}-{hi} us: B = {f_ag / GAMMA_G:.1f} G ({f_ag / GAMMA_G - B0:+.1f} G from B0), "
          f"lambda = {lam:.2f} /us, amplitude at t0 = {amp:.3f} (mean of {len(coefs)} dets)")
    return {"om": om, "lam": lam, "c": coefs}


def ag_model(ag, d, t):
    e = np.exp(-ag["lam"] * t)
    c1, c2 = ag["c"].get(d, (0.0, 0.0))
    return e * (c1 * np.cos(ag["om"] * t) + c2 * np.sin(ag["om"] * t))


def fit_data(a, hists, h):
    """a(t) per detector at --fit-pack on --fit-window, with Poisson errors: (t, {det: (y, sigma)})."""
    lo, hi = a.fit_window
    res = a.res or h["res"]
    out, t_common = {}, None
    for d in a.dets:
        if d not in hists:
            continue
        t0 = a.t0 if a.t0 is not None else h["t0"].get(d, float(np.argmax(hists[d])))
        t, raw, y, e, N0, b = reduce_hist(hists[d], t0, res, a.fit_pack, not a.no_bkg, lo, hi, a.n0_window)
        m = (t >= lo) & (t <= hi)
        out[d] = (y[m] / N0 - 1.0, np.sqrt(np.maximum(raw[m], 1.0)) * e[m] / N0)
        t_common = t[m] if t_common is None or len(t[m]) < len(t_common) else t_common
    n = len(t_common)
    return t_common, {d: (y[:n], s[:n]) for d, (y, s) in out.items()}


def td_design(theta, t, ncomp, lo_hi):
    """Columns: for each component exp(-lam t) cos(2 pi f t), exp(-lam t) sin(...); then 1 and exp(t/tau)
    (the last two absorb small errors in N0 and the background, per detector)."""
    f, lam = theta[:ncomp], theta[ncomp:]
    cols = []
    for fi, li in zip(f, lam):
        env, ph = np.exp(-li * t), 2 * np.pi * fi * t
        cols += [env * np.cos(ph), env * np.sin(ph)]
    cols += [np.ones_like(t), np.exp((t - lo_hi[1]) / TAU_MU)]
    return np.column_stack(cols)


def td_solve(theta, t, data, ncomp, lo_hi):
    """Linear least squares for the per-detector amplitudes/phases at fixed frequencies and rates."""
    X = td_design(theta, t, ncomp, lo_hi)
    resid, coefs = [], {}
    for d, (y, s) in data.items():
        w = 1.0 / s
        c, *_ = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)
        coefs[d] = c
        resid.append((y - X @ c) * w)
    return np.concatenate(resid), coefs


def tdfit(t, data, B0, theta0, label="", fixed=None):
    """Time-domain fit, same model as a musrfit .msr: Ag + ns sample lines, each A_i,d exp(-lam_i t) cos(w_i t + phi_i,d),
    fields and rates shared by all detectors, amplitude and phase free per detector (+ per-detector constant and
    exp(t/tau) terms). theta0 = [f_Ag, f_1..f_ns (MHz), lam_Ag, lam_1..lam_ns (1/us)] starting values.
    Fields/rates by scipy least_squares; amplitudes/phases solved linearly at each step (variable projection).
    fixed: {theta index: value} held fixed (e.g. the Ag line's frequency and rate, shared across temperatures)."""
    from scipy.optimize import least_squares
    lo_hi = (t[0], t[-1])
    ncomp = len(theta0) // 2
    ns = ncomp - 1
    f_ag, fB0 = theta0[0], B0 * GAMMA_G
    lb = np.array([f_ag - 0.5] + [fB0 * 0.995] * ns + [0.0] + [FIT_LAM_MIN] * ns)
    ub = np.array([f_ag + 0.5] + [fB0 * 1.10] * ns + [10.0] + [FIT_LAM_MAX] * ns)
    full = np.clip(np.asarray(theta0, float), lb + 1e-6, ub - 1e-6)
    free = np.ones(len(full), bool)
    for i, v in (fixed or {}).items():
        free[int(i)], full[int(i)] = False, v
    def expand(x):
        th = full.copy()
        th[free] = x
        return th
    xs = np.array([0.05] + [1.0] * ns + [0.05] + [5.0] * ns)
    fun = lambda x: td_solve(expand(x), t, data, ncomp, lo_hi)[0]
    sol = least_squares(fun, full[free], bounds=(lb[free], ub[free]), x_scale=xs[free], diff_step=1e-7)
    theta = expand(sol.x)
    r, coefs = td_solve(theta, t, data, ncomp, lo_hi)
    chi2 = float(r @ r)
    npar = int(free.sum()) + len(data) * (2 * ncomp + 2)    # free f, lam + per-detector linear coefficients
    ndf = len(r) - npar
    err = np.zeros(len(full))                               # fixed parameters: error 0
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * max(1.0, chi2 / ndf)
        err[free] = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        err[free] = np.nan
    sol.x = theta
    amps = np.array([[np.hypot(coefs[d][2 * i], coefs[d][2 * i + 1]) for i in range(ncomp)] for d in coefs])
    frac = amps.sum(0) / amps.sum()
    order = [0] + sorted(range(1, ncomp), key=lambda i: sol.x[i])            # Ag first, then by field
    at_bound = bool(np.any(np.isclose(sol.x[ncomp + 1:], FIT_LAM_MIN, rtol=0.02) |
                           np.isclose(sol.x[ncomp + 1:], FIT_LAM_MAX, rtol=0.02)))
    ok = bool(np.all(np.isfinite(err)) and not at_bound and frac[1:].min() >= FIT_MIN_FRAC)
    return {"label": label, "B0": B0, "ns": ns, "chi2": chi2, "ndf": int(ndf), "npar": int(npar), "N": int(len(r)),
            "window": [float(lo_hi[0]), float(lo_hi[1])], "theta": sol.x.tolist(), "ok": ok,
            "B": [sol.x[i] / GAMMA_G for i in order], "dB": [err[i] / GAMMA_G for i in order],
            "lam": [sol.x[ncomp + i] for i in order], "dlam": [err[ncomp + i] for i in order],
            "frac": [frac[i] for i in order], "asym": float(amps.sum(1).mean()),
            "coefs": {str(d): c.tolist() for d, c in coefs.items()}, "fixed": sorted(int(i) for i in (fixed or {}))}


def model_residual(fit, t, data):
    """{det: data - full fitted model} on the fit grid."""
    X = td_design(np.array(fit["theta"]), t, len(fit["B"]), tuple(fit["window"]))
    return {d: y - X @ np.array(fit["coefs"][str(d)]) for d, (y, s) in data.items()}


def spectrum_peaks(t, sig, B0, lo, frange, k):
    """Fields (G) of the k highest local maxima of the mean |FFT| (lo..0.15 us, MEDIUM) of {det: signal}
    inside B0 * frange."""
    specs = []
    for y in sig.values():
        f, P = fourier(t, y, np.ones(len(t), bool), lo, 0.15, 0, "mag", "medium")
        specs.append(P)
    B, P = f / GAMMA_G, np.mean(specs, 0)
    w = np.flatnonzero((B > B0 * frange[0]) & (B < B0 * frange[1]))
    peaks = [i for i in w[1:-1] if P[i] > P[i - 1] and P[i] >= P[i + 1]]
    return [B[i] for i in sorted(peaks, key=lambda i: -P[i])[:k]]


def fit_models(a, hists, h, label, ns_list):
    """Fit Ag + ns sample lines for every ns in ns_list (ascending). Each ns > 1 is started three ways and the
    lowest chi2 kept: (i) from scratch, sample lines at the highest peaks of the Ag-subtracted early-time FFT;
    (ii, iii) from the best (ns-1)-line fit plus one new line at one of the two highest peaks of the FFT of its
    residuals (data - model), i.e. where the smaller model leaves signal unexplained."""
    lo = a.fit_window[0]
    B0 = applied_field_gauss(h)
    t, data = fit_data(a, hists, h)
    ag = fit_ag(a, hists, h, label)
    f_ag, lam_ag = ag["om"] / (2 * np.pi), max(ag["lam"], 0.05)
    sub = {d: y - ag_model(ag, d, t) for d, (y, s) in data.items()}
    first = sorted(spectrum_peaks(t, sub, B0, lo, (1.003, 1.08), max(ns_list)))
    models, prev = {}, None
    for ns in ns_list:
        Bs = sorted(first[:ns]) + [B0 * (1.016 + 0.024 * k) for k in range(ns - len(first[:ns]))]
        starts = [[f_ag] + [b * GAMMA_G for b in sorted(Bs)] + [lam_ag] + [25.0] * ns]
        if prev is not None and prev["ns"] == ns - 1:
            th = np.array(prev["theta"]); n0 = ns
            for Bn in spectrum_peaks(t, model_residual(prev, t, data), B0, lo, (0.995, 1.10), 2):
                starts.append(list(th[:n0]) + [Bn * GAMMA_G] + list(th[n0:]) + [20.0])
        best = None
        for k, th0 in enumerate(starts):
            r = tdfit(t, data, B0, th0, label)
            print(f"    {label}: {ns} line(s), start {k}: chi2 = {r['chi2']:.1f}" + ("" if r["ok"] else "  (rejected: "
                  "line at a lambda bound / fraction < %.0f%% / singular)" % (100 * FIT_MIN_FRAC)))
            if best is None or (r["ok"], -r["chi2"]) > (best["ok"], -best["chi2"]):
                best = r
        models[ns] = prev = best
    return models


def bic(fit, scale):
    """Bayesian information criterion with chi2 scaled by the reduced chi2 of the largest model (quasi-likelihood):
    an extra line has to lower chi2/scale by more than (2 + 2 * n_det) * ln(N_points) ~ 220 to be kept."""
    return fit["chi2"] / scale + fit["npar"] * np.log(fit["N"])


def bkg_slots(v):
    """theta indices of the Ag line (0) and of any slow component next to it (the 6.5 T 'bkg'), in field order."""
    th, n = np.array(v["theta"]), len(v["B"])
    near = [j for j in range(1, n)
            if abs(th[j] - th[0]) / GAMMA_G < AG_EXCLUDE * v["B0"] and th[n + j] < BKG_LAM_MAX]
    return [0] + sorted(near, key=lambda j: th[j])


def refit_fixed_bkg(a, runs, allm, chosen):
    """Refit every run with the Ag (and Ag-like background) lines' field and rate fixed to their mean over the runs
    at the same applied field, so only the sample lines change with temperature (as in the KV3Sb5 analysis).
    Done for the chosen number of lines and for one line fewer / more (robustness check, plotted as 'alt').
    Returns {fname: {ns: fit}}; runs alone at their field keep their free fit."""
    import json
    cache = Path(runs[0][0]).parent / "tdfit_cache.json"
    db = json.loads(cache.read_text()) if cache.exists() else {}
    out = {f: {} for f, _, _ in runs}
    for B0 in sorted({applied_field_gauss(h) for _, _, h in runs}):
        group = [(f, hi, h) for f, hi, h in runs if applied_field_gauss(h) == B0]
        nss = sorted({k for f, _, _ in group for k in (chosen[f] - 1, chosen[f], chosen[f] + 1) if k in allm[f]})
        for ns in nss:
            models = [allm[f][ns] for f, _, _ in group]
            slots = [bkg_slots(v) for v in models]
            if len(group) < 2 or len({len(s_) for s_ in slots}) != 1:
                for (f, _, _), v in zip(group, models):
                    out[f][ns] = v
                continue
            n = ns + 1
            fvals = np.mean([[v["theta"][j] for j in s_] for v, s_ in zip(models, slots)], 0)
            lvals = np.mean([[v["theta"][n + j] for j in s_] for v, s_ in zip(models, slots)], 0)
            if ns == chosen[group[0][0]]:
                print(f"  fixed for all runs at {B0 / 1e4:g} T: " + "; ".join(
                    f"{'Ag' if k == 0 else 'bkg'} B = {fv / GAMMA_G:.1f} G, lambda = {lv:.2f} /us"
                    for k, (fv, lv) in enumerate(zip(fvals, lvals))))
            for (f, hists, h), v, s_ in zip(group, models, slots):
                fixed = {}
                for j, fv, lv in zip(s_, fvals, lvals):
                    fixed[j], fixed[n + j] = float(fv), float(lv)
                key = "|".join(str(x) for x in (h.get("run"), a.fit_window, a.fit_pack, ns, a.n0_window, a.no_bkg,
                                                a.dets, a.t0, np.round(fvals, 4).tolist(),
                                                np.round(lvals, 3).tolist(), "fixbkg-v1"))
                if key in db and not a.refit:
                    out[f][ns] = db[key]
                    continue
                t, data = fit_data(a, hists, h)
                print(f"  refit {run_label(a, f, h)}: {ns} line(s), Ag/background fixed ...")
                out[f][ns] = db[key] = tdfit(t, data, B0, v["theta"], v["label"], fixed)
                cache.write_text(json.dumps(db, indent=1))
    return out


def get_fits(a, runs):
    """Fit every run (cached in tdfit_cache.json in the data folder while the settings are unchanged).
    --fit-nsample N: N sample lines. "auto": 1..FIT_NMAX lines fitted, the number with the lowest BIC kept per run.
    "auto-field": same, but one number for all runs at the same applied field (lowest summed BIC), so runs at
    one field are compared with the same model."""
    import json
    auto = str(a.fit_nsample).startswith("auto")
    ns_list = list(range(1, a.fit_nmax + 1)) if auto else [int(a.fit_nsample)]
    allm = {}
    for fname, hists, h in runs:
        label = run_label(a, fname, h)
        cache = Path(fname).parent / "tdfit_cache.json"
        db = json.loads(cache.read_text()) if cache.exists() else {}
        key = "|".join(str(x) for x in (h.get("run"), a.fit_window, a.fit_pack, ns_list, a.n0_window,
                                        a.no_bkg, a.dets, a.t0, "v2"))
        if key in db and not a.refit:
            allm[fname] = {int(k): v for k, v in db[key].items()}
            print(f"  fit: {label}: cached (set REFIT = True / --refit to redo)")
        else:
            print(f"  fit: {label}: fitting {ns_list} sample line(s) ...")
            allm[fname] = fit_models(a, hists, h, label, ns_list)
            db[key] = {str(k): v for k, v in allm[fname].items()}
            cache.write_text(json.dumps(db, indent=1))
    # ---- choose the number of lines
    chosen = {}
    for fname, hists, h in runs:
        m = allm[fname]
        scale = max(1.0, m[max(m)]["chi2"] / m[max(m)]["ndf"])
        for v in m.values():
            v["bic"] = bic(v, scale)
        good = [k for k in m if m[k]["ok"]] or list(m)
        chosen[fname] = min(good, key=lambda k: m[k]["bic"])
    if a.fit_nsample == "auto-field":
        for B in {applied_field_gauss(h) for _, _, h in runs}:
            group = [f for f, _, h in runs if applied_field_gauss(h) == B]
            good = [k for k in ns_list if all(allm[f][k]["ok"] for f in group)] or ns_list
            k = min(good, key=lambda k: sum(allm[f][k]["bic"] for f in group))
            print(f"  fit: B0 = {B / 1e4:g} T: {k} fitted line(s) + Ag for all {len(group)} runs (lowest summed BIC; "
                  f"per run: {[chosen[f] for f in group]})")
            for f in group:
                chosen[f] = k
    fixd = refit_fixed_bkg(a, runs, allm, chosen) if a.fix_bkg else {f: allm[f] for f, _, _ in runs}
    fits = {}
    for fname, hists, h in runs:
        m = allm[fname]
        label = run_label(a, fname, h)
        if len(m) > 1:
            base = min(v["bic"] for v in m.values())
            print(f"  fit: {label}: model selection (dBIC < 0 favours more lines; ~ -10 is strong evidence)")
            for k in sorted(m):
                print(f"       {k} line(s): chi2/ndf = {m[k]['chi2']:.0f}/{m[k]['ndf']} = "
                      f"{m[k]['chi2'] / m[k]['ndf']:.4f}, BIC - min = {m[k]['bic'] - base:8.1f}"
                      + ("" if m[k]["ok"] else "  (rejected)") + ("   <- used" if k == chosen[fname] else ""))
        r = fits[fname] = dict(fixd[fname][chosen[fname]])
        r["label"] = label
        r["alt"] = {str(k): v for k, v in fixd[fname].items() if k != chosen[fname]}
        r["selection"] = {str(k): {"chi2": v["chi2"], "ndf": v["ndf"], "bic": v.get("bic"), "ok": v["ok"]}
                          for k, v in m.items()}
        print(f"  fit: {label}" + (" (Ag/background fixed)" if r.get("fixed") else "") + f": {r['ns']} fitted line(s) + Ag = {len(sample_idx(r))} sample line(s) + "
              f"{len(r['B']) - len(sample_idx(r))} Ag/background, chi2/ndf = {r['chi2']:.0f}/{r['ndf']} = "
              f"{r['chi2'] / r['ndf']:.3f}, total asym {r['asym']:.3f}")
        for i, (B, dB, l, dl, f) in enumerate(zip(r["B"], r["dB"], r["lam"], r["dlam"], r["frac"])):
            print(f"       {comp_name(r, i):7s}: B = {B:9.1f} +- {dB:5.1f} G ({B - r['B0']:+7.1f} G), "
                  f"lambda = {l:6.2f} +- {dl:4.2f} /us, frac = {f:.3f}")
    return fits


def plot_fit_distribution(a, runs, fits):
    """Field distribution from the fits: a Lorentzian per component at B_i, HWHM = lambda_i / gamma_mu (rad),
    area = fraction of the signal."""
    gam = 2 * np.pi * GAMMA_G                                       # rad / us / G
    colors = plt.cm.plasma(np.linspace(0, 0.85, len(runs)))
    fig, ax = plt.subplots(figsize=(8, 4.8))
    for (fname, hists, h), c in zip(runs, colors):
        r, B0 = fits[fname], applied_field_gauss(h)
        if a.norm_field != "none" and a.norm_window and B0:
            Bmin, Bmax = B0 * a.norm_window[0], B0 * a.norm_window[1]
        else:
            Bmin, Bmax = a.bmin or min(r["B"]) - 3000, a.bmax or max(r["B"]) + 3000
        B = np.linspace(Bmin, Bmax, 6000)
        P = lorentz_sum(r, B, a.fit_show_ag)
        fb = sum(f for i, f in enumerate(r["frac"]) if is_background(r, i))
        ax.plot(norm_x(B, B0, a.norm_field), P, color=c, lw=1.4,
                label=f"{r['label']}  ({sum(not is_background(r, i) for i in range(len(r['B'])))} sample lines, "
                      f"Ag+bkg frac {fb:.2f})")
    ax.set(xlabel=NORM_XLABEL[a.norm_field], ylabel="P(B), fraction of muons per G")
    ax.ticklabel_format(axis="x", useOffset=False, style="plain")
    ax.set_title(f"Field distribution from time-domain fits ({a.fit_window[0]}-{a.fit_window[1]} µs, "
                 f"Lorentzian per line, HWHM = λ/γμ)" + ("" if a.fit_show_ag else ", Ag/background omitted"), fontsize=9)
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    out = str(Path(a.out).with_name(Path(a.out).stem + "_fit_distribution.png"))
    fig.savefig(out, dpi=200)
    print("saved", out)


def plot_fit_check(a, runs, fits):
    """Data and fitted model for one detector per run, in three time slices."""
    slices = [(0.001, 0.03), (0.03, 0.15), (1.0, 1.03)]
    fig, axs = plt.subplots(len(runs), len(slices), figsize=(15, 2.4 * len(runs)), squeeze=False)
    for row, (fname, hists, h) in enumerate(runs):
        r = fits[fname]
        t, data = fit_data(a, hists, h)
        ncomp = len(r["B"])
        X = td_design(np.array(r["theta"]), t, ncomp, tuple(r["window"]))
        d = next(iter(data))
        y, s = data[d]
        model = X @ np.array(r["coefs"][str(d)])
        for col, (t1, t2) in enumerate(slices):
            ax = axs[row, col]
            m = (t >= t1) & (t <= t2)
            ax.errorbar(t[m], y[m], s[m], fmt="o", ms=1.5, lw=0.4, color="0.55", label="data")
            ax.plot(t[m], model[m], color="tab:red", lw=0.9, label="fit")
            ax.set_xlim(t1, t2)
            if col == 0:
                ax.set_ylabel(f"a(t), det {d}")
                ax.set_title(f"{r['label']}, χ²/ndf = {r['chi2'] / r['ndf']:.3f}", fontsize=8, loc="left")
            if row == len(runs) - 1:
                ax.set_xlabel("Time (µs)")
    axs[0, -1].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    out = str(Path(a.out).with_name(Path(a.out).stem + "_fit_check.png"))
    fig.savefig(out, dpi=150)
    print("saved", out)


# ================================================================ FFT window / apodisation / padding from the fits
def model_osc(fit, t, d):
    """Oscillating part of the fitted model (all lines, no constant / exp(t/tau) terms) for detector d."""
    n = len(fit["B"])
    X = td_design(np.array(fit["theta"]), t, n, tuple(fit["window"]))[:, :2 * n]
    return X @ np.array(fit["coefs"][str(d)])[:2 * n]


def ft_infinite(fit, d, f, t0):
    """Exact Fourier transform of the fitted lines from t0 to infinity (no window, no apodisation, no noise):
    the 'true' spectrum the FFT tries to estimate. Line i = Re[C e^{s t}], C = c1 - i c2, s = -lam + i w;
    int_t0^inf e^{s t} e^{-i W (t - t0)} dt = e^{s t0} / (i W - s)."""
    th, n = np.array(fit["theta"]), len(fit["B"])
    c = np.array(fit["coefs"][str(d)])
    W = 2 * np.pi * np.asarray(f)
    F = np.zeros(len(W), complex)
    for i in range(n):
        C = c[2 * i] - 1j * c[2 * i + 1]
        for s, Ci in ((-th[n + i] + 2j * np.pi * th[i], C), (-th[n + i] - 2j * np.pi * th[i], np.conj(C))):
            F += 0.5 * Ci * np.exp(s * t0) / (1j * W - s)
    return F


def plot_window_mask(a, B, B0):
    if a.norm_field != "none" and a.norm_window and B0:
        return (B >= B0 * a.norm_window[0]) & (B <= B0 * a.norm_window[1])
    return (B >= (a.bmin or 0)) & (B <= (a.bmax or B[-1]))


def choose_fft(a, runs, fits):
    """Pick the FFT time window, apodisation and zero padding from the fitted model of every run.
    For each candidate window (tmin .. tmax) and apodisation the expected error of the plotted spectrum
    (mean |FFT| of the detectors) is
        bias^2  = | s * |FFT of the noise-free model in that window| - |exact transform, infinite window| |^2
        noise^2 = s^2 * counting-noise variance of the mean |FFT| (from the Poisson errors of a(t))
    summed over the plotted field window except +-AG_EXCLUDE * B0 around the Ag line (its exact peak is
    ~100x the sample lines and can only be reached with a window of several us), relative to the exact
    spectrum, with s the best overall scale (amplitudes are normalised separately). Short windows: the sample
    lines are truncated and broadened, and the Ag line leaks over them; long windows: the sample lines have
    decayed (lambda ~ 25-45 /us) and only noise is added. The (window, apodisation) with the lowest error,
    summed over all runs, is used. Padding: the smallest factor for which the plotted (linearly interpolated)
    spectrum is within PAD_TOL of the finely sampled one."""
    tmin = a.tmin
    tmaxs = np.round(np.geomspace(0.02, 1.0, 26), 4)
    apods = ["none", "weak", "medium", "strong"]
    err = {k: np.zeros(len(tmaxs)) for k in apods}
    parts = {k: np.zeros((len(tmaxs), 2)) for k in apods}
    per_run = {}
    for fname, hists, h in runs:
        r, B0 = fits[fname], applied_field_gauss(h)
        t, data = fit_data(a, hists, h)
        dt = t[1] - t[0]
        N = 1 << int(np.ceil(np.log2(8.0 / dt)))                   # common 0.125 MHz grid for all windows
        f = np.fft.rfftfreq(N, dt)
        B = f / GAMMA_G
        reg = plot_window_mask(a, B, B0) & (np.abs(B - r["B"][0]) > AG_EXCLUDE * B0)
        Finf = np.mean([np.abs(ft_infinite(r, d, f[reg], tmin)) for d in data], 0)
        norm = np.sum(Finf ** 2)
        model = {d: model_osc(r, t, d) for d in data}
        e_run = {}
        for k in apods:
            for j, tm in enumerate(tmaxs):
                m = (t >= tmin) & (t <= tm)
                FT = np.mean([fourier(t, model[d], np.ones(len(t), bool), tmin, tm, 0, "mag", k, nfft=N)[1][reg]
                              for d in data], 0)
                w = musrfit_apodisation(m.sum(), k) if k != "none" else np.ones(m.sum())
                var = np.mean([np.sum((w * data[d][1][m] * dt) ** 2) for d in data]) / (2 * len(data))
                s = np.sum(FT * Finf) / (np.sum(FT ** 2) + reg.sum() * var)
                b2, n2 = np.sum((s * FT - Finf) ** 2) / norm, s ** 2 * var * reg.sum() / norm
                err[k][j] += b2 + n2
                parts[k][j] += (b2, n2)
                e_run[(k, j)] = b2 + n2
        kb, jb = min(e_run, key=e_run.get)
        per_run[fname] = (kb, tmaxs[jb])
    k_best = min(apods, key=lambda k: err[k].min())
    j_best = int(np.argmin(err[k_best]))
    a.apod_type, a.tmax = k_best, float(tmaxs[j_best])
    print(f"  FFT auto: window {tmin}-{a.tmax} us, {k_best} apodisation "
          f"(relative error {err[k_best][j_best] / len(runs):.3f} per run; bias {parts[k_best][j_best][0] / len(runs):.3f}, "
          f"noise {parts[k_best][j_best][1] / len(runs):.3f})")
    for fname, hists, h in runs:
        r = fits[fname]
        print(f"     {r['label']}: best alone {per_run[fname][0]} to {per_run[fname][1]} us; in the chosen window "
              + ", ".join(f"{comp_name(r, i)}: lam*T = {l * (a.tmax - tmin):.1f} "
                          f"({100 * (1 - np.exp(-l * (a.tmax - tmin))):.0f}% decayed)" for i, l in enumerate(r["lam"])))
    # ---- zero padding: compare the plotted (linearly interpolated) spectrum with a finely sampled one
    pads = [1, 2, 4, 8, 16, 32, 64, 128]
    perr = np.zeros(len(pads))
    for fname, hists, h in runs:
        r, B0 = fits[fname], applied_field_gauss(h)
        res = a.res or h["res"]
        n = int((a.tmax - tmin) / (res * a.pack * 1e-3))
        t = tmin + (np.arange(n + 2) + 0.5) * res * a.pack * 1e-3
        dets = [d for d in a.dets if str(d) in r["coefs"]]
        ref = None
        for p in [512] + pads:
            f, P = None, []
            for d in dets:
                f, Pd = fourier(t, model_osc(r, t, d), np.ones(len(t), bool), tmin, a.tmax, 0, "mag", a.apod_type,
                                pad=p)
                P.append(Pd)
            P = np.mean(P, 0)
            m = plot_window_mask(a, f / GAMMA_G, B0)
            if ref is None:
                ref = (f[m], P[m])
                continue
            e = np.max(np.abs(np.interp(ref[0], f, P) - ref[1])) / ref[1].max()
            perr[pads.index(p)] = max(perr[pads.index(p)], e)
    a.pad = next((p for p, e in zip(pads, perr) if e < PAD_TOL), pads[-1])
    print(f"  FFT auto: zero padding x{a.pad} (max interpolation error {100 * perr[pads.index(a.pad)]:.2f}% of the "
          f"highest peak; x1 = no padding: {100 * perr[0]:.1f}%)")
    if "fft_choice" in a.plots:
        plot_fft_choice(a, runs, fits, tmaxs, err, parts, pads, perr)


def plot_fft_choice(a, runs, fits, tmaxs, err, parts, pads, perr):
    fig, axs = plt.subplots(1, 3, figsize=(17, 4.8), gridspec_kw={"width_ratios": [1.2, 0.8, 1.3]})
    ax = axs[0]
    cols = {"none": "0.4", "weak": "tab:blue", "medium": "tab:green", "strong": "tab:red"}
    for k, e in err.items():
        ax.plot(tmaxs, e / len(runs), "o-", ms=3, color=cols[k], label=k)
    ax.plot(tmaxs, parts[a.apod_type][:, 0] / len(runs), "--", color=cols[a.apod_type], lw=0.8,
            label=f"{a.apod_type}: bias only")
    ax.plot(tmaxs, parts[a.apod_type][:, 1] / len(runs), ":", color=cols[a.apod_type], lw=1,
            label=f"{a.apod_type}: noise only")
    ax.plot([a.tmax], [err[a.apod_type][list(tmaxs).index(a.tmax)] / len(runs)], "k*", ms=14, zorder=5,
            label=f"used: {a.tmin}-{a.tmax} µs, {a.apod_type}")
    lam_s = [f["lam"][i] for f in fits.values() for i in sample_idx(f)]
    ax.axvspan(1 / max(lam_s), 3 / min(lam_s), color="0.9", zorder=0, label="1/λ(fastest) .. 3/λ(slowest sample line)")
    ax.set(xscale="log", yscale="log", xlabel="FFT window end tmax (µs)",
           ylabel="relative error of spectrum (per run)", title="window and apodisation")
    ax.legend(fontsize=7, frameon=False)
    ax = axs[1]
    ax.plot(pads, 100 * np.maximum(perr, 1e-4), "o-", color="k")
    ax.axhline(100 * PAD_TOL, color="tab:red", lw=0.8, ls="--", label=f"tolerance {100 * PAD_TOL:g}%")
    ax.plot([a.pad], [100 * perr[pads.index(a.pad)]], "r*", ms=14, label=f"used: x{a.pad}")
    ax.set(xscale="log", yscale="log", xlabel="zero padding factor (FFT length / data length)",
           ylabel="max interpolation error (% of highest peak)", title="zero padding")
    ax.set_xticks(pads, [str(p) for p in pads])
    ax.legend(fontsize=7, frameon=False)
    ax = axs[2]
    colors = plt.cm.plasma(np.linspace(0, 0.85, len(runs)))
    off = 0.0
    for (fname, hists, h), c in zip(runs, colors):
        r, B0 = fits[fname], applied_field_gauss(h)
        t, data = fit_data(a, hists, h)
        ones = np.ones(len(t), bool)
        f = fourier(t, data[next(iter(data))][0], ones, a.tmin, a.tmax, 0, "mag", a.apod_type, pad=a.pad)[0]
        Pd = np.mean([fourier(t, y, ones, a.tmin, a.tmax, 0, "mag", a.apod_type, pad=a.pad)[1] for y, s in data.values()], 0)
        Pm = np.mean([fourier(t, model_osc(r, t, d), ones, a.tmin, a.tmax, 0, "mag", a.apod_type, pad=a.pad)[1]
                      for d in data], 0)
        m = plot_window_mask(a, f / GAMMA_G, B0)
        Finf = np.mean([np.abs(ft_infinite(r, d, f[m], a.tmin)) for d in data], 0)
        keep = np.abs(f[m] / GAMMA_G - r["B"][0]) > AG_EXCLUDE * B0          # same scale as choose_fft
        s = np.sum(Pm[m][keep] * Finf[keep]) / np.sum(Finf[keep] ** 2)
        x = norm_x(f[m] / GAMMA_G, B0, a.norm_field)
        ax.plot(x, Pd[m] + off, color=c, lw=1.2, label=r["label"])
        ax.plot(x, Pm[m] + off, color="k", lw=0.8, ls="--", label="fitted model, same window" if off == 0 else None)
        ax.plot(x, np.minimum(s * Finf, 1.3 * Pm[m].max()) + off, color="0.5", lw=0.8, ls=":",
                label="fitted model, infinite window (clipped)" if off == 0 else None)
        off += 1.1 * Pm[m].max()
    ax.set(xlabel=NORM_XLABEL[a.norm_field], ylabel="|FFT|, mean of detectors (offset)",
           title=f"data vs fit: {a.tmin}-{a.tmax} µs, {a.apod_type}, padding x{a.pad}")
    ax.ticklabel_format(axis="x", useOffset=False, style="plain")
    ax.legend(fontsize=6, frameon=False, loc="upper right")
    fig.tight_layout()
    out = str(Path(a.out).with_name(Path(a.out).stem + "_fft_choice.png"))
    fig.savefig(out, dpi=150)
    print("saved", out)


def plot_fit_components(a, runs, fits):
    """One panel per run: each fitted sample line as a Lorentzian (area = fraction) and their sum."""
    gam = 2 * np.pi * GAMMA_G
    nc = min(3, len(runs)); nr = int(np.ceil(len(runs) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(5.2 * nc, 3.6 * nr), squeeze=False, sharex=True)
    lc = plt.cm.tab10(np.arange(10))
    for ax, (fname, hists, h) in zip(axs.flat, runs):
        r, B0 = fits[fname], applied_field_gauss(h)
        lo, hi = (a.norm_window if a.norm_field != "none" and a.norm_window else (0.985, 1.06))
        B = np.linspace(B0 * lo, B0 * hi, 4000)
        x = norm_x(B, B0, a.norm_field)
        tot = np.zeros_like(B)
        for i, (Bi, lam, fr) in enumerate(zip(r["B"], r["lam"], r["frac"])):
            if is_background(r, i) and not a.fit_show_ag:
                continue
            G = max(lam, 1e-3) / gam
            P = fr / np.pi * G / ((B - Bi) ** 2 + G ** 2)
            tot += P
            ci = lc[sample_idx(r).index(i) + 1] if i in sample_idx(r) else lc[7]   # line k: same colour everywhere
            ax.fill_between(x, P, color=ci, alpha=0.25, lw=0)
            ax.plot(x, P, color=ci, lw=1,
                    label=comp_name(r, i) + f": {Bi - B0:+.0f} G, λ = {lam:.1f}/µs, {fr:.2f}")
        ax.plot(x, tot, "k", lw=1.4, label="sum")
        bk = [f"{comp_name(r, i)} {r['B'][i] - B0:+.0f} G, λ={r['lam'][i]:.1f}, {r['frac'][i]:.2f}"
              for i in range(len(r["B"])) if is_background(r, i)]
        ax.set_title(f"{r['label']}: {r['ns']} fitted line(s) + Ag, χ²/ndf = {r['chi2'] / r['ndf']:.3f}"
                     + ("\nnot drawn: " + "; ".join(bk) if not a.fit_show_ag else ""), fontsize=8)
        ax.legend(fontsize=6, frameon=False)
        ax.ticklabel_format(axis="x", useOffset=False, style="plain")
    for ax in axs[-1]:
        ax.set_xlabel(NORM_XLABEL[a.norm_field])
    for ax in axs[:, 0]:
        ax.set_ylabel("P(B) (fraction / G)")
    for ax in list(axs.flat)[len(runs):]:
        ax.set_visible(False)
    fig.tight_layout()
    out = str(Path(a.out).with_name(Path(a.out).stem + "_fit_components.png"))
    fig.savefig(out, dpi=150)
    print("saved", out)


def is_background(r, i):
    """Component i is Ag / background-like: the Ag line itself, or a slow (lambda < BKG_LAM_MAX) component within
    AG_EXCLUDE * B0 of it (the BIC prefers a second such component at 6.5 T: the Ag/holder line is not a single
    Lorentzian). These are not sample lines and are left out of the sample field distribution."""
    return i == 0 or (abs(r["B"][i] - r["B"][0]) < AG_EXCLUDE * r["B0"] and r["lam"][i] < BKG_LAM_MAX)


def sample_idx(r):
    """Indices of the sample lines (not Ag / background), in order of field."""
    return [i for i in range(len(r["B"])) if not is_background(r, i)]


def comp_name(r, i):
    """'Ag', 'bkg' or 'line k' (k counts the sample lines only, in order of field)."""
    if i == 0:
        return "Ag"
    if is_background(r, i):
        return "bkg"
    return f"line {sum(not is_background(r, j) for j in range(1, i + 1))}"


def lorentz_sum(r, B, show_ag):
    gam = 2 * np.pi * GAMMA_G
    P = np.zeros_like(B)
    for i, (Bi, lam, fr) in enumerate(zip(r["B"], r["lam"], r["frac"])):
        if is_background(r, i) and not show_ag:
            continue
        G = max(lam, 1e-3) / gam
        P += fr / np.pi * G / ((B - Bi) ** 2 + G ** 2)
    return P


def run_fft(a, hists, h, r):
    """Mean |FFT| over detectors of the data and of the fitted model, same window/apodisation/padding.
    Returns (B in G, data, model); cached per run."""
    cache = a.__dict__.setdefault("_fft", {})
    key = (h.get("run"), a.tmin, a.tmax, a.apod_type, a.pad)
    if key not in cache:
        t, data = fit_data(a, hists, h)
        ones = np.ones(len(t), bool)
        ft = lambda y: fourier(t, y, ones, a.tmin, a.tmax, a.apod, "mag", a.apod_type, pad=a.pad)
        f = ft(data[next(iter(data))][0])[0]
        Pd = np.mean([ft(y)[1] for y, s in data.values()], 0)
        Pm = np.mean([ft(model_osc(r, t, d))[1] for d in data], 0)
        cache[key] = (f / GAMMA_G, Pd, Pm)
    return cache[key]


def by_field(runs):
    """[(B0, [runs at B0 sorted by T])] in order of field."""
    out = []
    for B0 in sorted({applied_field_gauss(h) for _, _, h in runs}):
        out.append((B0, sorted([r for r in runs if applied_field_gauss(r[2]) == B0], key=lambda r: r[2].get("T", 0))))
    return out


LINE_COLORS = plt.cm.tab10(np.arange(10))[[1, 2, 3, 4, 5, 6]]   # sample line 1, 2, ...: same colour in every figure


def plot_temperature_stacks(a, runs, fits):
    """One row per applied field, runs offset in order of temperature, x = B / B_Ag (fitted Ag line of each run):
    left, the field distribution from the time-domain fit (Lorentzians: no window, no FFT, no window artefacts);
    right, the data FFT with the fitted model's FFT processed identically (dashed). Ticks: fitted line centres."""
    groups = by_field(runs)
    lo, hi = a.norm_window if a.norm_window else (0.985, 1.06)
    fig, axs = plt.subplots(len(groups), 2, figsize=(13, 3.2 + 1.0 * max(len(g) for _, g in groups) * len(groups) / 2
                                                     + 1.6 * len(groups)), squeeze=False)
    for (B0, group), (ax1, ax2) in zip(groups, axs):
        colors = plt.cm.viridis(np.linspace(0, 0.85, max(len(group), 2)))
        Ps, ffts = [], []
        for fname, hists, h in group:
            r = fits[fname]
            Bag = r["B"][0]
            B = np.linspace(Bag * lo, Bag * hi, 5000)
            Ps.append((B / Bag, lorentz_sum(r, B, a.fit_show_ag)))
            Bf, Pd, Pm = run_fft(a, hists, h, r)
            m = (Bf >= Bag * lo) & (Bf <= Bag * hi)
            ffts.append((Bf[m] / Bag, Pd[m], Pm[m]))
        s1 = 0.8 * max(P.max() for _, P in Ps)
        s2 = 0.8 * max(Pd[np.abs(x - 1) > AG_EXCLUDE].max() for x, Pd, _ in ffts) * 1.6
        for k, ((fname, hists, h), (x, P), (xf, Pd, Pm), c) in enumerate(zip(group, Ps, ffts, colors)):
            r = fits[fname]
            ax1.plot(x, P + k * s1, color=c, lw=1.5, label=f"T = {h['T']:g} {h['Tunit']}")
            ax2.plot(xf, np.minimum(Pd, 1.5 * s2) + k * s2, color=c, lw=1.2)
            ax2.plot(xf, np.minimum(Pm, 1.5 * s2) + k * s2, color="k", lw=0.7, ls="--",
                     label="fitted model, same window" if k == 0 else None)
            for n_, i in enumerate(sample_idx(r)):
                K = r["B"][i] / r["B"][0]
                ax1.plot([K] * 2, [k * s1, np.interp(K, x, P) + k * s1], color=LINE_COLORS[n_], lw=1.2)
                ax2.plot([K] * 2, [k * s2, min(np.interp(K, xf, Pm), 1.5 * s2) + k * s2], color=LINE_COLORS[n_], lw=1.2)
        ax1.set(ylabel="P(B), offset", title=f"B0 = {B0 / 1e4:g} T: field distribution from the fits")
        ax2.set(ylabel="|FFT|, offset (Ag peak clipped)", title=f"B0 = {B0 / 1e4:g} T: data FFT")
        ax1.legend(fontsize=7, frameon=False, loc="upper right")
        ax2.legend(fontsize=7, frameon=False, loc="upper right")
        for ax in (ax1, ax2):
            ax.set_xlim(lo, hi)
            ax.set_yticks([])
    for ax in axs[-1]:
        ax.set_xlabel(r"$B/B_{\rm Ag}$")
    fig.suptitle(f"FFT: {a.tmin}-{a.tmax} µs, {apod_text(a)}; ticks = fitted line centres", fontsize=9)
    fig.tight_layout()
    out = str(Path(a.out).with_name(Path(a.out).stem + "_T_stacks.png"))
    fig.savefig(out, dpi=160)
    print("saved", out)


def plot_trends(a, runs, fits):
    """Knight-shift-like K = (B_i - B_Ag)/B_Ag, relaxation rate and fraction of every sample line against T,
    one marker per field. Filled: chosen model; open grey: one line fewer / more (does the trend survive?).
    Fraction panel also shows Ag + background together (black): a loss of sample signal (wipe-out) shows here."""
    groups = by_field(runs)
    marks = "osD^vP*"
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
    for g, (B0, group) in enumerate(groups):
        mk = marks[g % len(marks)]
        T = np.array([h["T"] for _, _, h in group])
        ch = [fits[f] for f, _, _ in group]
        nl = max(len(sample_idx(r)) for r in ch)
        for n_ in range(nl):
            pts = [(Ti, r, sample_idx(r)[n_]) for Ti, r in zip(T, ch) if len(sample_idx(r)) > n_]
            Tn = np.array([p[0] for p in pts])
            K = np.array([100 * (r["B"][i] / r["B"][0] - 1) for _, r, i in pts])
            dK = np.array([100 * r["dB"][i] / r["B"][0] for _, r, i in pts])
            lam = np.array([r["lam"][i] for _, r, i in pts]); dl = np.array([r["dlam"][i] for _, r, i in pts])
            fr = np.array([r["frac"][i] for _, r, i in pts])
            kw = dict(fmt=mk + "-", color=LINE_COLORS[n_], ms=6, capsize=3, lw=1)
            axs[0].errorbar(Tn, K, dK, label=f"{B0 / 1e4:g} T, line {n_ + 1}", **kw)
            axs[1].errorbar(Tn, lam, dl, **kw)
            axs[2].plot(Tn, fr, mk + "-", color=LINE_COLORS[n_], ms=6, lw=1)
        axs[2].plot(T, [sum(r["frac"][i] for i in range(len(r["B"])) if is_background(r, i)) for r in ch],
                    mk + "-", color="k", ms=6, lw=1, label=f"{B0 / 1e4:g} T, Ag + bkg")
        # one line fewer / more: for each chosen line, the nearest line of that model (within ALT_MATCH in K)
        for fname, _, h in group:
            r = fits[fname]
            for ns, alt in r.get("alt", {}).items():
                up = int(ns) > r["ns"]
                Ka = np.array([alt["B"][i] / alt["B"][0] - 1 for i in sample_idx(alt)])
                for n_, i in enumerate(sample_idx(r)):
                    if not len(Ka):
                        continue
                    j = int(np.argmin(np.abs(Ka - (r["B"][i] / r["B"][0] - 1))))
                    if abs(Ka[j] - (r["B"][i] / r["B"][0] - 1)) > ALT_MATCH:
                        continue
                    ia = sample_idx(alt)[j]
                    kw = dict(marker="^" if up else "v", mfc="none", mec=LINE_COLORS[n_], alpha=0.6, ms=7, ls="none")
                    axs[0].plot(h["T"], 100 * Ka[j], **kw)
                    axs[1].plot(h["T"], alt["lam"][ia], **kw)
                    axs[2].plot(h["T"], alt["frac"][ia], **kw)
    for up in (False, True):
        axs[0].plot([], [], marker="^" if up else "v", mfc="none", mec="0.4", ls="none",
                    label="same line, one line " + ("more" if up else "fewer") + " in the model")
    axs[0].set(ylabel=r"$K = (B_i - B_{\rm Ag})/B_{\rm Ag}$ (%)", title="line shift")
    axs[1].set(ylabel=r"$\lambda$ (µs$^{-1}$)", title="relaxation rate (linewidth)")
    axs[2].set(ylabel="fraction of total signal", title="fraction (wipe-out test)")
    Ts = [h["T"] for _, _, h in runs]
    for ax in axs:
        ax.set_xlabel("T (K)")
        if min(Ts) > 0 and max(Ts) / min(Ts) > 10:
            ax.set_xscale("log")
    axs[0].legend(fontsize=7, frameon=False, ncol=2)
    axs[2].legend(fontsize=7, frameon=False)
    fig.suptitle("time-domain fits" + (", Ag/background fixed across T at each field" if a.fix_bkg else ""), fontsize=9)
    fig.tight_layout()
    out = str(Path(a.out).with_name(Path(a.out).stem + "_trends.png"))
    fig.savefig(out, dpi=160)
    print("saved", out)


def plot_fft_map(a, runs, fits):
    """Colour map of the data FFT, one row per run (ordered by field, then T), x = B / B_Ag. Each row is scaled to
    its highest point away from the Ag line; the Ag peak saturates. White dots: fitted sample-line centres."""
    lo, hi = a.norm_window if a.norm_window else (0.985, 1.06)
    x = np.linspace(lo, hi, 1500)
    rows, labels, dots, seps = [], [], [], []
    for g, (B0, group) in enumerate(by_field(runs)):
        if g:
            seps.append(len(rows) - 0.5)
        for fname, hists, h in group:
            r = fits[fname]
            Bf, Pd, Pm = run_fft(a, hists, h, r)
            P = np.interp(x, Bf / r["B"][0], Pd)
            rows.append(P / P[np.abs(x - 1) > AG_EXCLUDE].max())
            labels.append(f"{B0 / 1e4:g} T, {h['T']:g} K")
            dots += [(r["B"][i] / r["B"][0], len(rows) - 1) for i in sample_idx(r)]
    fig, ax = plt.subplots(figsize=(9, 1.2 + 0.42 * len(rows)))
    im = ax.pcolormesh(x, np.arange(len(rows)), np.array(rows), cmap="magma", vmin=0, vmax=1, shading="nearest")
    ax.plot(*zip(*dots), "o", ms=3.5, color="w", mec="k", mew=0.5, label="fitted line centres")
    for y in seps:
        ax.axhline(y, color="w", lw=1.2)
    ax.set_yticks(range(len(rows)), labels, fontsize=8)
    ax.set(xlabel=r"$B/B_{\rm Ag}$", title=f"data FFT ({a.tmin}-{a.tmax} µs, {apod_text(a)}), each row scaled")
    fig.colorbar(im, ax=ax, label="|FFT| / max away from Ag", pad=0.01)
    ax.legend(fontsize=7, loc="upper right", framealpha=0.6)
    fig.tight_layout()
    out = str(Path(a.out).with_name(Path(a.out).stem + "_fft_map.png"))
    fig.savefig(out, dpi=160)
    print("saved", out)


def single_mode(a, runs):
    colors = plt.cm.plasma(np.linspace(0, 0.85, len(runs)))
    dcols = plt.cm.tab10(np.arange(len(a.dets)) % 10)
    if a.per_det:
        nc = min(2, len(runs)); nr = int(np.ceil(len(runs) / nc))
        figd, axd = plt.subplots(nr, nc, figsize=(7 * nc, 4 * nr), squeeze=False, sharex=True)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    for i, ((fname, hists, h), c) in enumerate(zip(runs, colors)):
        res = a.res or h.get("res")
        if res is None:
            raise SystemExit(f"{fname}: time resolution not found in header, pass --res (ns)")
        label = run_label(a, fname, h)
        specs, t0s = [], []
        B0 = applied_field_gauss(h)
        ag = fit_ag(a, hists, h, label) if a.sub_ag else None
        for j, d in enumerate(a.dets):
            if d not in hists:
                print(f"  {fname}: hist {d} missing, skipped"); continue
            t0 = a.t0 if a.t0 is not None else h["t0"].get(d)
            if t0 is None:
                t0 = float(np.argmax(hists[d]))
                print(f"  WARNING: hist {d}: t0 not in header, using max bin {t0:.0f}")
            t0s.append(t0)
            t, sig, ok = single_hist(hists[d], t0, res, a.pack, not a.no_bkg, a.tmin, a.tmax, a.n0_window)
            if ag is not None:
                sig = sig - ag_model(ag, d, t)
            f, P = fourier(t, sig, ok, a.tmin, a.tmax, a.apod, a.fft_mode if a.fft_mode != "real" else "mag", a.apod_type,
                           pad=a.pad)
            Bg = f / GAMMA_G
            fm = field_window(a, Bg, B0) if j == 0 else fm      # same grid for all detectors of a run
            specs.append(P[fm])
            if a.per_det:
                axd.flat[i].plot(norm_x(Bg[fm], B0, a.norm_field), P[fm], lw=0.7, color=dcols[j], label=f"det {d}")
        avg = np.mean(specs, axis=0)
        print(f"{label}: res={res} ns, t0={t0s}, {len(specs)} detectors averaged")
        avg = avg / ref_scale(a, Bg[fm], avg, B0, label) / a.signal_scale.get(fname, 1.0)
        x = norm_x(Bg[fm], B0, a.norm_field)
        ax.plot(x, avg + i * a.offset * (avg.max() if a.offset else 0), lw=1.2, color=c, label=label)
        if a.per_det:
            axd.flat[i].plot(x, avg, lw=2, color="k", label="average")
            axd.flat[i].set_title(label, fontsize=9)
            fft_axes(axd.flat[i], a, "|FFT| (arb.)")
            axd.flat[i].legend(fontsize=7, frameon=False, ncol=3)
    ylab = {"mag": "|FFT|", "power": "Power", "real": "|FFT|"}[a.fft_mode] + f", mean of {len(a.dets)} detectors" \
        + (" / reference peak" if a.norm_ref else
           f", scaled to {a.norm_signal:g} T signal (arb.)" if a.norm_signal else " (arb.)")
    fft_axes(ax, a, ylab)
    ax.set_title(f"Single-histogram FFT, {a.tmin}-{a.tmax} µs, "
                + apod_text(a) + (", Ag line subtracted" if a.sub_ag else ""), fontsize=9)
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(a.out, dpi=200)
    print("saved", a.out)
    if a.per_det:
        for k in range(len(runs), axd.size):
            axd.flat[k].set_visible(False)
        figd.tight_layout()
        out2 = str(Path(a.out).with_name(Path(a.out).stem + "_per_detector.png"))
        figd.savefig(out2, dpi=150)
        print("saved", out2)
    plt.show()


if __name__ == "__main__":
    main()