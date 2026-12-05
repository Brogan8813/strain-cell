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
NORM_WINDOW = ["0.985", "1.06"]   # with NORM_FIELD: plotted window in B/B0, per run (replaces --bmin/--bmax)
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
FIT_NSAMPLE = 3       # number of sample lines (plus the Ag line)
REFIT = False         # False: reuse cached fits (tdfit_cache.json in DATA) when settings are unchanged
SUB_AG = False        # subtract the Ag line from a(t) before the FFT (fitted per run on AG_WINDOW, where only Ag
AG_WINDOW = ["0.2", "2"]   # is left), so a longer --tmax sharpens the sample lines without Ag swamping them
DATA = r"C:\Users\TBrogan\strain-cell\Fitting_Code\KYbSe2_HAL9500"
RUNS = [1766, 1767, 1768, 1769, 1770]   # 1766-1769: 6.5 T at 0.02-1 K;  1770: 9 T at 0.02 K
INTERACTIVE_ARGS = [rf"{DATA}\deltat_tdc_hifi_2026_{r}.root" for r in RUNS] + [
    "--single", "--dets", "2", "3", "4", "5", "6", "7", "8", "9",   # single-histogram FFTs, averaged
    "--per-det",                     # extra figure: each detector's FFT per run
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
  + (["--fit-dist", "--fit-window", *FIT_WINDOW, "--fit-pack", str(FIT_PACK), "--fit-nsample", str(FIT_NSAMPLE)]
     if FIT_DIST else []) + (["--fit-show-ag"] if FIT_SHOW_AG else []) + (["--refit"] if REFIT else []) \
  + (["--sub-ag", "--ag-window", *AG_WINDOW] if SUB_AG else [])

GAMMA_MU = 135.538817  # MHz/T
GAMMA_G = GAMMA_MU * 1e-4  # MHz/G
TAU_MU = 2.1969811         # us
TO_GAUSS = {"g": 1.0, "oe": 1.0, "kg": 1e3, "mt": 10.0, "t": 1e4}
NORM_XLABEL = {"none": "Field (G)", "ratio": r"$B/B_0$", "shift": r"$(B-B_0)/B_0$ (%)"}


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


def fourier(t, A, ok, tmin, tmax, apod, mode, apod_type="gauss"):
    """FFT of A(t) on [tmin, tmax]; mean removed (musrfit dc-corrected), then apodisation:
    apod_type "gauss" = Gaussian sigma=apod (us, 0 = none), or musrfit "none"/"weak"/"medium"/"strong"."""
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
    p.add_argument("--fit-nsample", type=int, default=2, help="number of sample lines in the fit (plus Ag)")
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

    # sort by field, then temperature, if available
    if all("T" in h for _, _, h in runs):
        runs.sort(key=lambda r: (applied_field_gauss(r[2]) or 0, r[2]["T"]))
    a.multi_field = len({applied_field_gauss(h) for _, _, h in runs}) > 1   # then B goes in the legend
    a.signal_scale = signal_scales(a, runs)
    if a.fit_dist:
        fits = get_fits(a, runs)
        plot_fit_distribution(a, runs, fits)
        plot_fit_check(a, runs, fits)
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
            f, P = fourier(t, A, ok, a.tmin, a.tmax, a.apod, a.fft_mode, a.apod_type)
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
        return f"Gaussian apodisation σ = {a.apod} µs" if a.apod else "no apodisation"
    return "no apodisation" if a.apod_type == "none" else f"{a.apod_type} apodisation (musrfit)"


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


def tdfit(a, hists, h, label):
    """Time-domain fit, same model as the .msr: Ag + N sample lines, each A_i,d exp(-lam_i t) cos(w_i t + phi_i,d),
    fields and rates shared by all detectors, amplitude and phase free per detector.
    Fields/rates by scipy least_squares; amplitudes/phases solved linearly at each step (variable projection)."""
    from scipy.optimize import least_squares
    lo, hi = a.fit_window
    B0 = applied_field_gauss(h)
    t, data = fit_data(a, hists, h)
    ns = a.fit_nsample
    ncomp = 1 + ns
    # starting values: Ag from the late-time fit, sample lines from peaks of the Ag-subtracted early-time FFT
    ag = fit_ag(a, hists, h, label)
    specs = []
    for d in data:
        tt, sig, ok = single_hist(hists[d], h["t0"][d] if a.t0 is None else a.t0, a.res or h["res"], a.fit_pack,
                                  not a.no_bkg, lo, hi, a.n0_window)
        f, P = fourier(tt, sig - ag_model(ag, d, tt), ok, lo, 0.15, 0, "mag", "medium")
        specs.append(P)
    B, P = f / GAMMA_G, np.mean(specs, 0)
    w = np.flatnonzero((B > B0 * 1.003) & (B < B0 * 1.08))
    peaks = [i for i in w[1:-1] if P[i] > P[i - 1] and P[i] >= P[i + 1]]
    peaks = sorted(sorted(peaks, key=lambda i: -P[i])[:ns], key=lambda i: B[i])
    Bs = [B[i] for i in peaks] + [B0 * (1.016 + 0.024 * k) for k in range(ns - len(peaks))]
    f_ag = ag["om"] / (2 * np.pi)
    theta0 = np.array([f_ag] + [b * GAMMA_G for b in Bs] + [max(ag["lam"], 0.05)] + [25.0] * ns)
    fB0 = B0 * GAMMA_G
    lb = [f_ag - 0.5] + [fB0 * 0.995] * ns + [0.0] + [0.5] * ns
    ub = [f_ag + 0.5] + [fB0 * 1.10] * ns + [10.0] + [300.0] * ns
    theta0 = np.clip(theta0, np.array(lb) + 1e-9, np.array(ub) - 1e-9)
    fun = lambda th: td_solve(th, t, data, ncomp, (lo, hi))[0]
    sol = least_squares(fun, theta0, bounds=(lb, ub), x_scale=[0.05] + [1.0] * ns + [0.05] + [5.0] * ns,
                        diff_step=1e-7)
    r, coefs = td_solve(sol.x, t, data, ncomp, (lo, hi))
    chi2 = float(r @ r)
    ndf = len(r) - len(data) * (2 * ncomp + 2) - 2 * ncomp
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * max(1.0, chi2 / ndf)
        err = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        err = np.full(len(sol.x), np.nan)
    amps = np.array([[np.hypot(coefs[d][2 * i], coefs[d][2 * i + 1]) for i in range(ncomp)] for d in coefs])
    frac = amps.sum(0) / amps.sum()
    order = [0] + sorted(range(1, ncomp), key=lambda i: sol.x[i])            # Ag first, then by field
    out = {"label": label, "B0": B0, "chi2": chi2, "ndf": int(ndf), "window": [lo, hi], "pack": a.fit_pack,
           "theta": sol.x.tolist(),
           "B": [sol.x[i] / GAMMA_G for i in order], "dB": [err[i] / GAMMA_G for i in order],
           "lam": [sol.x[ncomp + i] for i in order], "dlam": [err[ncomp + i] for i in order],
           "frac": [frac[i] for i in order], "asym": float(amps.sum(1).mean()),
           "coefs": {str(d): c.tolist() for d, c in coefs.items()}}
    return out


def get_fits(a, runs):
    """Fit every run (or reuse tdfit_cache.json in the data folder when the settings are unchanged)."""
    import json
    fits = {}
    for fname, hists, h in runs:
        label = run_label(a, fname, h)
        cache = Path(fname).parent / "tdfit_cache.json"
        db = json.loads(cache.read_text()) if cache.exists() else {}
        key = "|".join(str(x) for x in (h.get("run"), a.fit_window, a.fit_pack, a.fit_nsample, a.n0_window,
                                        a.no_bkg, a.dets, a.t0, "v1"))
        if key in db and not a.refit:
            fits[fname] = db[key]
            print(f"  fit: {label}: cached (set REFIT = True / --refit to redo)")
        else:
            print(f"  fit: {label}: fitting ...")
            fits[fname] = db[key] = tdfit(a, hists, h, label)
            cache.write_text(json.dumps(db, indent=1))
        r = fits[fname]
        print(f"  fit: {label}: chi2/ndf = {r['chi2']:.0f}/{r['ndf']} = {r['chi2'] / r['ndf']:.3f}, "
              f"total asym {r['asym']:.3f}")
        for i, (B, dB, l, dl, f) in enumerate(zip(r["B"], r["dB"], r["lam"], r["dlam"], r["frac"])):
            print(f"       {'Ag    ' if i == 0 else f'line {i}'}: B = {B:9.1f} +- {dB:5.1f} G ({B - r['B0']:+7.1f} G), "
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
        P = np.zeros_like(B)
        for i, (Bi, lam, f) in enumerate(zip(r["B"], r["lam"], r["frac"])):
            if i == 0 and not a.fit_show_ag:
                continue
            G = max(lam, 1e-3) / gam                                # HWHM in G
            P += f / np.pi * G / ((B - Bi) ** 2 + G ** 2)
        ax.plot(norm_x(B, B0, a.norm_field), P, color=c, lw=1.4, label=f"{r['label']}  (Ag frac {r['frac'][0]:.2f})")
    ax.set(xlabel=NORM_XLABEL[a.norm_field], ylabel="P(B), fraction of muons per G")
    ax.ticklabel_format(axis="x", useOffset=False, style="plain")
    ax.set_title(f"Field distribution from time-domain fits ({a.fit_window[0]}-{a.fit_window[1]} µs, "
                 f"Lorentzian per line, HWHM = λ/γμ)" + ("" if a.fit_show_ag else ", Ag line omitted"), fontsize=9)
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
            f, P = fourier(t, sig, ok, a.tmin, a.tmax, a.apod, a.fft_mode if a.fft_mode != "real" else "mag", a.apod_type)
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