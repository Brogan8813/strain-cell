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
NORM_FIELD = "none"   # x axis: "none" = Field (G) | "ratio" = B/B0 | "shift" = (B-B0)/B0 in %
                      # B0 = applied field from each run header; use when overlaying different fields
DATA = r"C:\Users\TBrogan\strain-cell\Fitting_Code"
RUNS = [1766, 1767, 1768, 1769]
INTERACTIVE_ARGS = [rf"{DATA}\deltat_tdc_hifi_2026_{r}.root" for r in RUNS] + [
    "--single", "--dets", "2", "3", "4", "5", "6", "7", "8", "9",   # single-histogram FFTs, averaged
    "--per-det",                     # extra figure: each detector's FFT per run
    "--fwd", "2", "--bwd", "6",      # only used without --single
    "--alpha", "1.0",
    "--pack", "1", "--tmax", "2",    # only first 2 us used (time panel + FFT)
    # "--time", "--tzoom", "0.02",   # also show A(t) panel (first 20 ns)
    "--fft", "--apod", "1",          # FFT, 1 us Gaussian apodisation (0 = none)
    "--bmin", "64000", "--bmax", "69000",   # Gauss window, 6.5 T = 65 kG
    # "--list",                      # print histograms + header and exit
    "--norm-field", NORM_FIELD,
]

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


def single_hist(h, t0, res_ns, packing, use_bkg, tmin, tmax):
    """Single-histogram reduction: a(t) = (N(t)-bkg) e^{t/tau} / N0 - 1."""
    b = 0.0
    if use_bkg and t0 > 50:
        b = h[int(0.1 * t0):int(0.9 * t0)].mean()
    s = int(round(t0))
    y = pack(h[s:] - b * 1.0, packing)
    t = (np.arange(len(y)) + 0.5) * packing * res_ns * 1e-3
    y = y * np.exp(t / TAU_MU)
    w = (t >= tmin) & (t <= tmax)
    N0 = y[w].mean()
    a = y / N0 - 1.0
    return t, a, np.isfinite(a)


def fourier(t, A, ok, tmin, tmax, apod, mode):
    """FFT of A(t) on [tmin, tmax]; mean removed, optional Gaussian apodisation sigma=apod (us)."""
    m = (t >= tmin) & (t <= tmax)
    y = np.where(ok, A, 0.0)[m]
    tt = t[m]
    y = y - y[ok[m]].mean()
    if apod:
        y = y * np.exp(-0.5 * ((tt - tt[0]) / apod) ** 2)
    dt = tt[1] - tt[0]
    N = 1 << int(np.ceil(np.log2(4 * len(y))))           # x4 zero padding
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
    p.add_argument("--apod", type=float, default=0.0, help="Gaussian apodisation sigma (us), 0 = none")
    p.add_argument("--bmin", type=float, default=0.0, help="FFT window min, Gauss")
    p.add_argument("--bmax", type=float, help="FFT window max, Gauss (default: Nyquist)")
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

    # sort by temperature if available
    if all("T" in h for _, _, h in runs):
        runs.sort(key=lambda r: r[2]["T"])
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
            f, P = fourier(t, A, ok, a.tmin, a.tmax, a.apod, a.fft_mode)
            Bg = f / GAMMA_G
            if a.bmax and a.bmax > Bg[-1]:
                print(f"  WARNING: bmax {a.bmax:.0f} G above Nyquist {Bg[-1]:.0f} G -> reduce --pack")
            fm = (Bg >= a.bmin) & (Bg <= (a.bmax or Bg[-1]))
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
        axf.set_title(f"FFT of {a.tmin}-{a.tmax} µs, " + (f"apodisation σ = {a.apod} µs" if a.apod else "no apodisation"), fontsize=9)
    fig.tight_layout()
    fig.savefig(a.out, dpi=200)
    print("saved", a.out)
    plt.show()


def run_label(a, fname, h):
    if a.labels:
        return a.labels[a.files.index(fname)]
    parts = [f"run {h.get('run') or Path(fname).stem}"]
    if "T" in h:
        parts.insert(0, f"T = {h['T']:g} {h['Tunit']}")
    return ", ".join(parts)


def fft_axes(ax, a, ylab):
    ax.set(xlabel=NORM_XLABEL[a.norm_field], ylabel=ylab)
    if a.norm_field == "none":         # frequency axis only meaningful for an absolute field axis
        sec = ax.secondary_xaxis("top", functions=(lambda B: B * GAMMA_G, lambda f: f / GAMMA_G))
        sec.set_xlabel("Frequency (MHz)", fontsize=8)
    ax.ticklabel_format(axis="x", useOffset=False, style="plain")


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
        for j, d in enumerate(a.dets):
            if d not in hists:
                print(f"  {fname}: hist {d} missing, skipped"); continue
            t0 = a.t0 if a.t0 is not None else h["t0"].get(d)
            if t0 is None:
                t0 = float(np.argmax(hists[d]))
                print(f"  WARNING: hist {d}: t0 not in header, using max bin {t0:.0f}")
            t0s.append(t0)
            t, sig, ok = single_hist(hists[d], t0, res, a.pack, not a.no_bkg, a.tmin, a.tmax)
            f, P = fourier(t, sig, ok, a.tmin, a.tmax, a.apod, a.fft_mode if a.fft_mode != "real" else "mag")
            Bg = f / GAMMA_G
            fm = (Bg >= a.bmin) & (Bg <= (a.bmax or Bg[-1]))
            specs.append(P[fm])
            if a.per_det:
                axd.flat[i].plot(norm_x(Bg[fm], B0, a.norm_field), P[fm], lw=0.7, color=dcols[j], label=f"det {d}")
        if a.bmax and a.bmax > Bg[-1]:
            print(f"  WARNING: bmax {a.bmax:.0f} G above Nyquist {Bg[-1]:.0f} G -> reduce --pack")
        avg = np.mean(specs, axis=0)
        print(f"{label}: res={res} ns, t0={t0s}, {len(specs)} detectors averaged")
        x = norm_x(Bg[fm], B0, a.norm_field)
        ax.plot(x, avg + i * a.offset * (avg.max() if a.offset else 0), lw=1.2, color=c, label=label)
        if a.per_det:
            axd.flat[i].plot(x, avg, lw=2, color="k", label="average")
            axd.flat[i].set_title(label, fontsize=9)
            fft_axes(axd.flat[i], a, "|FFT| (arb.)")
            axd.flat[i].legend(fontsize=7, frameon=False, ncol=3)
    ylab = {"mag": "|FFT|", "power": "Power", "real": "|FFT|"}[a.fft_mode] + f", mean of {len(a.dets)} detectors (arb.)"
    fft_axes(ax, a, ylab)
    ax.set_title(f"Single-histogram FFT, {a.tmin}-{a.tmax} µs, "
                 + (f"apodisation σ = {a.apod} µs" if a.apod else "no apodisation"), fontsize=9)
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