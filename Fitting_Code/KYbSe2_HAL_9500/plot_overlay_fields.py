#!/usr/bin/env python3
"""
From the PSI MusrRoot .root files: one figure per applied field, overlaying every run at that
field. Each curve = single-histogram |FFT| averaged over the positron detectors (default 2-9).
No normalisation between runs, no offsets. Optional Gaussian fit per run (--fit).

Field / temperature per run from the .root RunHeader; override in CONFIG (FIELDS / TEMPS).
Needs plot_musr.py in the same folder.  Run with no arguments (VS Code Run button) -> CONFIG.
"""
import argparse, re, sys
from pathlib import Path
from collections import defaultdict
import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plot_musr as pm   # noqa: E402

# ---- CONFIG ------------------------------------------------------------------
DATA = str(Path(__file__).resolve().parent)   # folder of this script; or e.g. r"C:\...\KYbSe2_HAL_9500"
RUNS = None                 # None = every *_<run>.root in DATA; or e.g. [1766, 1767]
FIELDS = {}                 # manual override, Tesla: {1766: 6.5}
TEMPS = {}                  # manual override, K
# FFT settings per applied field (Tesla). Nearest entry within 20 % is used, else the defaults.
#   tmax/apod in us, halfwidth = plot/fit window B0 +- halfwidth in G
PER_FIELD = {
    6.5:  dict(tmax=2, apod=1, halfwidth=1500),
    0.01: dict(tmax=8, apod=3, halfwidth=60),    # 10 mT: 1.36 MHz, needs a long window
}
INTERACTIVE_ARGS = [
    "--folder", DATA,
    "--dets", "2", "3", "4", "5", "6", "7", "8", "9",
    "--tmax", "2", "--apod", "1", "--halfwidth", "1500",   # defaults for fields not in PER_FIELD
    "--bb0",                         # x axis = B / B0 (B0 = applied field from header)
    "--combined",                    # all runs of all fields on ONE plot (needs --bb0)
    # "--xlim", "0.99", "1.01",      # B/B0 range of the combined plot
    "--fit",                         # Gaussian + constant fit per run (remove to hide)
]
# ------------------------------------------------------------------------------


def to_T(val, unit):
    u = (unit or "").lower()
    return val * {"t": 1, "mt": 1e-3, "g": 1e-4, "kg": 0.1, "oe": 1e-4}.get(u, 1e-4 if val > 100 else 1)


def gauss(B, A, B0, s, c):
    return A * np.exp(-0.5 * ((B - B0) / s) ** 2) + c


def settings(a, B):
    s = dict(tmax=a.tmax, apod=a.apod, halfwidth=a.halfwidth)
    if B:
        near = min(PER_FIELD, key=lambda k: abs(k - B), default=None)
        if near is not None and abs(near - B) <= 0.2 * near:
            s.update(PER_FIELD[near])
    return s


def avg_fft(hists, h, a, res, st):
    specs, t0s = [], []
    for d in a.dets:
        if d not in hists:
            print(f"    hist {d} missing, skipped"); continue
        t0 = h["t0"].get(d)
        if t0 is None:
            t0 = float(np.argmax(hists[d]))
            print(f"    WARNING hist {d}: t0 not in header, using max bin {t0:.0f}")
        t0s.append(t0)
        t, sig, ok = pm.single_hist(hists[d], t0, res, a.pack, True, a.tmin, st["tmax"])
        f, P = pm.fourier(t, sig, ok, a.tmin, st["tmax"], st["apod"], "mag")
        specs.append(P)
    return f / pm.GAMMA_G, np.mean(specs, axis=0), t0s


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--folder", default=DATA)
    p.add_argument("--runs", type=int, nargs="+", default=RUNS)
    p.add_argument("--dets", type=int, nargs="+", default=[2, 3, 4, 5, 6, 7, 8, 9])
    p.add_argument("--pack", type=int, default=1)
    p.add_argument("--tmin", type=float, default=0.0)
    p.add_argument("--tmax", type=float, default=2.0)
    p.add_argument("--apod", type=float, default=1.0, help="Gaussian apodisation sigma (us), 0 = none")
    p.add_argument("--res", type=float, help="time resolution ns (default: header)")
    p.add_argument("--halfwidth", type=float, default=1500, help="plot window B_applied +- this (G)")
    p.add_argument("--field-tol", type=float, default=0.01, help="T, runs closer than this are grouped")
    p.add_argument("--fit", action="store_true")
    p.add_argument("--bb0", action="store_true", default=True, help="x axis B/B0 (default on)")
    p.add_argument("--combined", action="store_true", default=True, help="all fields on one plot (default on)")
    p.add_argument("--separate", action="store_true", help="one figure per field instead of combined")
    p.add_argument("--xlim", type=float, nargs=2, help="x range of the combined plot (B/B0)")
    a = p.parse_args(INTERACTIVE_ARGS if ("ipykernel" in sys.modules or len(sys.argv) == 1) else None)

    if a.separate:
        a.combined = False
    print(f"script: {Path(__file__).resolve()}")
    print(f"mode: {'COMBINED (one plot, B/B0)' if a.combined else 'separate figure per field'}")
    plt.close("all")                 # drop figures left over from earlier runs (Interactive Window)
    folder = Path(a.folder)
    files = {}
    for f in sorted(folder.rglob("deltat_*.root")):          # also searches subfolders
        m = re.search(r"(\d{3,})$", f.stem)
        if m and (a.runs is None or int(m.group(1)) in a.runs):
            files[int(m.group(1))] = f
    if not files:
        raise SystemExit(f"no deltat_*_<run>.root files in {folder} or its subfolders")
    print(f"{len(files)} runs found in {folder}")

    groups = defaultdict(list)
    for run, f in files.items():
        hists, h, _ = pm.load_run(f, r"hDecay(\d+)$")
        B = FIELDS.get(run, to_T(h["B"], h.get("Bunit")) if "B" in h else None)
        T = TEMPS.get(run, h.get("T"))
        print(f"run {run}: {f.name}, B = {B} T, T = {T} K, {len(hists)} hists")
        key = round(B / a.field_tol) * a.field_tol if B is not None else None
        groups[key].append((T if T is not None else np.inf, run, f, hists, h))

    if a.combined:
        a.bb0 = True
        figc, axc = plt.subplots(figsize=(9, 5.4))
        cmaps = [plt.cm.Blues, plt.cm.Reds, plt.cm.Greens, plt.cm.Purples, plt.cm.Oranges, plt.cm.Greys]
    for gi, key in enumerate(sorted(groups, key=lambda k: (k is None, k or 0))):
        members = sorted(groups[key], key=lambda r: r[0])
        if a.combined:
            if key is None:
                print("  runs with unknown field skipped in combined plot"); continue
            fig, ax = figc, axc
            colors = cmaps[gi % len(cmaps)](np.linspace(0.45, 0.95, len(members)))
        else:
            fig, ax = plt.subplots(figsize=(8, 4.8))
            colors = plt.cm.plasma(np.linspace(0, 0.85, len(members)))
        st = settings(a, key)
        print(f"\n=== B = {key} T, settings {st}")
        bb0 = a.bb0 and key is not None
        for (T, run, f, hists, h), c in zip(members, colors):
            res = a.res or h.get("res")
            if res is None:
                raise SystemExit(f"{f.name}: time resolution not in header, pass --res")
            Bg, P, t0s = avg_fft(hists, h, a, res, st)
            B0 = FIELDS.get(run, to_T(h["B"], h.get("Bunit")) if "B" in h else key) * 1e4 if key is not None else None
            if key is not None:
                w = (Bg >= max(B0 - st["halfwidth"], 0)) & (Bg <= B0 + st["halfwidth"])
                if B0 + st["halfwidth"] > Bg[-1]:
                    print(f"  WARNING: window above Nyquist ({Bg[-1]:.0f} G) -> reduce --pack")
            else:
                w = np.ones_like(Bg, bool)
            X = Bg / B0 if bb0 else Bg
            lab = (f"T = {T:g} K" if np.isfinite(T) else "T = ?") + f" (run {run})"
            if a.combined:
                lab = f"{key * 1e3:g} mT, " + lab if key < 1 else f"{key:g} T, " + lab
            ax.plot(X[w], P[w], lw=1, color=c, label=lab)
            msg = f"  run {run}, T = {T}: t0 = {sorted(set(t0s))}"
            if a.fit and w.sum() > 10:
                from scipy.optimize import curve_fit
                x, y = Bg[w], P[w]
                p0 = [y.max() - np.median(y), x[np.argmax(y)], st["halfwidth"] / 20, np.median(y)]
                try:
                    popt, pcov = curve_fit(gauss, x, y, p0=p0)
                    err = np.sqrt(np.diag(pcov))
                    ax.plot(x / B0 if bb0 else x, gauss(x, *popt), "--", lw=1.3, color=c)
                    msg += (f" | fit B = {popt[1]:.2f} +- {err[1]:.2f} G, "
                            f"FWHM = {2.3548 * abs(popt[2]):.2f} +- {2.3548 * err[2]:.2f} G")
                    if B0:
                        msg += (f", B/B0 - 1 = {(popt[1] / B0 - 1) * 1e2:.3f} +- {err[1] / B0 * 1e2:.3f} %"
                                f" (B0 = {B0:.1f} G)")
                except Exception as e:
                    msg += f" | fit failed: {e}"
            print(msg)
        if a.combined:
            continue
        ttl = (f"B = {key:g} T" if key is not None else "field unknown") + \
              f"  |  |FFT| mean of dets {a.dets[0]}-{a.dets[-1]}, {a.tmin}-{st['tmax']} µs, apod {st['apod']} µs"
        ax.set_title(ttl, fontsize=9)
        if bb0:
            Bref = key * 1e4
            ax.set(xlabel=r"$B/B_0$", ylabel="|FFT| (arb., same units for all runs)")
            ax.axvline(1, color="0.6", lw=0.6, ls=":")
            sec = ax.secondary_xaxis("top", functions=(lambda x: x * Bref, lambda B: B / Bref))
            sec.set_xlabel(f"Field (G), for B0 = {Bref:g} G", fontsize=8)
        else:
            ax.set(xlabel="Field (G)", ylabel="|FFT| (arb., same units for all runs)")
            sec = ax.secondary_xaxis("top", functions=(lambda B: B * pm.GAMMA_G, lambda f: f / pm.GAMMA_G))
            sec.set_xlabel("Frequency (MHz)", fontsize=8)
        ax.ticklabel_format(axis="x", useOffset=False, style="plain")
        ax.legend(fontsize=8, frameon=False)
        fig.tight_layout()
        out = folder / f"root_overlay_{'B' + format(key, 'g') + 'T' if key is not None else 'B_unknown'}.png"
        fig.savefig(out, dpi=200)
        print("saved", out)
    if a.combined:
        axc.set(xlabel=r"$B/B_0$  ($B_0$ = applied field of each run)",
                ylabel="|FFT| (arb., same units for all runs)")
        axc.axvline(1, color="0.6", lw=0.6, ls=":")
        if a.xlim:
            axc.set_xlim(*a.xlim)
        sec = axc.secondary_xaxis("top", functions=(lambda x: (x - 1) * 100, lambda y: y / 100 + 1))
        sec.set_xlabel(r"$B/B_0 - 1$ (%)", fontsize=8)
        axc.set_title("|FFT| mean of dets " + f"{a.dets[0]}-{a.dets[-1]}; window/apodisation per field: "
                      + ", ".join(f"{k:g} T: {v['tmax']}/{v['apod']} µs" for k, v in PER_FIELD.items()), fontsize=8)
        axc.legend(fontsize=7, frameon=False, ncol=2)
        figc.tight_layout()
        out = folder / "root_overlay_all_BB0.png"
        figc.savefig(out, dpi=200)
        print("saved", out)
    plt.show()


if __name__ == "__main__":
    main()