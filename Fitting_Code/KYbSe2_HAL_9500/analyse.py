"""KYbSe2 on HAL-9500 (PSI proposal 20261250, H || a): time-domain fit of every run, results table and figures.

    python analyse.py            (or the VS Code Run button; settings below)

Outputs
    results/fits.csv           every fitted line of every run: field, shift, K, lambda, fraction, phase (+ errors)
    figures/overlays_<kind>.png    each field: all temperatures overlaid against B (T), raw data and the fit,
                               nothing subtracted or normalised
    figures/scaled_<kind>.png  every run on one axis against B / B_Ag, Ag peak and raw data kept, with the fits
    figures/base_fields_<kind>.png   field evolution at base temperature: the coldest run at each field overlaid
                               against B - B_appl (G), raw, each divided by the maximum of its own Ag peak
    figures/base_waterfall_<kind>.png   the same as a waterfall zoomed on the sample lines: one trace per field,
                               lowest field at the bottom, Ag peak cut off
    figures/peak_shifts.png    peaks read from the power spectra against B0, every run: top, the sample peaks' shift
                               from B / B_Ag = 1 with their FWHM; middle, that shift divided by its 1 T value; bottom
                               (zoomed), the Ag peak's shift from B0; with the fit's spectrum read the same way and the
                               fitted centres
    figures/width_change.png   the same peaks' FWHM against B0, every run: in mT (with the Ag peak's FWHM, the FFT
                               resolution) and divided by its 1 T value; with the fitted line widths lambda / (pi gamma)
    figures/width_changed_scaledbyB0.png   the same with every FWHM divided by the applied field B0 of its run (G/T)
    figures/shift_fit.png      the peaks' shift against the true field (fitted Ag line), all temperatures at their own
                               field, one straight line per peak through every temperature (equal weights); residuals
    results/shift_fit.csv      the two lines: intercept, slope (%/T), errors, rms deviation
    results/peak_positions.csv the same readings; errors = spread over simulations of the fit with the data's noise
    figures/maps_<kind>.png    base temperature: B0 on x, B - B_Ag on y;  each field: B - B_Ag on x, T on y
    figures/stacks_<kind>.png  spectra stacked by temperature, with the fit processed identically
    figures/components.png     every run: Re FFT, the fit and its components (Ag, background, lines)
    figures/lambda_field.png   lambda of every sample line against B0: base temperature, then every other temperature
                               measured at more than one field
    figures/trends.png         K, lambda, fraction, phase offset of every line against T
    figures/field_dependence.png   the same against B0 at base temperature
    (<kind> = power: |FFT|^2, mag: |FFT|, re: phase-corrected real FFT)
Method
    hal/reduce.py   single-histogram asymmetry a(t) per detector: N0 from the first good points, background from
                    before t0
    hal/model.py    global fit of all detectors: Ag line + sample lines, exp(-lam t) cos(w t + phase); one phase per
                    detector shared by all lines plus one phase offset per line (PHASE = "line"); number of components
                    by BIC among physically acceptable models only (no sample line with a negative amplitude, no pair
                    of lines with opposite phases), one number per field; anything within 0.4% of Ag is background;
                    Ag (and narrow background) field and rate fixed to their mean over the temperatures at each
                    field; shifts from the fitted Ag line, K = (B_i - B_Ag) / B_Ag
    hal/spectra.py  spectra for display only, window / apodisation / padding chosen from the fitted lines
plot_musr.py (the old script, free phase per line and detector) is kept unchanged as a cross-check."""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one thread per process: the fits run in parallel over runs
import csv
import time
from pathlib import Path

import numpy as np

# ------------------------------------------------------------------------------------------------- settings: data
DATA = Path(r"C:\Users\TBrogan\strain-cell\Fitting_Code\KYbSe2_HAL_9500")
FILE = "deltat_tdc_hifi_2026_{}.root"
RUNS = None                 # None = every run file in DATA matching FILE; or a list, e.g. [1766, 1767]
DETECTORS = [2, 3, 4, 5, 6, 7, 8, 9]
MIN_FIELD = 1.0             # T: lower fields are skipped (10 mT = weak TF: no field-shifted lines)

# ---------------------------------------------------------------------------------------------- settings: fitting
FIT_WINDOW = (0.001, 3.0)   # us
FIT_PACK = 5                # raw bins per fit point (5 x 24.4 ps)
N0_WINDOW = 0.01            # us after FIT_WINDOW[0] averaged for N0
PHASE = "line"              # "line": one phase per detector + one offset per line (lowest BIC on every run);
                            # "common": one phase for all lines (papers); "free": per line and detector (old script)
MAX_LINES = 5               # most components besides Ag tried (one more than any field needs: +1 robustness check)
LINES = "field"             # number of lines: "field" = one per field (lowest summed BIC), "run", or a number
FIX_AG = True               # Ag / background field and rate fixed to their mean over the runs at each field
REFIT = False               # True: ignore results/fit_cache.json
WORKERS = max(1, (os.cpu_count() or 2) - 1)   # runs fitted in parallel

# ---------------------------------------------------------------------------------------------- settings: display
SHIFT_REF = "Ag"            # shifts B - B_ref: "Ag" = fitted Ag line, "nominal" = header field B0
SHIFT_RANGE = None          # (lo, hi) in mT for the shift axes, or None: from the fitted lines at each field
SPECTRA = ["power", "mag"]  # "power" = |FFT|^2 (musrview), "mag" = |FFT|, "re" = phase-corrected real FFT:
                            # each gets its own figures
SUBTRACT_AG = True          # remove the fitted Ag / background lines before the FFT (maps, stacks)
SPEC_RANGE = (-0.015, 0.075)    # B / B_Ag - 1 range used to choose the FFT window
BASE_RANGE = (-3000, 6000)  # G: B - B_appl range of the "base" figures
BASE_T_MAX = 0.05           # K: runs below this count as base temperature ("lambda" figure)
WATERFALL_RANGE = (0, 6000) # G: B - B_appl range of the waterfall
BASE_STEP = None            # vertical offset between fields in the waterfall (Ag peak = 1), None: from the
                            # tallest sample peak
FIGURES = ["overlays", "scaled", "base", "lambda", "peaks", "widths", "widths_B0", "shiftfit"]   # any of these and "maps", "stacks",
                                            # "components", "trends", "field"
PEAK_SIMS = 100             # "peaks": simulations of the fit + the data's noise, for the error of each reading
SHOW = False                # True: also open the figures in windows

import matplotlib                            # noqa: E402

if not SHOW:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt              # noqa: E402

from hal import io as hio                    # noqa: E402
from hal import figures, model, spectra      # noqa: E402
from hal.reduce import reduce_run           # noqa: E402

HERE = Path(__file__).resolve().parent
CFG = dict(PHASE=PHASE, MAX_LINES=MAX_LINES, LINES=LINES, FIX_AG=FIX_AG, REFIT=REFIT, FIT_WINDOW=list(FIT_WINDOW),
           FIT_PACK=FIT_PACK, N0_WINDOW=N0_WINDOW, DETECTORS=list(DETECTORS), WORKERS=WORKERS,
           SHIFT_REF=SHIFT_REF, SHIFT_RANGE=SHIFT_RANGE, SUBTRACT_AG=SUBTRACT_AG, BASE_RANGE=BASE_RANGE,
           BASE_STEP=BASE_STEP, WATERFALL_RANGE=WATERFALL_RANGE, BASE_T_MAX=BASE_T_MAX)


def run_numbers():
    """RUNS, or every run in DATA whose file name matches FILE."""
    if RUNS is not None:
        return list(RUNS)
    pre, suf = FILE.split("{}")
    nums = [p.name[len(pre):len(p.name) - len(suf)] for p in DATA.glob(FILE.format("*"))]
    return sorted(int(s) for s in nums if s.isdigit())


def load():
    runs = []
    for num in run_numbers():
        path = DATA / FILE.format(num)
        if not path.exists():
            print(f"missing {path.name}")
            continue
        run = hio.load_run(path)
        if run["B0"] is None or run["B0"] < MIN_FIELD * 1e4:
            print(f"skipped run {num}: B0 = {run['B0']:g} G < MIN_FIELD = {MIN_FIELD:g} T")
            continue
        run["t"], run["data"] = reduce_run(run, DETECTORS, FIT_WINDOW, FIT_PACK, N0_WINDOW)
        del run["hists"]
        runs.append(run)
    return sorted(runs, key=lambda r: (r["B0"], r["T"]))


def b_ref(run, fit):
    return (fit["B"][0], fit["dB"][0]) if SHIFT_REF == "Ag" else (run["B0"], 0.0)


def summary(runs, fits):
    print(f"\n=== fits ({PHASE} phase model; shifts from "
          + ("the fitted Ag line" if SHIFT_REF == "Ag" else "the header field") + ")")
    for run in runs:
        f = fits[run["run"]]
        Br, _ = b_ref(run, f)
        print(f"{run['B0'] / 1e4:g} T, {run['T']:g} K, run {run['run']}: {f['structure']}"
              + (" (fixed: " + ", ".join(r for i, r in enumerate(f["role"]) if f["fixed"][i]) + ")"
                 if any(f["fixed"]) else "")
              + f", chi2/ndf = {f['chi2']:.0f}/{f['ndf']} = {f['chi2'] / f['ndf']:.4f}")
        for i, role in enumerate(f["role"]):
            print(f"   {role:7s} B = {f['B'][i]:8.1f} +- {f['dB'][i]:4.1f} G, shift {(f['B'][i] - Br) / 10:+7.2f} mT,"
                  f" K = {100 * (f['B'][i] / Br - 1):6.3f}%, lambda = {f['lam'][i]:6.2f} +- {f['dlam'][i]:4.2f} /us,"
                  f" frac = {f['frac'][i]:.3f} +- {f['dfrac'][i]:.3f}, psi = {np.degrees(f['psi'][i]):+6.1f} +- "
                  f"{np.degrees(f['dpsi'][i]):4.1f} deg")


def write_csv(runs, fits, path):
    cols = ["run", "B0_T", "T_K", "phase_model", "model", "chi2_ndf", "component", "B_G", "dB_G",
            "shift_mT", "dshift_mT", "K_pct", "dK_pct", "lambda_per_us", "dlambda_per_us", "frac", "dfrac",
            "psi_deg", "dpsi_deg", "field_and_rate_fixed"]
    g = lambda v: f"{v:.6g}"                  # noqa: E731
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for run in runs:
            f = fits[run["run"]]
            Br, dBr = b_ref(run, f)
            n = f["n"]
            for i, role in enumerate(f["role"]):
                B, dB = f["B"][i], f["dB"][i]
                dshift = dB if (i == 0 and SHIFT_REF == "Ag") else np.hypot(dB, dBr)
                dK = 0.0 if (i == 0 and SHIFT_REF == "Ag") else 100 * np.hypot(dB, B / Br * dBr) / Br
                w.writerow([run["run"], g(run["B0"] / 1e4), g(run["T"]), f["phase"], f["structure"],
                            g(f["chi2"] / f["ndf"]), role, g(B), g(dB), g((B - Br) / 10), g(dshift / 10),
                            g(100 * (B / Br - 1)), g(dK), g(f["lam"][i]), g(f["dlam"][i]), g(f["frac"][i]),
                            g(f["dfrac"][i]), g(np.degrees(f["psi"][i])), g(np.degrees(f["dpsi"][i])),
                            bool(f["fixed"][i] and f["fixed"][n + i])])
    print("saved", path)


def write_peaks(runs, fits, peaks, path):
    """Peaks read from the power spectra (spectra.peak_positions): table on screen and CSV. Ag: shift from the header
    field B0; sample peaks: shift from SHIFT_REF. FWHM on the power spectrum (half the peak's maximum power)."""
    print(f"\n=== peaks read from the power spectra, +- spread over {PEAK_SIMS} noise simulations: Ag shift from "
          "B0, peak shifts from " + ("the Ag line" if SHIFT_REF == "Ag" else "B0") + ", FWHM")
    cols = ["run", "B0_T", "T_K", "peak", "shift_from", "B_peak_T", "shift_pct", "dshift_pct", "fwhm_mT", "dfwhm_mT",
            "half_low_shift_pct", "half_high_shift_pct", "fit_spectrum_shift_pct", "fitted_centre_shift_pct",
            "fit_spectrum_fwhm_mT", "fitted_width_mT"]
    g = lambda v: f"{v:.6g}"                  # noqa: E731
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for run in runs:
            f, pk = fits[run["run"]], peaks[run["run"]]
            Br, _ = b_ref(run, f)
            dpos = np.nanstd(pk["sim"][:, :, 0], axis=0)
            dfw = np.nanstd(pk["sim"][:, :, 2] - pk["sim"][:, :, 1], axis=0)
            txt = []
            for r, i in enumerate([0] + pk["lines"]):
                name = "Ag" if r == 0 else str(r)
                Bx, src = (run["B0"], "header B0") if r == 0 else (Br, "Ag line" if SHIFT_REF == "Ag" else "header B0")
                pos, lo, hi = pk["data"][r]
                s = 100 * (pos / Bx - 1)
                w.writerow([run["run"], g(run["B0"] / 1e4), g(run["T"]), name, src, g(pos / 1e4), g(s),
                            g(100 * dpos[r] / Bx), g((hi - lo) / 10), g(dfw[r] / 10), g(100 * (lo / Bx - 1)),
                            g(100 * (hi / Bx - 1)), g(100 * (pk["model"][r, 0] / Bx - 1)), g(100 * (f["B"][i] / Bx - 1)),
                            g((pk["model"][r, 2] - pk["model"][r, 1]) / 10), g(2 * figures.hwhm_mT(f["lam"][i]))])
                txt.append(f"{'Ag' if r == 0 else 'peak ' + name} {s:+.3f}% +- {100 * dpos[r] / Bx:.3f} "
                           f"(FWHM {(hi - lo) / 10:.1f} mT)")
            print(f"{run['B0'] / 1e4:g} T, {run['T']:g} K, run {run['run']}: " + "   ".join(txt))
    print("saved", path)


def shift_lines(runs, fits, peaks):
    """Straight line shift = a + b * B through the read shift of each sample peak against the true field B (the
    fitted Ag line, T): every run (all temperatures) with equal weight. Errors of a, b from the scatter about the
    line; chi2 with the reading errors (noise only) measures how far the points are from a straight line."""
    lin = []
    for k in range(max(len(peaks[r["run"]]["lines"]) for r in runs)):
        pts = []
        for run in runs:
            f, pk = fits[run["run"]], peaks[run["run"]]
            if k < len(pk["lines"]) and np.isfinite(pk["data"][k + 1, 0]):
                Br, _ = b_ref(run, f)
                pts.append((f["B"][0] / 1e4, 100 * (pk["data"][k + 1, 0] / Br - 1),
                            100 * np.nanstd(pk["sim"][:, k + 1, 0]) / Br, run["T"], run["run"]))
        B, K, dK, T = (np.array([p[c] for p in pts]) for c in range(4))
        X = np.column_stack([np.ones_like(B), B])
        coef = np.linalg.lstsq(X, K, rcond=None)[0]
        res = K - X @ coef
        ndf = len(B) - 2
        s2 = res @ res / ndf
        cov = s2 * np.linalg.inv(X.T @ X)
        lin.append({"peak": k + 1, "B": B, "K": K, "dK": dK, "T": T, "run": [p[4] for p in pts], "res": res,
                    "a": coef[0], "b": coef[1], "da": np.sqrt(cov[0, 0]), "db": np.sqrt(cov[1, 1]),
                    "rms": np.sqrt(s2), "chi2": float(np.sum((res / dK) ** 2)), "ndf": ndf})
    return lin


def write_shift_lines(lin, path):
    print("\n=== straight line per peak through every run's read shift (all temperatures, equal weights): "
          "shift (%) = a + b * B, B = the true field (fitted Ag line, T)")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["peak", "points", "a_pct", "da_pct", "b_pct_per_T", "db_pct_per_T", "rms_pct", "chi2_reading_errors",
                    "ndf"])
        for L in lin:
            w.writerow([L["peak"], len(L["B"]), f"{L['a']:.6g}", f"{L['da']:.6g}", f"{L['b']:.6g}", f"{L['db']:.6g}",
                        f"{L['rms']:.6g}", f"{L['chi2']:.6g}", L["ndf"]])
            print(f"peak {L['peak']} ({len(L['B'])} runs): a = {L['a']:.3f} +- {L['da']:.3f} %, "
                  f"b = {L['b']:+.4f} +- {L['db']:.4f} %/T, rms deviation {L['rms']:.3f} %, "
                  f"chi2/ndf with the reading errors = {L['chi2']:.0f}/{L['ndf']}")
    print("saved", path)


def main():
    t_start = time.time()
    res_dir, fig_dir = HERE / "results", HERE / "figures"
    res_dir.mkdir(exist_ok=True)
    fig_dir.mkdir(exist_ok=True)
    runs = load()
    fits = model.fit_all(runs, CFG, res_dir / "fit_cache.json")
    summary(runs, fits)
    write_csv(runs, fits, res_dir / "fits.csv")
    subtract = ("Ag", "bkg") if SUBTRACT_AG else ()
    win = spectra.choose_window(runs, fits, SPECTRA or ["re"], subtract, SPEC_RANGE, FIT_WINDOW[0])
    for kind in SPECTRA:
        if {"overlays", "scaled", "base"} & set(FIGURES):    # raw: nothing subtracted
            raw = {r["run"]: spectra.run_spectrum(r, fits[r["run"]], kind, win) for r in runs}
            if "overlays" in FIGURES:
                figures.plot_overlays(runs, fits, raw, kind, CFG, win, fig_dir / f"overlays_{kind}.png")
            if "scaled" in FIGURES:
                figures.plot_scaled(runs, fits, raw, kind, CFG, win, fig_dir / f"scaled_{kind}.png")
            if "base" in FIGURES:
                figures.plot_base_fields(runs, fits, raw, kind, CFG, win, fig_dir / f"base_fields_{kind}.png")
                figures.plot_base_waterfall(runs, fits, raw, kind, CFG, win, fig_dir / f"base_waterfall_{kind}.png")
        if "maps" in FIGURES or "stacks" in FIGURES:
            spec = {r["run"]: spectra.run_spectrum(r, fits[r["run"]], kind, win, subtract) for r in runs}
            if "maps" in FIGURES:
                figures.plot_maps(runs, fits, spec, kind, CFG, win, fig_dir / f"maps_{kind}.png")
            if "stacks" in FIGURES:
                figures.plot_stacks(runs, fits, spec, kind, CFG, win, fig_dir / f"stacks_{kind}.png")
    if {"peaks", "widths", "widths_B0", "shiftfit"} & set(FIGURES):
        peaks = {r["run"]: spectra.peak_positions(r, fits[r["run"]], win, PEAK_SIMS, seed=r["run"]) for r in runs}
        write_peaks(runs, fits, peaks, res_dir / "peak_positions.csv")
        if "peaks" in FIGURES:
            figures.plot_peaks(runs, fits, peaks, CFG, win, fig_dir / "peak_shifts.png")
        if "widths" in FIGURES:
            figures.plot_widths(runs, fits, peaks, CFG, win, fig_dir / "width_change.png")
        if "widths_B0" in FIGURES:
            figures.plot_widths(runs, fits, peaks, CFG, win, fig_dir / "width_changed_scaledbyB0.png", per_B0=True)
        if "shiftfit" in FIGURES:
            lin = shift_lines(runs, fits, peaks)
            write_shift_lines(lin, res_dir / "shift_fit.csv")
            figures.plot_shift_fit(runs, lin, CFG, fig_dir / "shift_fit.png")
    if "components" in FIGURES:
        full = {r["run"]: spectra.run_spectrum(r, fits[r["run"]], "re", win) for r in runs}
        figures.plot_components(runs, fits, full, CFG, win, fig_dir / "components.png")
    if "lambda" in FIGURES:
        figures.plot_lambda_field(runs, fits, CFG, fig_dir / "lambda_field.png")
    if "trends" in FIGURES:
        figures.plot_trends(runs, fits, CFG, fig_dir / "trends.png")
    if "field" in FIGURES:
        figures.plot_field(runs, fits, CFG, fig_dir / "field_dependence.png")
    print(f"done in {time.time() - t_start:.0f} s")
    if SHOW:
        plt.show()


if __name__ == "__main__":
    main()
