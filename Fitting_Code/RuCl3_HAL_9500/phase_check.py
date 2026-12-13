"""Are the detector phases right? Calibrate every high-field run with the configured model and compare.

    python phase_check.py                   (or the VS Code Run button; settings below)
    python phase_check.py --write           also store per-field phases in config.toml ([phases."<B0>"])

Why. The fit has one common phase phi; the per-detector phases phi_i only combine F1-F8. Self-calibration
(pipeline.calibrate_phases) fits phi_i with the configured model, so a model that misses part of the line, or an Ag
line that wanders onto sample structure, tilts all phi_i together. With self-calibrated phases the combined fit then
finds phi ~ 0 by construction and the error is invisible, but it rotates dispersion into the Re spectrum: an
antisymmetric distortion (extra weight on one side, negative on the other). That happened to run 1840 (9.5 T base,
-15 deg) and 1844 (9.5 T, 4 K, -9 deg) with the Ag + 2 Gaussian model, and made their spectra look different from
1843 (9.5 T, 2 K). Phased right, the three are the same within noise.

What it checks (t0's are the same in every run, so phi_i can only depend on the field):
  1. runs at the same field: the same phi_i, apart from a common offset (which the fit's phi absorbs). The relative
     scatter (phi_i - run mean) between runs should be ~ the errors (~1 deg);
  2. across fields: phi_i(nu) = a_i + 360 deg * nu * tau_i, a straight line in the frequency (tau_i = counter timing
     offset). Residuals should be a few degrees at most; a run whose phases all sit off the line by the same amount
     had its common phase pulled by the model.
--write stores, for every field, the weighted circular mean of phi_i over the runs at that field. Runs then use these
(no self-calibration) and fit their own common phi with the configured model: phi becomes visible in the output,
and runs at one field share exactly the same combination of counters.

Outputs: printed tables, figures/phases.png (phi_i against nu with the line fits; residuals; per-run offsets).
"""
import argparse
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

# ------------------------------------------------------------------------------------------------- settings
HERE = Path(__file__).resolve().parent
CONFIG = HERE / "config.toml"
RUNS = None                     # None = every run file in [data] dir inside [data] field_range_T; or a list
WORKERS = 6                     # parallel calibrations (each ~15-30 s)
FIELD_DECIMALS = 2              # field key of [phases."<B0>"], e.g. "9.5"

import matplotlib                                      # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                         # noqa: E402

from hal9500.config import load_config, write_phases   # noqa: E402
from hal9500.io import find_run_file, load_run          # noqa: E402
from hal9500.model import TFModel                       # noqa: E402
from hal9500.pipeline import calibrate_phases           # noqa: E402
from hal9500.reduce import rrf_frequency                # noqa: E402


def run_list(cfg):
    if RUNS is not None:
        return list(RUNS)
    from analyse import run_numbers                     # same file discovery as analyse.py
    out = []
    lo, hi = cfg["data"]["field_range_T"] or (-np.inf, np.inf)
    for num in run_numbers(cfg):
        run = load_run(find_run_file(num, cfg["data"]["dir"], cfg["data"]["pattern"]))
        if lo <= run.B0 <= hi:
            out.append(num)
    return out


def calibrate(num):
    cfg = load_config(CONFIG)
    model = TFModel(cfg["model"])
    run = load_run(find_run_file(num, cfg["data"]["dir"], cfg["data"]["pattern"]))
    t = time.perf_counter()
    phases, per, comb = calibrate_phases(run, cfg, model)
    return dict(run=num, B0=run.B0, T=run.T, nu=rrf_frequency(cfg, run.B0), phases=phases,
                err={n: r.errors["phi"] for n, r in per.items()}, chi2r=comb.chi2_red,
                seconds=time.perf_counter() - t)


def wrap(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def wrap_rad(x):
    return (np.asarray(x) + np.pi) % (2 * np.pi) - np.pi


def circ_mean(ph, err):
    w = 1 / np.asarray(err) ** 2
    m = np.rad2deg(np.angle(np.sum(w * np.exp(1j * np.deg2rad(ph)))))
    return m, 1 / np.sqrt(w.sum())


def field_key(B0):
    return f"{B0:.{FIELD_DECIMALS}f}".rstrip("0").rstrip(".")


def analyse_phases(res):
    dets = list(res[0]["phases"])
    by_field = {}
    for r in res:
        by_field.setdefault(field_key(r["B0"]), []).append(r)

    print("\n=== self-calibrated detector phases (deg) with the configured model")
    print(f"{'run':>5} {'B0':>5} {'T':>6} " + " ".join(f"{d:>12}" for d in dets) + "  chi2r")
    for r in sorted(res, key=lambda r: (r["B0"], r["T"])):
        print(f"{r['run']:5d} {r['B0']:5.2f} {r['T']:6.3f} " +
              " ".join(f"{r['phases'][d]:7.1f}±{r['err'][d]:3.1f}" for d in dets) + f"  {r['chi2r']:.4f}")

    print("\n=== runs at the same field: common offset (absorbed by the fit's phi) and relative scatter")
    means = {}
    for key, rs in sorted(by_field.items(), key=lambda kv: float(kv[0])):
        mean = {d: circ_mean([r["phases"][d] for r in rs], [r["err"][d] for r in rs]) for d in dets}
        means[key] = mean
        if len(rs) < 2:
            continue
        for r in rs:
            dev = wrap([r["phases"][d] - mean[d][0] for d in dets])
            off = dev.mean()
            rel = dev - off
            e = np.array([r["err"][d] for d in dets])
            print(f"  {key:>4} T run {r['run']} ({r['T']:.2f} K): common offset {off:+6.1f} deg, relative "
                  f"scatter rms {rel.std():.1f} deg (errors ~{e.mean():.1f}); max |rel| {np.abs(rel).max():.1f} "
                  f"({dets[int(np.argmax(np.abs(rel)))]})")

    print("\n=== phi_i(nu) = a_i + 360 nu tau_i over all fields (circular regression: the 3 -> 6 T step is ~330 deg,")
    print("    so plain unwrapping is ambiguous; tau scanned, then weighted least squares on the wrapped residuals)")
    order = sorted(res, key=lambda r: r["nu"])
    nu = np.array([r["nu"] for r in order])
    fits = {}
    taus = np.arange(-5.0, 5.0, 0.0005) * 1e-3          # us
    for d in dets:
        phr = np.deg2rad([r["phases"][d] for r in order])
        e = np.array([r["err"][d] for r in order])
        W = 1 / e ** 2
        score = np.abs((W * np.exp(1j * (phr[None, :] - 2 * np.pi * nu[None, :] * taus[:, None]))).sum(1))
        tau0 = taus[np.argmax(score)]
        a0 = np.angle((W * np.exp(1j * (phr - 2 * np.pi * nu * tau0))).sum())
        ph = np.rad2deg(a0 + 2 * np.pi * nu * tau0 + wrap_rad(phr - a0 - 2 * np.pi * nu * tau0))   # unwrapped
        X = np.stack([np.ones_like(nu), nu], 1)
        cov = np.linalg.inv(X.T @ (W[:, None] * X))
        a, b = cov @ X.T @ (W * ph)
        resid = ph - (a + b * nu)
        fits[d] = (a, b, resid, ph)
        print(f"  {d}: tau = {b / 360 * 1e3:+7.3f} ± {np.sqrt(cov[1, 1]) / 360 * 1e3:.3f} ns   "
              f"rms residual {resid.std():.1f} deg   max {np.abs(resid).max():.1f} deg")
    common = np.array([np.mean([fits[d][2][i] for d in dets]) for i in range(len(order))])
    print("  per run: mean residual over counters (= common phase pulled by the model if not ~0):")
    for r, c in zip(order, common):
        print(f"    {r['run']} {r['B0']:4.1f} T {r['T']:6.3f} K: {c:+6.1f} deg")
    return dets, by_field, means, order, fits, common


def plot(dets, order, fits, common, path):
    nu = np.array([r["nu"] for r in order])
    fig, axes = plt.subplots(3, 1, figsize=(11, 12), layout="constrained")
    cols = [plt.get_cmap("tab10")(i) for i in range(len(dets))]
    for d, c in zip(dets, cols):
        a, b, resid, ph = fits[d]
        axes[0].plot(nu, ph, "o", color=c, label=d)
        xx = np.linspace(nu.min(), nu.max(), 50)
        axes[0].plot(xx, a + b * xx, "-", color=c, lw=0.8)
        axes[1].plot(nu, resid, "o-", color=c, lw=0.6, ms=4, label=d)
    for ax in axes[:2]:
        ax.grid(alpha=0.3)
        ax.set_xlabel("RRF frequency (MHz)")
    axes[0].set_ylabel("phi_i (deg, unwrapped)")
    axes[0].set_title("self-calibrated phase of each counter against frequency, straight-line fit "
                      "(slope = counter timing)", loc="left", fontsize=10)
    axes[0].legend(ncol=4, fontsize=8)
    axes[1].set_ylabel("residual (deg)")
    axes[1].set_title("residuals from the line: a run whose counters all move together had its common phase "
                      "pulled by the model", loc="left", fontsize=10)
    lab = [f"{r['run']}\n{r['B0']:g} T\n{r['T']:.2g} K" for r in order]
    axes[2].bar(range(len(order)), common, color=["C3" if abs(c) > 5 else "C0" for c in common])
    axes[2].set_xticks(range(len(order)), lab, fontsize=7)
    axes[2].axhline(0, color="0.5", lw=0.6)
    axes[2].set_ylabel("mean residual (deg)")
    axes[2].set_title("common phase offset of each run relative to the line fit (red: > 5 deg)", loc="left",
                      fontsize=10)
    axes[2].grid(alpha=0.3, axis="y")
    fig.suptitle("HAL-9500 detector phases, all high-field runs", fontsize=11)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=120)
    plt.close(fig)
    print("saved", path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true", help="store per-field phases in the config")
    a = ap.parse_args()
    cfg = load_config(CONFIG)
    runs = run_list(cfg)
    t = time.time()
    with ProcessPoolExecutor(WORKERS) as ex:
        res = list(ex.map(calibrate, runs))
    print(f"calibrated {len(res)} runs in {time.time() - t:.0f} s")
    dets, by_field, means, order, fits, common = analyse_phases(res)
    plot(dets, order, fits, common, HERE / "figures" / "phases.png")
    if a.write:
        for key, mean in sorted(means.items(), key=lambda kv: float(kv[0])):
            runs_here = ", ".join(str(r["run"]) for r in by_field[key])
            write_phases(cfg["_path"], key, {d: mean[d][0] for d in dets},
                         f"phase_check.py: weighted mean of runs {runs_here} (model: {len(cfg['model']['component'])}"
                         f" components), t0 as in [detectors]")
            print(f'written [phases."{key}"] from runs {runs_here}')


if __name__ == "__main__":
    main()
