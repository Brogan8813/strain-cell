"""musrfit cross-check of one run: write an equivalent .msr, then compare musrfit's result with ours.

    python make_msr.py RUN [--out file.msr] [--packing 1] [--chi2]     write <plots>/RUN_crosscheck.msr
    python make_msr.py RUN --compare fitted.msr                         side-by-side comparison

The .msr is a single-histogram fit (fittype 0) of the raw counts of F1..F8 with the SAME choices as here:
per-counter t0 and fit window, background from the same pre-t0 bin range ('background' lines), the same
lines, shapes and parameterisation: field_Ag in G, K in ppm via FUNCTIONS, fractions with the 'rest'
line = 1 - sum, one phase per counter shared by all lines. Start values are our fit result.
What differs on purpose: musrfit fits counts in the lab frame (N0 free per counter, Poisson likelihood,
no RRF and no packing), so agreement checks the RRF reduction and the chi2 approximation here.

Run musrfit from the folder holding the .root file (or add it as <data_path> in musrfit_startup.xml):
    musrfit -c RUN_crosscheck.msr          (-c: chisq/maxLH only, to check the start)
    musrfit RUN_crosscheck.msr             (fit; result written back into the .msr)
    musrview RUN_crosscheck.msr            (look at it)
then: python make_msr.py RUN --compare RUN_crosscheck.msr
"""
import argparse
import re
from pathlib import Path

import numpy as np

from hal9500 import GAMMA_MU
from hal9500.config import load_config
from hal9500.pipeline import analyse
from hal9500.plots import fmt_ve
from hal9500.reduce import detector_t0

G_PER_T = 1e4


def build_msr(an, cfg, packing=1, max_lh=True):
    d, r, m = an.data, an.result, an.model
    dc = cfg["detectors"]
    run = an.run
    stem = Path(run.path).stem
    pars = []                                    # (name, value, step, lo, hi)

    def add(name, value, step, lo=None, hi=None):
        pars.append((name, value, step, lo, hi))
        return len(pars)

    # per-counter: asymmetry, N0 (counts per packed bin), phase
    det_par = {}
    for ds in d.dets:
        det = run.det(ds.name)
        a = add(f"Asym_{ds.name}", r.values["A"], 0.01, 0, 0.5)
        n = add(f"N0_{ds.name}", ds.n0 * packing, 0.01 * ds.n0 * packing)
        ph = add(f"Ph_{ds.name}", (ds.phase_deg + r.values["phi"] + 180) % 360 - 180, 1.0)
        det_par[ds.name] = (a, n, ph, det)
    # shared physics
    p_field = add(f"field_{m.ref}", r.derived[f"B_{m.ref}"][0] * G_PER_T, max(r.derived[f"B_{m.ref}"][1] * G_PER_T, 0.01))
    comp_par = {}
    for c in m.comp_names():
        e = {}
        if c != m.ref:
            e["K"] = add(f"K_{c}", r.values[f"K_{c}"], max(r.errors[f"K_{c}"], 1.0))
        rn = m.rate_name(c)
        e["rate"] = add(rn, r.values[rn], max(r.errors[rn], 1e-3))
        if c != m.rest:
            e["frac"] = add(f"frac_{c}", r.values[f"frac_{c}"], max(r.errors[f"frac_{c}"], 1e-3), 0, 1)
        if f"dphi_{c}" not in r.fixed:
            e["dphi"] = add(f"dphi_{c}", r.values[f"dphi_{c}"], max(r.errors[f"dphi_{c}"], 0.1))
        comp_par[c] = e

    # functions: amplitude, frequency (and phase) per line
    funs, theory = [], []

    def fun(expr):
        funs.append(expr)
        return len(funs)

    rest_expr = "(1.0 - " + " - ".join(f"par{comp_par[c]['frac']}" for c in m.comp_names() if c != m.rest) + ")" \
        if len(m.comp_names()) > 1 else "1.0"
    for i, c in enumerate(m.comp_names()):
        e = comp_par[c]
        f_amp = fun(f"{rest_expr} * map1" if c == m.rest else f"par{e['frac']} * map1")
        f_freq = fun(f"gamma_mu * par{p_field}" if c == m.ref else
                     f"gamma_mu * par{p_field} * (1.0 + par{e['K']} * 0.000001)")
        phase = f"fun{fun(f'map2 + par{e['dphi']}')}" if "dphi" in e else "map2"
        shape = "simpleGss" if m.shape(c) == "gauss" else "simplExpo"
        if i:
            theory.append("+")
        theory += [f"asymmetry   fun{f_amp}", f"{shape:11s} {e['rate']}          (rate)",
                   f"TFieldCos   {phase}  fun{f_freq}       (phase frequency)"]

    t_start, t_end = dc["fit_start_ns"] * 1e-3, dc["fit_end_ns"] * 1e-3
    L = [f"{run.title}  [cross-check of hal9500 fit, run {run.run}]", "",
         "#" * 70, "FITPARAMETER", "#       No Name        Value       Step        Pos_Error  Boundaries"]
    for k, (name, v, step, lo, hi) in enumerate(pars, 1):
        b = f"  {lo:<11g} {hi:<11g}" if lo is not None else ""
        L.append(f"{k:9d} {name:12s} {v:<14.10g} {step:<11.4g} none{b}")
    L += ["", "#" * 70, "THEORY"] + theory + ["", "#" * 70, "FUNCTIONS"] + [f"fun{k} = {f}" for k, f in enumerate(funs, 1)]
    L += ["", "#" * 70, "GLOBAL", "fittype         0         (single histogram fit)",
          f"fit             {t_start:.4f}   {t_end:.4f}", f"packing         {packing}", "", "#" * 70]
    for name, (a, n, ph, det) in det_par.items():
        ds = next(x for x in d.dets if x.name == name)
        t0 = detector_t0(det, dc)
        bkg_end = int(np.floor(t0)) - int(dc["bkg_gap_bins"]) - 1
        L += [f"#{name}", f"RUN {stem} PIE3 PSI MUSR-ROOT   (name beamline institute data-file-format)",
              "map  " + "  ".join(f"{x:4d}" for x in [a, ph] + [0] * 8), f"norm            {n}",
              f"background      {int(dc['bkg_first_bin'])}   {bkg_end}", f"forward         {det.histo}",
              f"data            {int(np.ceil(t0 + dc['fit_start_ns'] / run.bin_ns))}   {det.lgb}",
              f"t0              {t0:.1f}", "#" + "-" * 69]
    L += ["", "#" * 70, "COMMANDS", "SCALE_N0_BKG FALSE"] + (["MAX_LIKELIHOOD"] if max_lh else []) + \
         ["STRATEGY 1", "MINIMIZE", "HESSE", "SAVE", "", "#" * 70, "FOURIER", "units            Tesla",
          "fourier_power    16", "apodization      MEDIUM", "plot             REAL_AND_IMAG",
          f"range            {r.derived[f'B_{m.ref}'][0] - 0.06:.4f}   {r.derived[f'B_{m.ref}'][0] + 0.06:.4f}",
          "", "#" * 70, "PLOT 0   (single histo plot)", "lifetimecorrection",
          "runs     " + " ".join(str(k) for k in range(1, len(det_par) + 1)), f"range    {t_start}   0.3",
          "view_packing   4", ""]
    return "\n".join(L)


def read_msr_params(path):
    """{name: (value, error)} from a fitted .msr FITPARAMETER block (error = step, or MINOS +-)."""
    out, on = {}, False
    for ln in Path(path).read_text(encoding="latin-1").splitlines():
        if ln.startswith("FITPARAMETER"):
            on = True
            continue
        if on and re.match(r"^[A-Z]", ln):
            break
        f = ln.split()
        if on and len(f) >= 4 and f[0].isdigit():
            v, step = float(f[2]), abs(float(f[3]))
            if len(f) >= 5 and f[4] != "none":
                try:
                    step = 0.5 * (abs(float(f[3])) + abs(float(f[4])))
                except ValueError:
                    pass
            out[f[1]] = (v, step)
    return out


def compare(an, msr_path):
    r, m = an.result, an.model
    mp = read_msr_params(msr_path)
    ours = {f"field_{m.ref}": (r.derived[f"B_{m.ref}"][0] * G_PER_T, r.derived[f"B_{m.ref}"][1] * G_PER_T)}
    for c in m.comp_names():
        if c != m.ref:
            ours[f"K_{c}"] = (r.values[f"K_{c}"], r.errors[f"K_{c}"])
        rn = m.rate_name(c)
        ours[rn] = (r.values[rn], r.errors[rn])
        if c != m.rest:
            ours[f"frac_{c}"] = (r.values[f"frac_{c}"], r.errors[f"frac_{c}"])
        if f"dphi_{c}" not in r.fixed:
            ours[f"dphi_{c}"] = (r.values[f"dphi_{c}"], r.errors[f"dphi_{c}"])
    print(f"{'parameter':14s} {'hal9500 (RRF, chi2)':>24s} {'musrfit':>24s} {'diff/sigma':>10s}")
    for n, (v, e) in ours.items():
        if n not in mp:
            print(f"{n:14s} {fmt_ve(v, e):>24s} {'(missing)':>24s}")
            continue
        mv, me = mp[n]
        s = np.hypot(e, me)
        print(f"{n:14s} {fmt_ve(v, e):>24s} {fmt_ve(mv, me):>24s} {(v - mv) / s if s else np.nan:10.2f}")
    print(f"\nfield_{m.ref}: musrfit gamma_mu = 0.0135538817 MHz/G vs {GAMMA_MU * 1e-4:.10f} here: 6e-8, negligible.")
    print("The two fits use the same data, so differences of several sigma are significant, not statistical:\n"
          "look at t0, fit window, background and the per-counter phases first.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("--out", default=None)
    ap.add_argument("--packing", type=int, default=1)
    ap.add_argument("--chi2", action="store_true", help="chi2 instead of MAX_LIKELIHOOD")
    ap.add_argument("--compare", default=None)
    ap.add_argument("--config", default=None)
    ap.add_argument("--data-dir", default=None)
    a = ap.parse_args()
    cfg = load_config(a.config)
    an = analyse(a.run, cfg, data_dir=a.data_dir)
    if a.compare:
        compare(an, a.compare)
        return
    out = a.out or str(Path(cfg["data"]["plots"]) / f"{an.data.run}_crosscheck.msr")
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    Path(out).write_text(build_msr(an, cfg, a.packing, not a.chi2), encoding="latin-1")
    print(f"wrote {out}\nrun musrfit from {Path(an.run.path).parent} (see this script's help), then:\n"
          f"  python make_msr.py {a.run} --compare {out}")


if __name__ == "__main__":
    main()
