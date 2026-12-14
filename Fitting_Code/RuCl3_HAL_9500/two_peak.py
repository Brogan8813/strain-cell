"""Two-peak analysis of the high-field line: origin of the two peaks, Ag width, K against M, and bounds.

    python two_peak.py            (or the VS Code Run button; settings below)

Every high-field run (config.toml) is fitted in the time domain with
    Ag:      f_Ag exp(-lambda_Ag t) cos(2 pi nu_Ag t + phi)
    sample:  sum_i f_i exp(-sigma_i^2 t^2 / 2) exp(-lambda t) cos(2 pi nu_i t + phi),   i = 1, 2
i.e. two Gaussian field distributions convolved with ONE shared Lorentzian (lambda: dynamics, or anything that
broadens both peaks alike), amplitudes free (f_2 = 1 - f_Ag - f_1). Detector phases are the stored per-field phases
(same reduction as analyse.py), so chi2 is directly comparable with the 4-Gaussian fit of analyse.py (BIC printed).
Several starts are tried (sharp edge + main hump, main hump + high-field bump, symmetric split); the best chi2 is kept.
Check variant '3c': the same plus a third Gaussian (same shared lambda) for the weak bump near B/B0 - 1 = -0.1 %, which
the two-peak model has to absorb into a tail. Peaks are labelled by field: peak 1 = lower field (more negative shift).

Origin of the two peaks (printed table, figure panels a-c):
  splitting / |mean shift| on the B/B0 - 1 axis (and on the K axis, relative to Ag), expected ~ 0.28 and constant;
  intensity ratio (weaker / stronger), expected ~ 1:2.
  Both constant against B and T -> two domains (twins) or two inequivalent muon sites sampling the same M.
  Splitting growing faster than the mean shift (ratio rising with M) -> an extra phase or extra order.
Ag width against field (panel d): lambda_Ag here and in the 4G fit, in us^-1 and in ppm, next to the sample width.
  An instrument (field-inhomogeneity) width scales with B: in ppm it is constant.
K against M (panels e-f): mean K and the hyperfine field B_hf = (nu_mean - nu_Ag) / gamma (prop. to M if the coupling
  A is fixed) against B at base T and against T at each field. Bulk M along b: set M_CSV (columns B_T, T_K, M_muB);
  without it only the muon side is plotted (no lab M(B) at high field exists yet; see the printed note).
Bounds (printed):
  lambda_dyn: 95 % upper limit on lambda(T) - lambda(base) at each field (10 K, 4 K, 2 K against base).
  m_static: W = sqrt(sigma_mix_rms^2 + lambda^2) (field units); the M-scaled static part at T is s W_base with
  s = K_mean(T) / K_mean(base) (= M(T) / M(base)); dB_excess^2 = W^2 - (s W_base)^2 (95 % upper limit).
  m_static / M <~ dB_excess / |B_hf|  (assumes |A_static| ~ |A_uniform|); with M_CSV also m_static in muB/Ru.
  Against field at base T: rho = W / |B_hf| relative to rho at the highest field gives dB_excess(B) the same way.

Outputs: results/two_peak.csv, figures/two_peak.png, figures/two_peak_fits.png, printed tables, and
figures/T_sets.png: at 9.5 / 9 / 8.5 T every temperature (base, 2, 4, 10 K) overlaid and as a waterfall.
"""
import csv
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

# ------------------------------------------------------------------------------------------------- settings
HERE = Path(__file__).resolve().parent
CONFIG = HERE / "config.toml"
RUNS = None                      # None = every high-field run file (config.toml field_range_T); or a list
WORKERS = 6                      # runs fitted in parallel
VARIANTS = ["2c", "3c"]          # "2c" = Ag + two peaks (the model asked for); "3c" = plus the weak high-field bump
LAMBDA_MIN = -6.0                # shared lambda is a shape nuisance (2 Gaussians x exp vs a flatter-topped line): only
                                 # lambda(T) - lambda(base) is used physically, so it is left free of a 0 bound
LAMBDA_AG_MAX = 2.0              # us^-1, as config.toml: above 7 T Ag is a few % and otherwise eats sample weight
AG_WINDOW_PPM = 120.0            # nu_Ag within this of the expected Ag position (4G fits: -33..+82 ppm from it)
AG_FIX_ABOVE_T = 7.0             # at and above this field Ag is ~1 % of the signal: its position and width are not
                                 # measurable, so nu_Ag = expected position and lambda_Ag = AG_PPM (instrument) are fixed
AG_PPM = 135.0                   # Ag width in ppm of its frequency, from the 3 T (129 ppm) and 6 T (141 ppm) runs
EXPECT_RATIO = 0.28              # expected splitting / |mean shift|
EXPECT_INTENSITY = 0.5           # expected weaker / stronger
BASE_MAX_K = 0.5                 # runs below this are 'base temperature'
M_CSV = None                     # e.g. HERE / "M_b.csv": bulk M along b, columns B_T, T_K, M_muB (muB/Ru)
CL_Z = 1.645                     # one-sided 95 % upper limits
PLOT_RANGE_PCT = (-1.3, 0.3)     # B/B0 - 1 range of two_peak_fits.png and T_sets.png
T_SET_FIELDS = [9.5, 9.0, 8.5]   # fields of T_sets.png (rows, in this order)
WATERFALL_STEP = 0.6             # waterfall offset, in units of the base-T peak height

import matplotlib                                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
from iminuit import Minuit                               # noqa: E402

from hal9500 import GAMMA_MU                             # noqa: E402
from hal9500.config import load_config                   # noqa: E402
from hal9500.fft import spectrum                         # noqa: E402
from hal9500.io import find_run_file, load_run           # noqa: E402
from hal9500.model import dirichlet                      # noqa: E402
from hal9500.pipeline import analyse, on_grid            # noqa: E402
from hal9500.reduce import ag_expected                   # noqa: E402


# ------------------------------------------------------------------------------------------------- model
class SharedLambda:
    """Ag (exp) + n Gaussian peaks sharing one exponential lambda. Parameters:
    A, phi, nu_Ag, lam_Ag, f_Ag, lam, then K_i, sig_i (i = 1..n), f_i (i = 1..n-1); f_n = 1 - f_Ag - sum f_i.
    The counter-rotating image is left out: at high field the pack spans whole RRF periods (see reduce.py)."""

    def __init__(self, n):
        self.n = n
        self.names = ["A", "phi", "nu_Ag", "lam_Ag", "f_Ag", "lam"]
        self.names += [f"{q}{i}" for i in range(1, n + 1) for q in ("K", "sig")]
        self.names += [f"f{i}" for i in range(1, n)]
        self.idx = {k: i for i, k in enumerate(self.names)}

    def unpack(self, p):
        g = {k: p[i] for k, i in self.idx.items()}
        K = np.array([g[f"K{i}"] for i in range(1, self.n + 1)])
        sig = np.array([g[f"sig{i}"] for i in range(1, self.n + 1)])
        f = [g[f"f{i}"] for i in range(1, self.n)]
        f.append(1.0 - g["f_Ag"] - sum(f))
        return g, K, sig, np.array(f)

    def parts(self, p, t, nu_rrf, n_pack, bin_us):
        g, K, sig, f = self.unpack(p)
        amp = g["A"] * np.exp(1j * np.deg2rad(g["phi"]))

        def line(nu, env):
            d = nu - nu_rrf
            return env * dirichlet(d, n_pack, bin_us) * np.exp(2j * np.pi * d * t)

        out = [amp * g["f_Ag"] * line(g["nu_Ag"], np.exp(-g["lam_Ag"] * t))]
        shared = np.exp(-g["lam"] * t)
        for Ki, si, fi in zip(K, sig, f):
            out.append(amp * fi * line(g["nu_Ag"] * (1 + Ki * 1e-6), np.exp(-0.5 * (si * t) ** 2) * shared))
        return out

    def __call__(self, p, t, nu_rrf, n_pack, bin_us):
        return sum(self.parts(p, t, nu_rrf, n_pack, bin_us))


def fit_one(model, data, start, limits, fixed=()):
    t, z, wr, wi = data.t, data.z, 1 / data.s_re ** 2, 1 / data.s_im ** 2

    def chi2(*p):
        m = model(np.asarray(p), t, data.nu_rrf, data.n_pack, data.bin_us)
        d = z - m
        return float(np.sum(d.real ** 2 * wr + d.imag ** 2 * wi))

    m = Minuit(chi2, *[start[k] for k in model.names], name=model.names)
    m.errordef = Minuit.LEAST_SQUARES
    for k, lim in limits.items():
        if k in model.idx:
            m.limits[k] = lim
    for k in fixed:
        m.fixed[k] = True
    m.strategy = 1
    m.migrad(ncall=20000)
    m.hesse()
    npar = len(model.names) - len(fixed)
    limits = {k: v for k, v in limits.items() if k not in fixed}
    return {"values": np.array(m.values), "errors": np.array(m.errors), "cov": np.array(m.covariance),
            "chi2": m.fval, "ndf": 2 * len(t) - npar, "npar": npar, "valid": m.valid, "N": 2 * len(t),
            "at_limit": [k for k, lim in limits.items() if k in model.idx and
                         min(abs(m.values[k] - b) for b in lim if np.isfinite(b)) < 1e-3 * max(1, abs(m.values[k]))]}


def starts(r4, n):
    """Start values from the 4-Gaussian fit of analyse.py."""
    v = r4.values
    K ={c: v[f"K_{c}"] for c in ("s1", "s2", "s3", "s4")}
    sg = {c: v[f"sigma_{c}"] for c in ("s1", "s2", "s3", "s4")}
    fr = {c: v[f"frac_{c}"] for c in ("s1", "s2", "s3", "s4")}
    fAg = max(1.0 - sum(fr.values()), 0.01)
    common = {"A": v["A"], "phi": v["phi"], "nu_Ag": v["nu_ref"], "lam_Ag": min(v["lambda_Ag"], 1.5),
              "f_Ag": fAg, "lam": 0.1}
    wmean = lambda cs: sum(fr[c] * K[c] for c in cs) / sum(fr[c] for c in cs)   # noqa: E731
    out = []
    if n == 2:
        # sharp low-field edge + main hump (the bump goes into the hump's tail)
        out.append(dict(common, K1=wmean(["s1", "s2"]), sig1=2.5, K2=wmean(["s3", "s4"]), sig2=10.0,
                        f1=fr["s1"] + fr["s2"] + 0.1))
        # main hump split in two, lower part about one third
        out.append(dict(common, K1=K["s3"] - 900, sig1=4.0, K2=K["s3"] + 400, sig2=9.0, f1=(1 - fAg) / 3))
        # main line + high-field bump
        out.append(dict(common, K1=wmean(["s1", "s2", "s3"]), sig1=10.0, K2=K["s4"], sig2=sg["s4"],
                        f1=1 - fAg - fr["s4"]))
    else:
        out.append(dict(common, K1=wmean(["s1", "s2"]), sig1=2.5, K2=K["s3"], sig2=sg["s3"], K3=K["s4"],
                        sig3=sg["s4"], f1=fr["s1"] + fr["s2"], f2=fr["s3"]))
        out.append(dict(common, K1=K["s3"] - 900, sig1=4.0, K2=K["s3"] + 400, sig2=9.0, K3=K["s4"], sig3=sg["s4"],
                        f1=(1 - fAg - fr["s4"]) / 3, f2=2 * (1 - fAg - fr["s4"]) / 3))
    return out


def work(num):
    """Fit one run: the standard analysis (4G) and every variant. Returns plain data (picklable)."""
    t0 = time.perf_counter()
    cfg = load_config(CONFIG)
    run = load_run(find_run_file(num, cfg["data"]["dir"], cfg["data"]["pattern"]))
    an = analyse(run, cfg)
    data, r4 = an.data, an.result
    ag0 = ag_expected(cfg, run.B0)
    out = {"run": num, "B0": run.B0, "T": run.T, "phase_source": data.phase_source,
           "g4": {"chi2": r4.chi2, "ndf": r4.ndf, "npar": len(r4.names) - len(r4.fixed),
                  "lam_Ag": r4.get("lambda_Ag"), "f_Ag": r4.get("f_Ag") if "f_Ag" in r4.derived else (np.nan, np.nan),
                  "at_limit": sorted(r4.at_limit)}, "fits": {}}
    fc = cfg["fft"]
    sp = on_grid(spectrum(data.t, data.z, data.nu_rrf, data.B0, fc["apodization"], fc["pad_pow2"], 0.0, data.pack_us),
                 data, cfg)                     # common B/B0 - 1 grid ([fft] grid_step_ppm), as analyse.py
    x = (sp.nu / (GAMMA_MU * run.B0) - 1) * 100
    sel = (x >= PLOT_RANGE_PCT[0]) & (x <= PLOT_RANGE_PCT[1])
    out["spec"] = {"x": x[sel], "data": sp.F[sel]}
    for var in VARIANTS:
        n = 2 if var == "2c" else 3
        model = SharedLambda(n)
        limits = {"A": (0, 1), "nu_Ag": (ag0 * (1 - AG_WINDOW_PPM * 1e-6), ag0 * (1 + AG_WINDOW_PPM * 1e-6)),
                  "lam_Ag": (0, LAMBDA_AG_MAX), "f_Ag": (0, 0.5), "lam": (LAMBDA_MIN, 5.0)}
        limits.update({f"K{i}": (-12000, 2000) for i in range(1, n + 1)})
        limits.update({f"sig{i}": (0, 40) for i in range(1, n + 1)})
        limits.update({f"f{i}": (0, 1) for i in range(1, n)})
        fixed = ()
        if run.B0 >= AG_FIX_ABOVE_T:
            fixed = ("nu_Ag", "lam_Ag")
        best = None
        for st in starts(r4, n):
            if fixed:
                st = dict(st, nu_Ag=ag0, lam_Ag=AG_PPM * 1e-6 * 2 * np.pi * ag0)
            try:
                r = fit_one(model, data, st, limits, fixed)
            except Exception as e:          # a bad start must not kill the run
                print(f"run {num} {var}: start failed ({e})")
                continue
            if best is None or r["chi2"] < best["chi2"]:
                best = r
        best["names"] = model.names
        p = best["values"]
        parts = model.parts(p, data.t, data.nu_rrf, data.n_pack, data.bin_us)
        phi = p[model.idx["phi"]]
        specs = []
        for z in [sum(parts)] + parts:
            s = on_grid(spectrum(data.t, z, data.nu_rrf, data.B0, fc["apodization"], fc["pad_pow2"], phi,
                                 data.pack_us), data, cfg)
            specs.append(s.re[sel])
        best["spec"] = specs
        best["phi"] = phi
        out["fits"][var] = best
    out["spec"]["data_re"] = (out["spec"]["data"] * np.exp(-1j * np.deg2rad(out["fits"][VARIANTS[0]]["phi"]))).real
    out["seconds"] = time.perf_counter() - t0
    return out


# ------------------------------------------------------------------------------------------------- derived
DER = ["x1", "x2", "K1", "K2", "f1", "f2", "split_x", "mean_x", "R_x", "split_K", "mean_K", "R_K", "I",
       "rms", "W", "Bhf_mT", "W_mT", "rho", "lam", "lam_Ag", "lam_Ag_ppm", "x3", "f3"]


def derived_fn(B0, n):
    model = SharedLambda(n)

    def g(p):
        gg, K, sig, f = model.unpack(p)
        order = np.argsort(K)
        K, sig, f = K[order], sig[order], f[order]
        main = slice(0, 2)                       # the two lowest-field peaks; in '3c' peak 3 is the bump
        nuAg = gg["nu_Ag"]
        nu = nuAg * (1 + K * 1e-6)
        x = (nu / (GAMMA_MU * B0) - 1) * 100
        fs = f / f.sum()
        fm = f[main] / f[main].sum()
        mean_x = (fm * x[main]).sum()
        mean_K = (fm * K[main]).sum()
        split_x, split_K = x[1] - x[0], K[1] - K[0]
        num = (fs * nu).sum()
        var = (fs * (sig ** 2 + (2 * np.pi * (nu - num)) ** 2)).sum()   # whole sample line, Gaussian part
        rms = np.sqrt(var)
        W = np.sqrt(var + gg["lam"] ** 2)
        Bhf = (num - nuAg) / GAMMA_MU * 1e3                              # mT
        W_mT = W / (2 * np.pi * GAMMA_MU) * 1e3
        return np.array([x[0], x[1], K[0], K[1], fm[0], fm[1], split_x, mean_x, split_x / abs(mean_x), split_K,
                         mean_K, split_K / abs(mean_K), min(fm) / max(fm), rms, W, Bhf, W_mT, W_mT / abs(Bhf),
                         gg["lam"], gg["lam_Ag"], gg["lam_Ag"] / (2 * np.pi * nuAg) * 1e6,
                         x[2] if n > 2 else np.nan, fs[2] if n > 2 else np.nan])
    return g


def propagate(g, p, cov):
    v = g(p)
    J = np.zeros((len(v), len(p)))
    for i in range(len(p)):
        h = np.sqrt(cov[i, i]) * 1e-3 if cov[i, i] > 0 else 0.0
        if h == 0:
            continue
        up, dn = p.copy(), p.copy()
        up[i] += h
        dn[i] -= h
        J[:, i] = (g(up) - g(dn)) / (2 * h)
    e = np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", J, cov, J), 0.0))
    return dict(zip(DER, zip(v, e)))


def summarise(res):
    rows = []
    for r in res:
        for var, f in r["fits"].items():
            n = 2 if var == "2c" else 3
            d = propagate(derived_fn(r["B0"], n), f["values"], f["cov"])
            bic = f["chi2"] + f["npar"] * np.log(f["N"])
            bic4 = r["g4"]["chi2"] + r["g4"]["npar"] * np.log(f["N"])
            rows.append(dict(run=r["run"], B0=r["B0"], T=r["T"], variant=var, chi2=f["chi2"], ndf=f["ndf"],
                             dBIC_vs_4G=bic - bic4, valid=f["valid"], at_limit=" ".join(f["at_limit"]), d=d,
                             g4=r["g4"]))
    return rows


def write_csv(rows, path):
    path.parent.mkdir(exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["run", "B0_T", "T_K", "variant", "chi2", "ndf", "dBIC_vs_4G", "valid", "at_limit"]
                   + [c for k in DER for c in (k, k + "_err")])
        for r in rows:
            w.writerow([r["run"], r["B0"], r["T"], r["variant"], f"{r['chi2']:.2f}", r["ndf"],
                        f"{r['dBIC_vs_4G']:.1f}", r["valid"], r["at_limit"]]
                       + [f"{x:.6g}" for k in DER for x in r["d"][k]])


# ------------------------------------------------------------------------------------------------- tables
def fmt(ve, d=3):
    v, e = ve
    return f"{v:+.{d}f}({e:.{d}f})" if np.isfinite(v) else "-"


def tables(rows):
    print("\nTwo-peak fits (peak 1 = lower field). x = B/B0 - 1 [%]; K relative to Ag [ppm]; f of the two peaks;"
          " I = weaker/stronger; R = splitting/|mean|")
    print(f"{'run':>5} {'B0':>4} {'T':>6} {'var':>3} {'chi2/ndf':>8} {'dBIC4G':>7} {'x1':>15} {'x2':>15} "
          f"{'R_x':>14} {'R_K':>14} {'I':>13} {'sig/lam':>24} {'lam_Ag':>13}  limits")
    for r in sorted(rows, key=lambda r: (r["variant"], -r["B0"], r["T"])):
        d = r["d"]
        print(f"{r['run']:>5} {r['B0']:>4g} {r['T']:>6.3f} {r['variant']:>3} {r['chi2'] / r['ndf']:>8.4f} "
              f"{r['dBIC_vs_4G']:>+7.1f} {fmt(d['x1']):>15} {fmt(d['x2']):>15} {fmt(d['R_x']):>14} "
              f"{fmt(d['R_K']):>14} {fmt(d['I']):>13} "
              f"{d['rms'][0]:6.2f} / {d['lam'][0]:+.2f}({d['lam'][1]:.2f}) {fmt(d['lam_Ag'], 2):>13}  "
              f"{r['at_limit'] or ''}{'' if r['valid'] else ' NOT VALID'}")


def m_of(B, T):
    """Bulk M (muB/Ru) from M_CSV, nearest T, linear in B; None if not available."""
    if M_CSV is None or not Path(M_CSV).exists():
        return None
    a = np.genfromtxt(M_CSV, delimiter=",", names=True)
    Ts = np.unique(a["T_K"])
    Tn = Ts[np.argmin(abs(Ts - T))]
    s = a[a["T_K"] == Tn]
    o = np.argsort(s["B_T"])
    return float(np.interp(B, s["B_T"][o], s["B_T"][o] * 0 + s["M_muB"][o]))


def ul(v, e):
    return max(v, 0.0) + CL_Z * e


def bounds(rows, var):
    R = [r for r in rows if r["variant"] == var]
    print(f"\nBounds ({var}; one-sided 95 % upper limits)")
    print("  lambda_dyn = lambda(T) - lambda(base), shared Lorentzian of both peaks [us^-1]:")
    out = []
    for B in sorted({r["B0"] for r in R}, reverse=True):
        at = sorted([r for r in R if r["B0"] == B], key=lambda r: r["T"])
        base = [r for r in at if r["T"] < BASE_MAX_K]
        if not base or len(at) < 2:
            continue
        b = base[0]
        for r in at:
            if r is b:
                continue
            dl = r["d"]["lam"][0] - b["d"]["lam"][0]
            el = np.hypot(r["d"]["lam"][1], b["d"]["lam"][1])
            s = r["d"]["mean_K"][0] / b["d"]["mean_K"][0]
            es = abs(s) * np.hypot(r["d"]["mean_K"][1] / r["d"]["mean_K"][0], b["d"]["mean_K"][1] / b["d"]["mean_K"][0])
            Wt, eWt = r["d"]["W_mT"]
            Wb, eWb = b["d"]["W_mT"]
            D = Wt ** 2 - (s * Wb) ** 2
            eD = np.sqrt((2 * Wt * eWt) ** 2 + (2 * s ** 2 * Wb * eWb) ** 2 + (2 * s * Wb ** 2 * es) ** 2)
            dB_up = np.sqrt(ul(D, eD))
            Bhf = abs(r["d"]["Bhf_mT"][0])
            frac_up = dB_up / Bhf
            M = m_of(B, r["T"])
            extra = f"  m_static < {frac_up * M:.4f} muB/Ru" if M else ""
            print(f"    {B:4g} T  {r['T']:6.2f} K vs {b['T']:.3f} K (runs {r['run']}/{b['run']}): "
                  f"dlambda = {dl:+.3f} +- {el:.3f}  -> lambda_dyn < {ul(dl, el):.3f} us^-1 "
                  f"(< {ul(dl, el) / (2 * np.pi * GAMMA_MU) * 1e3:.3f} mT)   s = M(T)/M(base) = {s:.4f}({es:.4f})   "
                  f"dB_excess = sqrt({D:+.4f} +- {eD:.4f}) < {dB_up:.3f} mT  -> m_static/M < {frac_up:.4f}{extra}")
            out.append(dict(B0=B, T=r["T"], dl=dl, el=el, lam_ul=ul(dl, el), s=s, es=es, dB_up=dB_up, frac_up=frac_up))
    base = sorted([r for r in R if r["T"] < BASE_MAX_K and r["B0"] >= 7], key=lambda r: r["B0"])
    if base:
        ref = base[-1]
        rho0, erho0 = ref["d"]["rho"]
        print(f"  against field at base T, static width relative to the M-scaled width of {ref['B0']:g} T "
              f"(rho = W/|B_hf| = {rho0:.4f}):")
        for r in base:
            rho, erho = r["d"]["rho"]
            Bhf = abs(r["d"]["Bhf_mT"][0])
            D = rho ** 2 - rho0 ** 2
            eD = np.hypot(2 * rho * erho, 2 * rho0 * erho0) if r is not ref else 2 * rho * erho
            print(f"    {r['B0']:4g} T  rho = {rho:.4f}({erho:.4f})  W = {r['d']['W_mT'][0]:.3f} mT  "
                  f"B_hf = {r['d']['Bhf_mT'][0]:+.2f} mT  dB_excess = {np.sqrt(max(D, 0)) * Bhf:.3f} mT "
                  f"(< {np.sqrt(ul(D, eD)) * Bhf:.3f})  m_static/M < {np.sqrt(ul(D, eD)):.4f}")
    if m_of(9.0, 0.1) is None:
        print("  (no M_CSV: m_static given as a fraction of the uniform moment M. Lab M data along b exist only at"
              " 0.1 T; supply M(B,T) along b to convert to muB/Ru and to fit A = B_hf / M.)")
    return out


# ------------------------------------------------------------------------------------------------- figures
def T_colour(T):
    return plt.get_cmap("viridis")(np.clip(np.log10(max(T, 0.1) / 0.1) / np.log10(100), 0, 0.95))


def eb(ax, x, ve, **kw):
    v, e = zip(*ve)
    ax.errorbar(x, v, e, capsize=2, **kw)


def plot_summary(rows, res, path, var="3c"):
    other = "2c" if var == "3c" else "3c"
    R = [r for r in rows if r["variant"] == var]
    R3 = {r["run"]: r for r in rows if r["variant"] == other}
    fig, ax = plt.subplots(3, 3, figsize=(17, 13))
    ax = ax.ravel()
    tkey = lambda T: 0.15 if T < BASE_MAX_K else round(T, 1)   # noqa: E731  (base runs 0.14-0.16 K: one series)
    Ts = sorted({tkey(r["T"]) for r in R})
    for Tk in Ts:
        S = sorted([r for r in R if tkey(r["T"]) == Tk], key=lambda r: r["B0"])
        B = [r["B0"] for r in S]
        c = T_colour(Tk)
        kw = dict(color=c, marker="o", ms=5, lw=1, label="base" if Tk < BASE_MAX_K else f"{Tk:g} K")
        eb(ax[0], B, [r["d"]["x1"] for r in S], **kw)
        eb(ax[0], B, [r["d"]["x2"] for r in S], **dict(kw, marker="s", label=None))
        eb(ax[0], B, [r["d"]["mean_x"] for r in S], **dict(kw, marker="", ls=":", label=None))
        eb(ax[1], B, [r["d"]["R_x"] for r in S], **kw)
        eb(ax[1], B, [r["d"]["R_K"] for r in S], **dict(kw, marker="^", ls="--", label=None, mfc="none"))
        if S[0]["run"] in R3:
            eb(ax[1], [b + 0.05 for b in B], [R3[r["run"]]["d"]["R_x"] for r in S],
               **dict(kw, marker="D", ls="", label=None, mfc="none", alpha=0.6))
        eb(ax[2], B, [r["d"]["I"] for r in S], **kw)
        if S[0]["run"] in R3:
            eb(ax[2], [b + 0.05 for b in B], [R3[r["run"]]["d"]["I"] for r in S],
               **dict(kw, marker="D", ls="", label=None, mfc="none", alpha=0.6))
        eb(ax[3], B, [r["d"]["lam_Ag_ppm"] for r in S], **kw)
        ax[3].plot(B, [r["d"]["rms"][0] / (2 * np.pi * GAMMA_MU * r["B0"]) * 1e6 / 10 for r in S], color=c,
                   ls="--", lw=1)
        eb(ax[4], B, [r["d"]["mean_K"] for r in S], **kw)
        eb(ax[5], B, [r["d"]["Bhf_mT"] for r in S], **kw)
        eb(ax[8], B, [r["d"]["rho"] for r in S], **kw)
        for k, m in (("rms", "o"), ("lam", "x")):
            v = [r["d"][k] for r in S]
            eb(ax[7], B, v, **dict(kw, marker=m, label=f"{Tk:g} K" if k == "rms" else None,
                                   ls="-" if k == "rms" else ":"))
    # 4G Ag width (from analyse's fit)
    for r in res:
        v, e = r["g4"]["lam_Ag"]
        ax[3].plot(r["B0"], v / (2 * np.pi * GAMMA_MU * r["B0"]) * 1e6, "k+", ms=9,
                   label="4G fit (bound 2 us^-1)" if r is res[0] else None)
    ax[1].axhline(EXPECT_RATIO, color="k", lw=0.8, ls="--")
    ax[2].axhline(EXPECT_INTENSITY, color="k", lw=0.8, ls="--")
    # vs T at each field (panel 6)
    for B in sorted({r["B0"] for r in R}, reverse=True):
        S = sorted([r for r in R if r["B0"] == B], key=lambda r: r["T"])
        if len(S) < 2:
            continue
        b = S[0]
        T = [r["T"] for r in S]
        y = [(r["d"]["mean_K"][0] / b["d"]["mean_K"][0],
              abs(r["d"]["mean_K"][0] / b["d"]["mean_K"][0]) *
              np.hypot(r["d"]["mean_K"][1] / r["d"]["mean_K"][0], b["d"]["mean_K"][1] / b["d"]["mean_K"][0]))
             for r in S]
        eb(ax[6], T, y, marker="o", ms=5, lw=1, label=f"{B:g} T  K/K(base)")
        y2 = [(r["d"]["split_K"][0] / b["d"]["split_K"][0],
               abs(r["d"]["split_K"][0] / b["d"]["split_K"][0]) *
               np.hypot(r["d"]["split_K"][1] / r["d"]["split_K"][0], b["d"]["split_K"][1] / b["d"]["split_K"][0]))
              for r in S]
        eb(ax[6], [t * 1.06 for t in T], y2, marker="s", ms=4, lw=0.8, ls="--", mfc="none",
           label=f"{B:g} T  split/split(base)")
    ax[6].set_xscale("log")
    ax[6].axhline(1, color="k", lw=0.6)
    titles = ["(a) peak positions (o peak 1, s peak 2, : mean)", "(b) splitting / |mean shift|  (o on B/B0-1, "
              f"^ on K; D = {other} fit)", f"(c) intensity weaker/stronger of the two main peaks (D = {other} fit)",
              "(d) Ag width lambda_Ag (ppm of B); dashed: sample rms / 10", "(e) mean K of the two peaks (vs Ag)",
              "(f) hyperfine field B_hf = (nu_mean - nu_Ag)/gamma  (prop. to M)",
              "(g) against T: mean K and splitting, relative to base", "(h) sample width: o Gaussian rms, x shared lambda",
              "(i) rho = W / |B_hf| (constant if the static width scales with M)"]
    ylab = ["B/B0 - 1 (%)", "ratio", "I", "ppm", "K (ppm)", "B_hf (mT)", "relative to base", "us^-1", "rho"]
    for a, tt, yl in zip(ax, titles, ylab):
        a.set_title(tt, fontsize=9.5, loc="left")
        a.set_ylabel(yl)
        a.set_xlabel("T (K)" if a is ax[6] else "B0 (T)")
        a.grid(alpha=0.3)
    ax[0].legend(fontsize=8, title="T", title_fontsize=8)
    ax[3].legend(fontsize=8)
    ax[6].legend(fontsize=7)
    if M_CSV and Path(M_CSV).exists():
        tw = ax[5].twinx()
        Bs = np.linspace(3, 10, 50)
        tw.plot(Bs, [m_of(b, 0.1) for b in Bs], "k-", lw=1, label="bulk M (M_CSV)")
        tw.set_ylabel("M (muB/Ru)")
    what = {"2c": "Ag + 2 Gaussians x shared exp", "3c": "Ag + 2 Gaussians + weak bump, x shared exp"}[var]
    fig.suptitle(f"alpha-RuCl3 HAL-9500: two-peak time-domain fits ({what}, '{var}')", y=0.995)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_fits(res, path):
    res = sorted(res, key=lambda r: (-r["B0"], r["T"]))
    n = len(res)
    nc = 3
    nr = int(np.ceil(n / nc))
    fig, ax = plt.subplots(nr, nc, figsize=(18, 3.1 * nr), squeeze=False)
    for a, r in zip(ax.ravel(), res):
        x = r["spec"]["x"]
        a.plot(x, r["spec"]["data_re"], color="0.6", lw=0.8, label="data")
        for var, col in (("2c", "C3"), ("3c", "C0")):
            if var not in r["fits"]:
                continue
            f = r["fits"][var]
            a.plot(x, f["spec"][0], color=col, lw=1.2, label=f"{var}  chi2/ndf {f['chi2'] / f['ndf']:.4f}")
            if var == "2c":
                for s, ls in zip(f["spec"][1:], (":", "--", "-.")):
                    a.plot(x, s, color=col, lw=0.8, ls=ls)
        a.set_title(f"{r['run']}  {r['B0']:g} T  {r['T']:.2f} K   (2c: Ag dotted, peak 1 dashed, peak 2 dash-dot)",
                    fontsize=9, loc="left")
        a.legend(fontsize=7, loc="upper left")
        a.axvline(0, color="k", lw=0.5)
        a.grid(alpha=0.3)
    for a in ax.ravel()[n:]:
        a.axis("off")
    for a in ax[-1]:
        a.set_xlabel("B/B0 - 1 (%)")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_T_sets(res, path, fields=T_SET_FIELDS):
    """Per field (rows, highest first): every temperature overlaid (left) and as a waterfall (right, coldest at the
    bottom, offset WATERFALL_STEP x the base-T peak height). Data (Re FFT, phase corrected) solid, 2c fit thin."""
    fields = [B for B in fields if sum(abs(r["B0"] - B) < 0.05 for r in res) > 1]
    if not fields:
        return
    fig, ax = plt.subplots(len(fields), 2, figsize=(16, 4.2 * len(fields)), squeeze=False)
    for row, B in zip(ax, fields):
        S = sorted([r for r in res if abs(r["B0"] - B) < 0.05], key=lambda r: r["T"])
        step = WATERFALL_STEP * np.max(S[0]["spec"]["data_re"])
        for k, r in enumerate(S):
            c = T_colour(r["T"])
            x, y = r["spec"]["x"], r["spec"]["data_re"]
            fit = r["fits"]["2c"]["spec"][0] if "2c" in r["fits"] else None
            lab = f"{r['run']}  {r['T']:.2f} K"
            row[0].plot(x, y, color=c, lw=1.1, label=lab)
            row[1].plot(x, y + k * step, color=c, lw=1.1, label=lab)
            if fit is not None:
                row[1].plot(x, fit + k * step, color="k", lw=0.6, ls="--")
            row[1].text(PLOT_RANGE_PCT[0] + 0.02, k * step + 0.15 * step, f"{r['T']:.2f} K", color=c, fontsize=9)
        for a, tt in zip(row, ("overlaid", f"waterfall (offset {WATERFALL_STEP:g} x base peak; 2c fit dashed)")):
            a.set_title(f"{B:g} T: {tt}", loc="left", fontsize=10)
            a.axvline(0, color="k", lw=0.5)
            a.grid(alpha=0.3)
            a.set_xlim(*PLOT_RANGE_PCT)
            a.set_ylabel("Re FFT, phase corrected")
        row[0].legend(fontsize=8, loc="upper left")
    for a in ax[-1]:
        a.set_xlabel("B/B0 - 1 (%),  B0 = header field")
    fig.suptitle("alpha-RuCl3 HAL-9500: temperature sets at 9.5 / 9 / 8.5 T (raw asymmetry units, nothing normalised)",
                 y=0.998)
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------- main
def run_list():
    cfg = load_config(CONFIG)
    if RUNS is not None:
        return list(RUNS)
    from analyse import run_numbers
    lo, hi = cfg["data"]["field_range_T"]
    out = []
    for num in run_numbers(cfg):
        run = load_run(find_run_file(num, cfg["data"]["dir"], cfg["data"]["pattern"]))
        if lo <= run.B0 <= hi:
            out.append(num)
    return out


def main():
    t0 = time.time()
    runs = run_list()
    print(f"runs: {runs}")
    with ProcessPoolExecutor(WORKERS) as ex:
        res = list(ex.map(work, runs))
    for r in res:
        print(f"run {r['run']}: {r['B0']:g} T {r['T']:.3f} K  phases {r['phase_source']}  ({r['seconds']:.0f} s)")
    rows = summarise(res)
    write_csv(rows, HERE / "results" / "two_peak.csv")
    tables(rows)
    for var in VARIANTS:
        bounds(rows, var)
    plot_summary(rows, res, HERE / "figures" / "two_peak.png", "3c")
    plot_summary(rows, res, HERE / "figures" / "two_peak_2c.png", "2c")
    plot_fits(res, HERE / "figures" / "two_peak_fits.png")
    plot_T_sets(res, HERE / "figures" / "T_sets.png")
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
