"""Global time-domain fit of one run, all detectors at once: the Ag line (component 0) plus sample / background
lines, each  exp(-lam_j t) cos(2 pi f_j t + phase),  f_j and lam_j shared by all detectors.

PHASE, how amplitudes and phases are shared between detectors:
  "line"    (default) one amplitude and phase per detector, shared by all lines, times a relative amplitude r_j and
            a phase offset psi_j per line, the same in every detector (r_Ag = 1, psi_Ag = 0). On the KYbSe2 runs this
            has the lowest BIC everywhere (half the parameters of "free"); the sample lines sit 20-50 deg from Ag.
  "common"  as "line" with psi_j = 0: one phase for all lines, as assumed in the CePdAl, KV3Sb5 and WiMDA analyses.
            Rejected by the KYbSe2 data (BIC +1600 at 2.75 T) and it shifts K by up to 0.5%.
  "free"    amplitude and phase of every line free in every detector (the old plot_musr.py model).
Every detector also has a constant and an exp((t - t_end)/tau) term (absorbing small N0 / background errors).
Nonlinear parameters (f, lam, r, psi) by scipy least_squares; the per-detector linear coefficients are solved
exactly at every step (variable projection). Errors from the Jacobian, scaled by max(1, chi2/ndf).
Fractions: r_j / sum r (shared models, with errors) or summed per-detector amplitudes ("free", no errors)."""
import json
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
from scipy.optimize import least_squares

from . import AG_ZONE, GAMMA_G, TAU_MU, by_field
from .spectra import ft

LAM_MIN, LAM_MAX = 0.5, 300.0    # 1/us, bounds on the rates of the non-Ag lines
MIN_FRAC = 0.02                  # a fit whose weakest line has < 2% of the signal is rejected (line not resolved)
F_BOUNDS = (0.995, 1.10)         # non-Ag line fields allowed between these x B0
PSI_MAX = 90.0                   # deg: a sample line further than this from the Ag phase has a negative amplitude
PSI_SPREAD = 90.0                # deg: sample lines whose phases differ by more are one asymmetric line fitted as two
FIX_LAM_MAX = 10.0               # 1/us: background slower than this in every run of a field is fixed with Ag (FIX_AG);
                                 # broader background (Ag holder in the sample's stray field) stays free
VERSION = "hal-1"                # part of the cache key: bump to refit after changing the model


class Problem:
    """One run on the fit grid: data Y and weights W = 1/sigma, (detectors, points); nuisance columns."""

    def __init__(self, t, data):
        self.t = np.asarray(t, float)
        self.dets = sorted(data)
        self.Y = np.array([data[d][0] for d in self.dets])
        self.W = 1.0 / np.array([data[d][1] for d in self.dets])
        self.YW = self.Y * self.W
        self.nuis = np.column_stack([np.ones_like(self.t), np.exp((self.t - self.t[-1]) / TAU_MU)])

    def solve(self, X):
        """Weighted linear least squares of every detector on the columns X (points, k):
        weighted residuals (detectors * points,), coefficients (detectors, k)."""
        Xw = X[None, :, :] * self.W[:, :, None]
        XwT = Xw.transpose(0, 2, 1)
        try:
            c = np.linalg.solve(XwT @ Xw, XwT @ self.YW[:, :, None])[:, :, 0]
        except np.linalg.LinAlgError:
            c = np.array([np.linalg.lstsq(a, b, rcond=None)[0] for a, b in zip(Xw, self.YW)])
        return (self.YW - (Xw @ c[:, :, None])[:, :, 0]).ravel(), c


def osc_columns(t, f, lam):
    """(points, 2n): exp(-lam_j t) cos(2 pi f_j t), exp(-lam_j t) sin(2 pi f_j t) for every component."""
    E, P = np.exp(-np.outer(t, lam)), 2 * np.pi * np.outer(t, f)
    X = np.empty((len(t), 2 * len(f)))
    X[:, 0::2], X[:, 1::2] = E * np.cos(P), E * np.sin(P)
    return X


def shared_columns(t, f, lam, r, psi):
    """(points, 2): sum_j r_j exp(-lam_j t) cos(2 pi f_j t + psi_j), and the same with sin."""
    E, P = np.exp(-np.outer(t, lam)) * r, 2 * np.pi * np.outer(t, f) + psi
    return np.column_stack([(E * np.cos(P)).sum(1), (E * np.sin(P)).sum(1)])


def relative_start(prob, theta):
    """Starting r_j, psi_j: amplitude ratio to Ag from a free linear solve at fixed f, lam (|z_Ag|^2-weighted)."""
    n = len(theta) // 2
    _, c = prob.solve(np.column_stack([osc_columns(prob.t, theta[:n], theta[n:]), prob.nuis]))
    z = c[:, 0:2 * n:2] - 1j * c[:, 1:2 * n:2]
    w = np.abs(z[:, 0]) ** 2
    rho = (w[:, None] * z[:, 1:] / z[:, [0]]).sum(0) / w.sum()
    return np.abs(rho), np.angle(rho)


def roles(fit):
    """'Ag' (component 0), 'bkg' (any other component within AG_ZONE * B0 of Ag: holder / stray-field background,
    whatever its width) or 'line k' (sample lines, numbered by field)."""
    out, k = [], 0
    for i, B in enumerate(fit["B"]):
        if i == 0:
            out.append("Ag")
        elif abs(B - fit["B"][0]) < AG_ZONE * fit["B0"]:
            out.append("bkg")
        else:
            k += 1
            out.append(f"line {k}")
    return out


def problems(fit_):
    """Why a fitted model is not acceptable as physics (empty list: acceptable). Short code before the colon.
    The flexible shared-phase model can lower chi2 by adding components that only reshape a line: a component with
    a negative amplitude (phase > PSI_MAX from Ag) or two components with opposite phases (one skewed line fitted as
    two). Such components are not populations of muons, so models containing them are not used."""
    out = [] if fit_["ok"] else ["unresolved (a component < 2% of the signal, at a bound, or undetermined)"]
    ps = {r: float(np.degrees(np.angle(np.exp(1j * p)))) for r, p in zip(fit_["role"], fit_["psi"]) if r.startswith("line")}
    neg = [f"{r} {p:+.0f} deg" for r, p in ps.items() if abs(p) > PSI_MAX]
    if neg:
        out.append("negative amplitude: " + ", ".join(neg))
    if len(ps) > 1 and max(ps.values()) - min(ps.values()) > PSI_SPREAD:
        out.append(f"opposite phases: lines differ by {max(ps.values()) - min(ps.values()):.0f} deg")
    return out


def structure(fit_):
    """Component types in field order, e.g. ('Ag', 'bkg', 'line', 'line')."""
    return tuple("line" if r.startswith("line") else r for r in fit_["role"])


def structure_text(s):
    nb, nl = s.count("bkg"), s.count("line")
    return "Ag" + (f" + {nb} bkg" if nb else "") + (f" + {nl} line" + "s" * (nl != 1) if nl else "")


def fit(prob, B0, theta0, phase="line", fixed=(), rel0=None, psi_lim=None):
    """Fit one model. theta0 = [f_0..f_{n-1} (MHz), lam_0..lam_{n-1} (1/us)], component 0 = Ag.
    fixed: theta indices held at their theta0 value. rel0: starting (r_1.., psi_1..) for the shared models.
    psi_lim: bound on |psi| (rad) of each non-Ag component, in theta0 order (default 1.5 pi: free).
    Returns a JSON-able dict, components ordered Ag first, then by field."""
    theta0 = np.asarray(theta0, float)
    n = len(theta0) // 2
    ns = n - 1
    fB0 = B0 * GAMMA_G
    lb_t = np.r_[theta0[0] - 0.5, [fB0 * F_BOUNDS[0]] * ns, 0.0, [LAM_MIN] * ns]
    ub_t = np.r_[theta0[0] + 0.5, [fB0 * F_BOUNDS[1]] * ns, 10.0, [LAM_MAX] * ns]
    xs_t = np.r_[0.05, [1.0] * ns, 0.05, [5.0] * ns]
    free = np.ones(2 * n, bool)
    free[list(fixed)] = False
    th0 = np.where(free, np.clip(theta0, lb_t + 1e-6, ub_t - 1e-6), theta0)
    x0, lb, ub, xs = th0[free], lb_t[free], ub_t[free], xs_t[free]
    shared = phase in ("line", "common")
    if shared and ns:
        r0, p0 = relative_start(prob, th0) if rel0 is None else (np.asarray(rel0[0], float), np.asarray(rel0[1], float))
        x0 = np.r_[x0, np.clip(r0, 1e-3, 40.0)]
        lb, ub, xs = np.r_[lb, [0.0] * ns], np.r_[ub, [50.0] * ns], np.r_[xs, [0.1] * ns]
        if phase == "line":
            pl = np.full(ns, 1.5 * np.pi) if psi_lim is None else np.asarray(psi_lim, float)
            x0 = np.r_[x0, np.clip(np.angle(np.exp(1j * p0)), -pl + 1e-6, pl - 1e-6)]
            lb, ub, xs = np.r_[lb, -pl], np.r_[ub, pl], np.r_[xs, [0.1] * ns]
    k = int(free.sum())

    def unpack(x):
        th = th0.copy()
        th[free] = x[:k]
        r = np.r_[1.0, x[k:k + ns]] if shared else None
        psi = np.r_[0.0, x[k + ns:k + 2 * ns]] if phase == "line" else np.zeros(n)
        return th, r, psi

    def design(x):
        th, r, psi = unpack(x)
        X = shared_columns(prob.t, th[:n], th[n:], r, psi) if shared else osc_columns(prob.t, th[:n], th[n:])
        return np.column_stack([X, prob.nuis])

    sol = least_squares(lambda x: prob.solve(design(x))[0], x0, bounds=(lb, ub), x_scale=xs, diff_step=1e-7)
    res, c = prob.solve(design(sol.x))
    chi2 = float(res @ res)
    npar = len(sol.x) + c.size
    N = res.size
    ndf = N - npar
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * max(1.0, chi2 / ndf)
    except np.linalg.LinAlgError:
        cov = np.full((len(sol.x), len(sol.x)), np.nan)
    with np.errstate(invalid="ignore"):
        err = np.sqrt(np.diag(cov))
    th, r, psi = unpack(sol.x)
    eth = np.zeros(2 * n)
    eth[free] = err[:k]
    if shared:
        z = (c[:, 0] - 1j * c[:, 1])[:, None] * (r * np.exp(1j * psi))[None, :]
        nu = c[:, 2:]
        S = r.sum()
        frac = r / S
        J = np.array([[(float(j == m) * S - r[j]) / S ** 2 for m in range(1, n)] for j in range(n)]).reshape(n, ns)
        with np.errstate(invalid="ignore"):
            dfrac = np.sqrt(np.diag(J @ cov[k:k + ns, k:k + ns] @ J.T))
        dr = np.r_[0.0, err[k:k + ns]]
        dpsi = np.r_[0.0, err[k + ns:k + 2 * ns]] if phase == "line" else np.zeros(n)
    else:
        z = c[:, 0:2 * n:2] - 1j * c[:, 1:2 * n:2]
        nu = c[:, 2 * n:]
        amps = np.abs(z)
        frac = amps.sum(0) / amps.sum()
        w = np.abs(z[:, 0]) ** 2
        rho = np.r_[1.0 + 0j, (w[:, None] * z[:, 1:] / z[:, [0]]).sum(0) / w.sum()]
        r, psi = np.abs(rho), np.angle(rho)
        dfrac = dr = dpsi = np.full(n, np.nan)
    order = [0] + sorted(range(1, n), key=lambda j: th[j])
    f, lam = th[:n][order], th[n:][order]
    df, dlam = eth[:n][order], eth[n:][order]
    free_f, free_l = free[:n][order], free[n:][order]
    edge = (np.isclose(lam[1:], LAM_MIN, rtol=0.02) | np.isclose(lam[1:], LAM_MAX, rtol=0.02)) & free_l[1:]
    edge |= ((f[1:] < fB0 * F_BOUNDS[0] + 0.2) | (f[1:] > fB0 * F_BOUNDS[1] - 0.2)) & free_f[1:]
    ok = bool(np.all(np.isfinite(err)) and not edge.any() and (ns == 0 or frac[order][1:].min() >= MIN_FRAC))
    out = {"phase": phase, "B0": float(B0), "n": n, "window": [float(prob.t[0]), float(prob.t[-1])],
           "theta": np.r_[f, lam].tolist(), "fixed": np.r_[~free_f, ~free_l].tolist(),
           "f": f.tolist(), "df": df.tolist(), "lam": lam.tolist(), "dlam": dlam.tolist(),
           "B": (f / GAMMA_G).tolist(), "dB": (df / GAMMA_G).tolist(),
           "r": r[order].tolist(), "dr": dr[order].tolist(), "psi": psi[order].tolist(), "dpsi": dpsi[order].tolist(),
           "frac": frac[order].tolist(), "dfrac": dfrac[order].tolist(),
           "z": {str(d): [[float(v.real), float(v.imag)] for v in z[i, order]] for i, d in enumerate(prob.dets)},
           "nuis": {str(d): nu[i].tolist() for i, d in enumerate(prob.dets)},
           "chi2": chi2, "ndf": int(ndf), "npar": int(npar), "N": int(N), "ok": ok}
    out["role"] = roles(out)
    return out


def evaluate(prob, fit_):
    """(detectors, points): the full fitted model (all components and nuisance terms)."""
    z = np.array([[complex(*c) for c in fit_["z"][str(d)]] for d in prob.dets])
    s = 2j * np.pi * np.array(fit_["f"]) - np.array(fit_["lam"])
    nu = np.array([fit_["nuis"][str(d)] for d in prob.dets])
    return np.real(z @ np.exp(s[:, None] * prob.t[None, :])) + nu @ prob.nuis.T


def ag_start(prob, B0, window=(0.2, 2.0)):
    """Starting Ag line from late times, where the sample lines have gone: f from the |FFT| peak near B0
    (parabolic refinement), lam from a grid, per-detector amplitude z by linear least squares."""
    m = (prob.t >= window[0]) & (prob.t <= window[1])
    t = prob.t[m]
    Y = prob.Y[:, m] - prob.Y[:, m].mean(1, keepdims=True)
    dt = t[1] - t[0]
    N = 1 << int(np.ceil(np.log2(64.0 / dt)))
    P = (np.abs(np.fft.rfft(Y, N, axis=1)) ** 2).sum(0)
    f = np.fft.rfftfreq(N, dt)
    w = np.abs(f - B0 * GAMMA_G) < 0.03 * B0 * GAMMA_G
    i = np.flatnonzero(w)[np.argmax(P[w])]
    y0, y1, y2 = P[i - 1:i + 2]
    f_ag = f[i] + 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2) * (f[1] - f[0])
    best = None
    for lam in np.arange(0.0, 4.0001, 0.05):
        e = np.exp(-lam * t)
        X = np.column_stack([e * np.cos(2 * np.pi * f_ag * t), e * np.sin(2 * np.pi * f_ag * t), np.ones_like(t)])
        c, *_ = np.linalg.lstsq(X, Y.T, rcond=None)
        tot = float(np.sum((Y.T - X @ c) ** 2))
        if best is None or tot < best[0]:
            best = (tot, lam, c)
    _, lam, c = best
    return float(f_ag), max(float(lam), 0.05), c[0] - 1j * c[1]


def peaks(prob, Ysig, B0, frange, k, tmax=0.15):
    """Fields (G) of the k highest local maxima of the mean |FFT| (first tmax us, medium apodisation) of the
    signals Ysig (detectors, points), inside B0 * frange."""
    m = prob.t <= tmax
    N = 1 << int(np.ceil(np.log2(16.0 / (prob.t[1] - prob.t[0]))))
    f, F = ft(prob.t, Ysig - Ysig[:, m].mean(1, keepdims=True), tmax, "medium", N)
    P, B = np.abs(F).mean(0), f / GAMMA_G
    w = np.flatnonzero((B > B0 * frange[0]) & (B < B0 * frange[1]))
    pk = [i for i in w[1:-1] if P[i] > P[i - 1] and P[i] >= P[i + 1]]
    return [float(B[i]) for i in sorted(pk, key=lambda i: -P[i])[:k]]


def ladder(prob, B0, phase, max_lines):
    """Fits with 1..max_lines components besides Ag. Each count is started up to three ways and the lowest chi2
    kept: (i) from scratch, lines at the highest peaks of the Ag-subtracted early-time FFT; (ii, iii) from the best
    fit with one line fewer plus a new line at one of the two highest peaks of the FFT of its residuals."""
    f_ag, lam_ag, z_ag = ag_start(prob, B0)
    agm = np.real(z_ag[:, None] * np.exp((2j * np.pi * f_ag - lam_ag) * prob.t)[None, :])
    first = sorted(peaks(prob, prob.Y - agm, B0, (1.003, 1.08), max_lines))
    models, prev = {}, None
    for ns in range(1, max_lines + 1):
        Bs = sorted(first[:ns]) + [B0 * (1.016 + 0.024 * j) for j in range(ns - len(first[:ns]))]
        starts = [np.r_[f_ag, np.sort(Bs) * GAMMA_G, lam_ag, [25.0] * ns]]
        if prev is not None:
            th, n0 = np.array(prev["theta"]), prev["n"]
            for Bn in peaks(prob, prob.Y - evaluate(prob, prev), B0, (0.995, 1.10), 2):
                starts.append(np.r_[th[:n0], Bn * GAMMA_G, th[n0:], 20.0])
        best = None
        for th0 in starts:
            r = fit(prob, B0, th0, phase)
            if best is None or (r["ok"], -r["chi2"]) > (best["ok"], -best["chi2"]):
                best = r
        models[ns] = prev = best
    return models


def _ladder_job(args):
    key, num, t, data, B0, phase, max_lines = args
    return key, {str(k): v for k, v in ladder(Problem(t, data), B0, phase, max_lines).items()}, num


def _refit_job(args):
    key, num, t, data, B0, phase, start, idx, vals = args
    th = np.array(start["theta"], float)
    th[idx] = vals
    rel0 = (start["r"][1:], start["psi"][1:]) if phase != "free" else None
    return key, fit(Problem(t, data), B0, th, phase, fixed=idx, rel0=rel0), num


def _run_jobs(func, jobs, workers, done):
    """Run jobs in parallel processes, calling done(*result) as each finishes (the cache is saved there)."""
    if not jobs:
        return
    if workers <= 1 or len(jobs) == 1:
        for j in jobs:
            done(*func(j))
        return
    with ProcessPoolExecutor(max_workers=min(workers, len(jobs))) as ex:
        for fut in as_completed([ex.submit(func, j) for j in jobs]):
            done(*fut.result())


def bic(fit_, scale):
    """Bayesian information criterion, chi2 scaled by the reduced chi2 of the largest model (quasi-likelihood)."""
    return fit_["chi2"] / scale + fit_["npar"] * np.log(fit_["N"])


def select(runs, allm, lines, log=print):
    """Number of components besides Ag for every run: the lowest BIC among the acceptable models (problems() empty).
    lines = "field": one number per field, acceptable in every run there and with the same component structure,
    so the same lines are followed through T; "run": per run; an int: that number for every run.
    Returns ({run: number}, {run: {number: chi2, ndf, bic, problems}})."""
    sel = {}
    for r in runs:
        m = allm[r["run"]]
        top = m[max(m)]
        scale = max(1.0, top["chi2"] / top["ndf"])
        sel[r["run"]] = {k: {"chi2": v["chi2"], "ndf": v["ndf"], "bic": bic(v, scale), "problems": problems(v)}
                         for k, v in m.items()}
    chosen = {}
    log("components besides Ag: BIC summed over the runs of a field, relative to the best acceptable number "
        "(< -10 would be strong evidence for that number, were its models acceptable)")
    for B0, group in by_field(runs):
        nums = [r["run"] for r in group]
        ks = sorted(set.intersection(*(set(allm[n]) for n in nums)))
        why = {k: [f"run {n}: {p}" for n in nums for p in sel[n][k]["problems"]] for k in ks}
        if lines == "field":
            for k in ks:
                shapes = sorted({structure_text(structure(allm[n][k])) for n in nums})
                if len(shapes) > 1:
                    why[k].append("structure differs between runs (" + " / ".join(shapes) + ")")
        if lines == "run":
            for n in nums:
                good = [k for k in allm[n] if not sel[n][k]["problems"]] or list(allm[n])
                chosen[n] = min(good, key=lambda k: sel[n][k]["bic"])
        else:
            good = [k for k in ks if not why[k]] or ks
            pick = min(good, key=lambda k: sum(sel[n][k]["bic"] for n in nums)) if lines == "field" else int(lines)
            chosen.update({n: pick for n in nums})
        tot = {k: sum(sel[n][k]["bic"] for n in nums) for k in ks}
        base = min(tot[k] for k in ks if not why[k]) if any(not why[k] for k in ks) else min(tot.values())
        log(f"  {B0 / 1e4:g} T, {len(nums)} run(s): " + " | ".join(
            f"{k}: {tot[k] - base:+.0f}" + (" rejected" if why[k] else "") for k in ks)
            + "  -> " + ", ".join(f"{k} ({s})" for k, s in sorted(
                {(chosen[n], structure_text(structure(allm[n][chosen[n]]))) for n in nums})))
        for k in ks:
            if why[k]:
                log(f"      {k} rejected: " + "; ".join(why[k]))
    return chosen, sel


def fit_all(runs, cfg, cache_path, log=print):
    """Fit every run (cached in cache_path while the settings are unchanged). Returns {run number: chosen fit},
    each with 'lines' (components besides Ag), 'alt' (acceptable fits with one fewer / one more) and 'selection'.
      1. 1..MAX_LINES components + Ag for every run (parallel over runs);
      2. number of components: lowest BIC among the physically acceptable models (select, problems), one number
         per field (LINES = "field"), per run ("run") or fixed (an int);
      3. FIX_AG: Ag (and narrow Ag-like background) field and rate fixed to their mean over the runs at each field,
         and every run refitted (chosen number and one fewer / more), so only the sample lines change with T."""
    db = json.loads(cache_path.read_text()) if cache_path.exists() else {}

    def save():
        cache_path.write_text(json.dumps(db))

    tag = "|".join(str(cfg[k]) for k in ("PHASE", "FIT_WINDOW", "FIT_PACK", "N0_WINDOW", "DETECTORS")) + "|" + VERSION
    name = {r["run"]: f"{r['B0'] / 1e4:g} T, {r['T']:g} K (run {r['run']})" for r in runs}

    def store(key, value, num):
        db[key] = value
        save()
        log(f"  done: {name[num]}")

    # 1. ladder of line counts
    key = {r["run"]: f"ladder|{r['run']}|{cfg['MAX_LINES']}|{tag}" for r in runs}
    todo = [r for r in runs if key[r["run"]] not in db or cfg["REFIT"]]
    if todo:
        log(f"fitting 1-{cfg['MAX_LINES']} lines + Ag ({cfg['PHASE']} phase model) for {len(todo)} run(s), "
            f"{min(cfg['WORKERS'], len(todo))} in parallel ...")
    _run_jobs(_ladder_job, [(key[r["run"]], r["run"], r["t"], r["data"], r["B0"], cfg["PHASE"], cfg["MAX_LINES"])
                            for r in todo], cfg["WORKERS"], store)
    allm = {r["run"]: {int(k): dict(v) for k, v in db[key[r["run"]]].items()} for r in runs}
    for m in allm.values():
        for v in m.values():
            v["role"] = roles(v)            # from the current rule: cached fits may predate it

    # 2. number of components
    chosen, sel = select(runs, allm, cfg["LINES"], log)

    # 3. Ag / narrow background fixed per field
    final = {n: dict(m) for n, m in allm.items()}
    if cfg["FIX_AG"]:
        jobs, plan = [], []
        for B0, group in by_field(runs):
            nums = [r["run"] for r in group]
            if len(group) < 2:
                log(f"  {B0 / 1e4:g} T: one run, Ag left free")
                continue
            for ns in sorted({c for n in nums for c in (chosen[n] - 1, chosen[n], chosen[n] + 1)}):
                if not all(ns in allm[n] for n in nums):
                    continue
                models = [allm[n][ns] for n in nums]
                main = all(chosen[n] == ns for n in nums)
                if len({structure(v) for v in models}) != 1:
                    if main:
                        log(f"  {B0 / 1e4:g} T: structure differs between runs, Ag left free")
                    continue
                rl = models[0]["role"]
                slots = [i for i, role in enumerate(rl)
                         if role == "Ag" or (role == "bkg" and max(v["lam"][i] for v in models) < FIX_LAM_MAX)]
                fv = np.mean([[v["f"][i] for i in slots] for v in models], 0)
                lv = np.mean([[v["lam"][i] for i in slots] for v in models], 0)
                if main:
                    log(f"  {B0 / 1e4:g} T: fixed for all runs: " + "; ".join(
                        f"{rl[i]} B = {a / GAMMA_G:.1f} G, lambda = {b:.2f} /us" for i, a, b in zip(slots, fv, lv))
                        + "".join(f"; broad bkg left free (B = {np.mean([v['B'][i] for v in models]):.0f} G, lambda "
                                  + "/".join(f"{v['lam'][i]:.0f}" for v in models) + " /us)"
                                  for i, role in enumerate(rl) if role == "bkg" and i not in slots))
                for r, v in zip(group, models):
                    k_ = f"fixed|{r['run']}|{ns}|{np.round(fv, 4).tolist()}|{np.round(lv, 3).tolist()}|{tag}"
                    plan.append((r["run"], ns, k_))
                    if k_ not in db or cfg["REFIT"]:
                        jobs.append((k_, r["run"], r["t"], r["data"], r["B0"], cfg["PHASE"], v,
                                     slots + [v["n"] + i for i in slots], list(fv) + list(lv)))
        if jobs:
            log(f"refitting {len(jobs)} model(s) with Ag/background fixed, "
                f"{min(cfg['WORKERS'], len(jobs))} in parallel ...")
        _run_jobs(_refit_job, jobs, cfg["WORKERS"], lambda k_, v, n: (db.__setitem__(k_, v), save()))
        for n, ns, k_ in plan:
            final[n][ns] = dict(db[k_])
            final[n][ns]["role"] = roles(final[n][ns])

    fits = {}
    for r in runs:
        n = r["run"]
        res = dict(final[n][chosen[n]])
        bad = problems(res)
        if bad:
            log(f"  warning: run {n}, chosen model after fixing Ag: " + "; ".join(bad))
        alt = {str(c): final[n][c] for c in (chosen[n] - 1, chosen[n] + 1)       # +-1 check: acceptable models only
               if c in final[n] and not problems(final[n][c])}
        res.update(run=n, T=r["T"], lines=chosen[n], structure=structure_text(structure(res)), selection=sel[n],
                   alt=alt)
        fits[n] = res
    return fits
