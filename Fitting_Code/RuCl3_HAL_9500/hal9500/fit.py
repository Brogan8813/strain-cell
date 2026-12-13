"""Least-squares fits of the RRF signal with iminuit: single runs and global (shared-parameter) fits.

chi2 = sum_t [(Re z - Re m)^2 / s_re^2 + (Im z - Im m)^2 / s_im^2], both quadratures, ndf = 2 N - n_free.
A 1 ns pack of 8 combined detectors holds >~ 200 counts even at 8 us, so Gaussian chi2 is adequate here
(musrfit's single-histogram fits use Poisson likelihood on 24 ps bins with < 1 count; see README).
Errors: Hesse (or Minos with --minos). Derived quantities (nu_k, B_k, the 'rest' fraction) get linear error
propagation through the full covariance matrix, so the nu_Ag-K correlation and the sum rule on f are kept.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
from iminuit import Minuit

from . import GAMMA_MU
from .fft import peak_near, spectrum
from .model import TFModel


@dataclass
class Param:
    name: str
    value: float | str
    fixed: bool = False
    lo: float | None = None
    hi: float | None = None
    share: bool = False


def parse_param(name, spec) -> Param:
    if isinstance(spec, dict):
        p = Param(name, spec.get("value", "auto"), bool(spec.get("fix", False)), spec.get("min"), spec.get("max"),
                  bool(spec.get("share", False)))
    else:
        p = Param(name, spec)
    if name.startswith(("lambda_", "sigma_")) and p.lo is None:
        p.lo = 0.0
    if name.startswith("frac_"):
        p.lo = 0.0 if p.lo is None else p.lo
        p.hi = 1.0 if p.hi is None else p.hi
    return p


def step_size(name, value):
    if name == "A":
        return 0.01
    if name in ("phi",) or name.startswith("dphi_"):
        return 5.0
    if name == "nu_ref":
        return 0.005
    if name.startswith("K_"):
        return 50.0
    if name.startswith("frac_"):
        return 0.02
    return max(0.1 * abs(value), 0.01)


def wrap_deg(x):
    return (x + 180.0) % 360.0 - 180.0


# ------------------------------------------------------------------------------------------- start values
def amplitude_columns(model: TFModel, name, p, t, nu_rrf, n_pack, bin_us, image=None):
    """Two complex columns whose real coefficients (Re c, Im c) give component `name` with complex amplitude
    c = A f e^{i phi}: c * unit + conj(c) * image_unit = Re c * (u + v) + Im c * i (u - v)."""
    u = model.unit(name, p, t, nu_rrf, n_pack, bin_us)
    if image is None:
        return [u, 1j * u]
    v = model.image_unit(name, p, t, nu_rrf, n_pack, bin_us, image)
    return [u + v, 1j * (u - v)]


def _design(model, names, p, t, data, n_pack, image):
    return np.stack([c for n in names for c in amplitude_columns(model, n, p, t, data.nu_rrf, n_pack, data.bin_us,
                                                                 image)], axis=1)


def _rdot(X, w, Y):
    """Real inner products Re sum_t w conj(X) Y (columns of X and Y, or vectors)."""
    return np.real(X.conj().T @ (w[:, None] * Y if Y.ndim == 2 else w * Y))


def linear_amplitudes(model: TFModel, p, data, names):
    """Complex amplitudes c_k (= A f_k e^{i phi}) of the components `names`, with frequencies and rates
    fixed at p: weighted linear least squares in (Re c_k, Im c_k) (linear even with the image term). Returns c, chi2."""
    image = getattr(data, "image", None)
    X = _design(model, names, p, data.t, data, data.n_pack, image)
    sw = np.sqrt(2.0 / (data.s_re ** 2 + data.s_im ** 2))
    M = np.concatenate([X.real * sw[:, None], X.imag * sw[:, None]])
    y = np.concatenate([data.z.real * sw, data.z.imag * sw])
    ab, *_ = np.linalg.lstsq(M, y, rcond=None)
    return ab[0::2] + 1j * ab[1::2], float(np.sum((y - M @ ab) ** 2))


def scan_K(model: TFModel, p, data, name, known, half_ppm, step_ppm):
    """K of component `name` minimising chi2, the `known` components included, amplitudes solved linearly.
    Coarse grid (step 2 * step_ppm) then fine grid (step_ppm) around the best coarse point."""
    p = np.array(p, dtype=float)
    i = model.idx[f"K_{name}"]
    nu_ref = p[model.idx["nu_ref"]]
    image = getattr(data, "image", None)

    def make_chi2(t, z, w, n_pack, img):
        Xk = _design(model, known, p, t, data, n_pack, img)
        Gkk = _rdot(Xk, w, Xk)                       # fixed part of the normal equations
        bk = _rdot(Xk, w, z)
        zz = float(np.sum(w * np.abs(z) ** 2))

        def chi2(K):
            p[i] = K
            X2 = _design(model, [name], p, t, data, n_pack, img)
            g = _rdot(Xk, w, X2)
            G = np.block([[Gkk, g], [g.T, _rdot(X2, w, X2)]])
            b = np.append(bk, _rdot(X2, w, z))
            try:
                c = np.linalg.solve(G, b)
            except np.linalg.LinAlgError:
                return np.inf
            return zz - float(c @ b)
        return chi2

    w = 2.0 / (data.s_re ** 2 + data.s_im ** 2)
    # coarse grid on data averaged over q packs: still >= 4 samples per period of the fastest offset scanned
    max_dnu = abs(nu_ref - data.nu_rrf) + half_ppm * 1e-6 * nu_ref
    q = max(1, int(1.0 / (4 * max_dnu * data.pack_us)))
    m = len(data.t) // q * q
    tq = data.t[:m].reshape(-1, q).mean(1)
    zq = data.z[:m].reshape(-1, q).mean(1)
    wq = 1.0 / (1.0 / w[:m]).reshape(-1, q).sum(1) * q ** 2
    iq = None if image is None else image[:m].reshape(-1, q).mean(1)
    coarse_chi2 = make_chi2(tq, zq, wq, data.n_pack * q, iq)
    coarse = np.arange(-half_ppm, half_ppm + 2 * step_ppm, 2 * step_ppm)
    K0 = coarse[np.argmin([coarse_chi2(K) for K in coarse])]
    fine_chi2 = make_chi2(data.t, data.z, w, data.n_pack, image)
    fine = np.arange(K0 - 4 * step_ppm, K0 + 4.5 * step_ppm, step_ppm)
    return float(fine[np.argmin([fine_chi2(K) for K in fine])])


def start_params(model: TFModel, cfg: dict, data) -> list[Param]:
    """Params from the config, with 'auto' start values resolved from the data:
    nu_ref: |FFT| maximum within ag_search_mT of the expected Ag line, gamma_mu * B0 * (1 + [rrf] offset_ppm)
            (the Ag line is the tallest, narrowest line). With nu_ref = { ..., window_ppm = w } the fit keeps nu_ref
            within +-w ppm of that expected position (and the start search too): needed where Ag is too weak to
            place itself (>= 9 T here), else it wanders onto sample structure;
    K:      chi2 scan over +-peak_search_ppm with the line amplitudes solved linearly at each K
            (robust where FFT peak-picking is not: overlapping lines, dispersive tails of the Ag line);
    A, phi, frac: from the complex amplitudes of the final linear solve."""
    from .reduce import ag_expected
    ps = [parse_param(n, model.specs[n]) for n in model.names]
    byname = {p.name: p for p in ps}
    ag_exp = ag_expected(cfg, data.B0)
    spec_ref = model.specs["nu_ref"]
    window = spec_ref.get("window_ppm") if isinstance(spec_ref, dict) else None
    if window is not None:                  # nu_ref bounded to ag_exp +- window_ppm (Ag too weak to place itself)
        byname["nu_ref"].lo, byname["nu_ref"].hi = ag_exp * (1 - window * 1e-6), ag_exp * (1 + window * 1e-6)
    if not any(isinstance(p.value, str) for p in ps):
        return ps
    fc = cfg["fit"]
    if isinstance(byname["nu_ref"].value, str):
        sp = spectrum(data.t, data.z, data.nu_rrf, data.B0, "medium", 16)
        half = fc["ag_search_mT"] * 1e-3 * GAMMA_MU
        if window is not None:
            half = min(half, window * 1e-6 * ag_exp)
        f_ag, _ = peak_near(sp, ag_exp - data.nu_rrf, half)
        byname["nu_ref"].value = data.nu_rrf + f_ag
    nu_ag = float(byname["nu_ref"].value)

    # placeholder numbers so the parameter vector exists; auto K's are found one by one
    p = np.array([0.0 if isinstance(q.value, str) else float(q.value) for q in ps])
    known = [n for n in model.comp_names() if n == model.ref or not isinstance(byname[f"K_{n}"].value, str)]
    step = 1e6 / (4 * (data.t[-1] - data.t[0]) * nu_ag)        # quarter of the Fourier resolution
    auto = [n for n in model.comp_names() if n not in known]
    for n in auto:          # greedy, one line at a time, rates held at their start values
        p[model.idx[f"K_{n}"]] = scan_K(model, p, data, n, known, fc["peak_search_ppm"], step)
        known.append(n)
    for n in auto:
        byname[f"K_{n}"].value = p[model.idx[f"K_{n}"]]

    c, _ = linear_amplitudes(model, p, data, model.comp_names())
    a = np.abs(c)
    A_est = a.sum()
    if isinstance(byname["A"].value, str):
        byname["A"].value = float(np.clip(A_est, byname["A"].lo or 0.0, byname["A"].hi or np.inf))
    if isinstance(byname["phi"].value, str):
        byname["phi"].value = wrap_deg(np.rad2deg(np.angle(c[model.comp_names().index(model.ref)])))
    for n, ak in zip(model.comp_names(), a):
        q = byname.get(f"frac_{n}")
        if q is not None and isinstance(q.value, str):
            q.value = float(np.clip(ak / A_est, 0.01, 0.99))
    for q in ps:
        if isinstance(q.value, str):
            raise ValueError(f"'auto' start value is not supported for {q.name}")
    return ps


def params_from_values(model: TFModel, values: dict, template: list[Param], free: set | None = None):
    """Copy of template with start values from `values`; if `free` is given, everything else is fixed."""
    out = []
    for p in template:
        q = Param(p.name, float(values[p.name]), p.fixed, p.lo, p.hi, p.share)
        if free is not None:
            q.fixed = p.name not in free
        out.append(q)
    return out


# ------------------------------------------------------------------------------------------- cost
class Chi2:
    errordef = Minuit.LEAST_SQUARES

    def __init__(self, model: TFModel, datasets, maps):
        self.model, self.datasets, self.maps = model, datasets, maps

    def run_chi2(self, x, k):
        d, p = self.datasets[k], np.asarray(x)[self.maps[k]]
        m = self.model(p, d.t, d.nu_rrf, d.n_pack, d.bin_us, getattr(d, "image", None))
        return float(np.sum(((d.z.real - m.real) / d.s_re) ** 2 + ((d.z.imag - m.imag) / d.s_im) ** 2))

    def __call__(self, x):
        return sum(self.run_chi2(x, k) for k in range(len(self.datasets)))

    @property
    def ndata(self):
        return sum(2 * len(d.t) for d in self.datasets)


def _minuit(cost, names, params, stage1_fixed=None, minos=False):
    m = Minuit(cost, np.array([float(p.value) for p in params]), name=names)   # errordef from cost (chi2: 1)
    for nm, p in zip(names, params):
        m.limits[nm] = (-np.inf if p.lo is None else p.lo, np.inf if p.hi is None else p.hi)
        m.errors[nm] = step_size(p.name, float(p.value))
        m.fixed[nm] = p.fixed
    if stage1_fixed:
        keep = {nm: m.fixed[nm] for nm in stage1_fixed}
        for nm in stage1_fixed:
            m.fixed[nm] = True
        m.migrad()
        for nm, v in keep.items():
            m.fixed[nm] = v
    m.migrad()
    if not m.valid:
        m.strategy = 2
        m.migrad()
    m.hesse()
    if minos and m.valid:
        try:
            m.minos()
        except RuntimeError:
            pass
    return m


# ------------------------------------------------------------------------------------------- results
@dataclass
class FitResult:
    run: int
    names: list
    values: dict
    errors: dict
    fixed: set
    cov: np.ndarray
    chi2: float
    ndf: float
    valid: bool
    derived: dict = field(default_factory=dict)      # name -> (value, error)
    minos: dict | None = None                        # name -> (lower, upper)
    shared: set = field(default_factory=set)
    global_chi2: tuple | None = None                 # (chi2, ndf) of the whole global fit
    seconds: float = 0.0
    at_limit: set = field(default_factory=set)       # free parameters that ended on a bound: errors invalid

    @property
    def chi2_red(self):
        return self.chi2 / self.ndf if self.ndf > 0 else np.nan

    def get(self, name):
        """(value, error) of a fit parameter or derived quantity."""
        if name in self.derived:
            return self.derived[name]
        return self.values[name], self.errors[name]


def derived_quantities(model: TFModel, p, cov, B0):
    """nu_k [MHz], B_k [T], dB_k = B_k - B0 [mT], f_k, K_k [ppm] for every component, with propagated errors."""
    p = np.asarray(p, dtype=float)

    def f(q):
        nu, fr = model.nus(q), model.fractions(q)
        out = {}
        for n in model.comp_names():
            out[f"nu_{n}"] = nu[n]
            out[f"B_{n}"] = nu[n] / GAMMA_MU
            out[f"dB_{n}"] = (nu[n] / GAMMA_MU - B0) * 1e3
            out[f"f_{n}"] = fr[n]
            out[f"K_{n}"] = (nu[n] - nu[model.ref]) / nu[model.ref] * 1e6
        return out

    base = f(p)
    keys = list(base)
    J = np.zeros((len(keys), len(p)))
    for i in range(len(p)):
        if cov[i, i] <= 0:
            continue
        h = np.sqrt(cov[i, i]) * 1e-3
        up, dn = p.copy(), p.copy()
        up[i] += h
        dn[i] -= h
        fu, fd = f(up), f(dn)
        J[:, i] = [(fu[k] - fd[k]) / (2 * h) for k in keys]
    var = np.einsum("ij,jk,ik->i", J, cov, J)
    return {k: (base[k], float(np.sqrt(max(v, 0.0)))) for k, v in zip(keys, var)}


def _at_limit(m, names):
    out = set()
    for gn in names:
        if m.fixed[gn]:
            continue
        lo, hi = m.limits[gn]
        v, e = m.values[gn], max(m.errors[gn], 1e-12)
        if (np.isfinite(lo) and v - lo < 1e-3 * e + 1e-9 * abs(lo)) or (np.isfinite(hi) and hi - v < 1e-3 * e + 1e-9 * abs(hi)):
            out.add(gn)
    return out


def _result(model, run, B0, values_arr, cov, chi2, ndf, valid, minos=None, shared=(), fixed=()):
    names = model.names
    vals = dict(zip(names, map(float, values_arr)))
    vals["phi"] = wrap_deg(vals["phi"])
    errs = {n: float(np.sqrt(max(cov[i, i], 0.0))) for i, n in enumerate(names)}
    return FitResult(run, names, vals, errs, set(fixed), cov, chi2, ndf, valid,
                     derived_quantities(model, values_arr, cov, B0), minos, set(shared))


# ------------------------------------------------------------------------------------------- fits
def stage1_names(model: TFModel):
    """Two-stage strategy: first fit with the sample lines' K and rates frozen."""
    return [n for n in model.names if n.startswith("K_")
            or (n.startswith(("lambda_", "sigma_")) and not n.endswith("_" + model.ref))]


def fit_run(data, model: TFModel, params: list[Param], cfg: dict | None = None, minos=None,
            two_stage=None) -> FitResult:
    cfg = cfg or {"fit": {"minos": False, "two_stage": True}}
    minos = cfg["fit"]["minos"] if minos is None else minos
    two_stage = cfg["fit"]["two_stage"] if two_stage is None else two_stage
    t_start = time.perf_counter()
    cost = Chi2(model, [data], [np.arange(len(model.names))])
    m = _minuit(cost, model.names, params, stage1_names(model) if two_stage else None, minos)
    n_free = sum(not m.fixed[n] for n in model.names)
    cov = np.array(m.covariance) if m.covariance is not None else np.zeros((len(params),) * 2)
    mn = {n: (m.merrors[n].lower, m.merrors[n].upper) for n in model.names if n in m.merrors} if minos else None
    res = _result(model, data.run, data.B0, np.array(m.values), cov, m.fval, cost.ndata - n_free, m.valid, mn,
                  fixed=[n for n in model.names if m.fixed[n]])
    res.seconds = time.perf_counter() - t_start
    res.at_limit = _at_limit(m, model.names)
    return res


def fit_global(datasets, model: TFModel, per_run_params: list[list[Param]], shared: set, minos=False):
    """One chi2 over all runs. Names in `shared` are single parameters; the others are one per run.
    Start values: shared = mean over runs of per_run_params, per-run = their own."""
    t_start = time.perf_counter()
    gnames, gparams, maps = [], [], []
    pos = {}
    for n in model.names:
        if n in shared:
            j = model.idx[n]
            vals = [float(pr[j].value) for pr in per_run_params]
            p0 = per_run_params[0][j]
            pos[n] = len(gnames)
            gnames.append(n)
            gparams.append(Param(n, float(np.mean(vals)), p0.fixed, p0.lo, p0.hi, True))
    for k, (d, pr) in enumerate(zip(datasets, per_run_params)):
        mp = np.empty(len(model.names), dtype=int)
        for j, n in enumerate(model.names):
            if n in shared:
                mp[j] = pos[n]
            else:
                mp[j] = len(gnames)
                gnames.append(f"{n}[{d.run}]")
                gparams.append(pr[j])
        maps.append(mp)
    cost = Chi2(model, datasets, maps)
    m = _minuit(cost, gnames, gparams, None, minos)
    x = np.array(m.values)
    C = np.array(m.covariance) if m.covariance is not None else np.zeros((len(gnames),) * 2)
    n_free = sum(not m.fixed[n] for n in gnames)
    n_free_shared = sum(not m.fixed[n] for n in gnames if n in shared)
    gchi2 = (m.fval, cost.ndata - n_free)
    out = []
    for k, (d, mp) in enumerate(zip(datasets, maps)):
        free_run = sum(not m.fixed[gnames[i]] for i in mp if gnames[i] not in shared)
        ndf = 2 * len(d.t) - free_run - n_free_shared / len(datasets)
        mn = None
        if minos:
            mn = {model.names[j]: (m.merrors[gnames[i]].lower, m.merrors[gnames[i]].upper)
                  for j, i in enumerate(mp) if gnames[i] in m.merrors}
        r = _result(model, d.run, d.B0, x[mp], C[np.ix_(mp, mp)], cost.run_chi2(x, k), ndf, m.valid, mn,
                    shared=shared, fixed=[model.names[j] for j, i in enumerate(mp) if m.fixed[gnames[i]]])
        r.global_chi2 = gchi2
        r.seconds = time.perf_counter() - t_start
        r.at_limit = {model.names[j] for j, i in enumerate(mp) if gnames[i] in _at_limit(m, [gnames[i]])}
        out.append(r)
    return out, m
