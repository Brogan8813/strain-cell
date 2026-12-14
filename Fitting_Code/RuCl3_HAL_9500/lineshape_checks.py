"""alpha-RuCl3 on HAL-9500: checks on the base-temperature line width and shape (no new beam time needed).

    python lineshape_checks.py          (settings below; ~8 min, runs fitted in parallel; REFIT = False redraws from the cache)

Question: at base temperature the sample line sits at a fixed B / B0 - 1, while its width seems to grow with field
(8 -> 9.5 T). Is that instrumental or physical, static or dynamic, one phase or two?

Every fit here is Ag + a sample model, over the same window as the standard fit (config.toml), with ONE phase common to
Ag and sample (same initial muon polarisation), on the same reduced data (phases, t0, background as analyse.py).
Ag: Lorentzian (exp) line, position free within AG_PPM_RANGE of gamma_mu B0 (keeps it off the sample, which the
standard fit does not at 9 and 9.5 T). An Ag-only fit on late times (after the sample has decayed) was tried first and
does not work: above 7 T Ag has < 1 % amplitude and its signal is gone by ~1 us (late-window chi2 gain from Ag
<= 60), so Ag can only be measured jointly with the sample.

Two Ag treatments, because a free Ag can turn into a sample line: with its rate free to 10 us^-1, the best GGG
fits at 9 and 9.5 T give 'Ag' 0.02-0.05 amplitude (5-50x the Ag trend), absorbing the sample's high-field tail
and changing the sample's rms and skewness.
* check 1 (Ag width): Ag rate free up to AG_RATE_MAX, the standard starts only (it is what is being measured);
* checks 2 and 3 (sample models), AG_MODE = "fixed_GG" (default): GG is fitted first (Ag rate capped at
  AG_RATE_MAX_SAMPLE), and every sample model is then fitted with Ag HELD at GG's Ag (position, rate, amplitude), so
  the models compete on the sample alone. GG's Ag is stable over starts and follows a smooth trend with field. Capping
  the rate alone ("capped") is not enough: GGG, JG and SSS then put Ag at the cap with 2-40x GG's amplitude.
  Every model with two or more lines is also fitted from N_RANDOM_STARTS random starts (seeded by run and model:
  reproducible); the best solution is kept. The spread of rms and skewness over the solutions within SYST_DCHI2 of
  the best is their systematic error (several near-equal ways to split one asymmetric line into Gaussians).

1. Ag line (instrumental?). Relative Ag width (Lorentzian HWHM, ppm of B) vs field, from three sample models (GG,
   GGG, JG); its spread across models is the systematic error. Ag significance = sqrt(chi2 without Ag - chi2 with Ag)
   (JG model). If the Ag relative width grows with field like the sample's, the growth is instrumental (field
   inhomogeneity or drift that scales with B, e.g. lambda-point mode). If Ag stays narrow, it is the sample.
   Below AG_MIN_SIGMA no width conclusion is drawn.
2. Envelope (static vs dynamic). Sample models: one line G (Gaussian, static dense distribution), E (exponential:
   Lorentzian distribution or dynamics), S (stretched exp(-(lambda t)^beta): beta = 2 Gaussian, 1 exponential),
   J (J0(2 pi Delta t) x Gaussian: the double-horned distribution of an incommensurate modulation, half-width Delta);
   two lines GG (the standard model), EE, GE, EG (first = the low-field line), SS (each its own beta), JG; three lines
   GGG, EEE and SSS (one beta shared by the three lines: the Gaussian/exponential test inside the best structure; a
   beta per line would not be determined, GGG's lines rearrange from field to field). SSS and EEE also start from
   the fitted GGG (SSS at beta = 2, i.e. exactly GGG, and at 1.2), so SSS's beta says whether leaving Gaussian lines
   improves on GGG itself. Ranked by chi2 and BIC (BIC = chi2 + k ln N).
3. Lineshape (minority phase vs field-induced order). Skewness of the GG / GGG distributions, the weight of the
   minority line, JG's horn half-width, the Ag-subtracted spectrum with the fits, and the complex envelope: the
   Ag-subtracted signal demodulated at the centre of the one-Gaussian fit with the common phase removed. A symmetric
   distribution gives Im = 0; asymmetry gives Im ~ -(kappa3 / 6)(2 pi t)^3 at early times (starts slowly).

Outputs: figures/checks_ag.png, checks_envelope.png, checks_lineshape.png; results/checks.csv (one row per run
and fit).
"""
import contextlib
import csv
import ctypes
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from iminuit import Minuit
from scipy.special import j0

# ------------------------------------------------------------------------------------------------- settings
HERE = Path(__file__).resolve().parent
CONFIG = "config.toml"
RUNS = [1834, 1835, 1833, 1836, 1837, 1838, 1839, 1840, 1841, 1842, 1843, 1844,1845,1846,1847]   # base temperature (0.14-0.16 K), 3 ... 9.5 T
FOCUS_T = 8.0                       # fields >= this are the ones in question (grey band in the figures)
MODELS = ["G", "E", "S", "J", "GG", "EE", "GE", "EG", "SS", "JG", "GGG", "EEE", "SSS"]   # GGG before EEE, SSS
SHARED_BETA = {"SSS"}               # models whose S lines share one beta (parameter 'beta')
SEED_FROM_GGG = {"EEE": [None], "SSS": [2.0, 1.2]}   # extra starts from the GGG fit (SSS: beta start values)
AG_MODELS = ["GG", "GGG", "JG"]     # sample models the Ag width is compared across
AG_PPM_RANGE = (400.0, 1100.0)      # Ag position window, ppm of gamma_mu B0 (detected: +670 ... +940)
AG_RATE_MAX = 10.0                  # us^-1, Ag rate bound in check 1 (Ag width)
AG_RATE_MAX_SAMPLE = 3.0            # us^-1, Ag rate bound in the sample-model fits (Ag HWHM ~155 ppm = ~1.2 /us at 9 T)
AG_MIN_SIGMA = 5.0                  # Ag significance below which its width is not interpreted
N_RANDOM_STARTS = 8                 # extra random starts per sample model with >= 2 lines
SYST_DCHI2 = 10.0                   # solutions within this of the best give the systematic spread of rms and skew
AG_MODE = "fixed_GG"                # sample-model fits: "fixed_GG" = Ag held at the GG fit's values (position, rate,
                                    # amplitude), so no model can use Ag as a sample line; "capped" = each model fits
                                    # its own Ag with rate <= AG_RATE_MAX_SAMPLE (lets GGG / JG / SSS absorb the tail)
WORKERS = 8                         # runs fitted in parallel (one process per run); 1 = all in this process
KEEP_AWAKE = True                   # Windows: keep the PC (and screen) awake while fitting. Modern Standby pauses the fits
                                    # (an 8 min run took 81 min). Released when the run ends; closing the lid still sleeps
REFIT = True                        # False: load the fits from CACHE and only redo tables and figures
CACHE = HERE / "results" / "checks_cache.pkl"
SPEC_APOD = "weak"                  # apodisation of the lineshape spectra
SPEC_RANGE_PCT = (-1.1, 0.25)       # B / B0 - 1 (%)
ENV_RANGE_us = (0.0, 0.45)          # complex-envelope plot
ENV_BIN_ns = 4.0
SHOW = False

import matplotlib                   # noqa: E402

if not SHOW:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt     # noqa: E402

from hal9500 import GAMMA_MU                     # noqa: E402
from hal9500.config import load_config           # noqa: E402
from hal9500.fft import spectrum                 # noqa: E402
from hal9500.io import find_run_file, load_run   # noqa: E402
from hal9500.model import TFModel, dirichlet     # noqa: E402
from hal9500.pipeline import analyse             # noqa: E402
from hal9500.plots import fmt_T                  # noqa: E402

SHAPE_OF = {"G": "gauss", "E": "exp", "S": "stretch", "J": "bessel"}


# ------------------------------------------------------------------------------------------------- model pieces
def envelope(shape, t, r, beta=None, delta=None):
    if shape == "gauss":
        return np.exp(-0.5 * (r * t) ** 2)
    if shape == "exp":
        return np.exp(-r * t)
    if shape == "stretch":
        return np.exp(-np.abs(r * t) ** beta)
    if shape == "bessel":
        return j0(2 * np.pi * delta * t) * np.exp(-0.5 * (r * t) ** 2)
    raise ValueError(shape)


def line(d, nu, amp, phi_deg, G):
    """Complex RRF signal of one line (absolute frequency nu [MHz]), real amplitude amp, phase phi, envelope G."""
    dnu = nu - d.nu_rrf
    return amp * np.exp(1j * np.deg2rad(phi_deg)) * G * dirichlet(dnu, d.n_pack, d.bin_us) * np.exp(
        2j * np.pi * dnu * d.t)


def chi2_of(d, m):
    return float(np.sum(((d.z.real - m.real) / d.s_re) ** 2 + ((d.z.imag - m.imag) / d.s_im) ** 2))


def ag_model(d, p, shape="exp"):
    if "aga" not in p:
        return 0.0
    return line(d, GAMMA_MU * d.B0 * (1 + p["agx"] * 1e-6), p["aga"], p["phi"], envelope(shape, d.t, p["agr"]))


def sample_model(d, code, p):
    """Sample signal of model `code` (e.g. 'GE'). Per component i: x{i} (ppm of gamma B0), r{i} (us^-1),
    a{i} (amplitude), beta{i} or delta{i} (MHz) when the shape needs it. Phase p['phi'] common to all."""
    nu0 = GAMMA_MU * d.B0
    out = 0
    for i, ch in enumerate(code):
        G = envelope(SHAPE_OF[ch], d.t, p[f"r{i}"], p.get(f"beta{i}", p.get("beta")), p.get(f"delta{i}"))
        out = out + line(d, nu0 * (1 + p[f"x{i}"] * 1e-6), p[f"a{i}"], p["phi"], G)
    return out


def step(name, v):
    """Initial Minuit step (a frequency must move by << a line width)."""
    if name.startswith("phi"):
        return 5.0
    if name.startswith("x") or name == "agx":
        return 20.0
    if name.startswith("a"):
        return max(0.1 * abs(v), 0.002)
    if name.startswith("beta"):
        return 0.1
    return max(0.1 * abs(v), 0.05)


def minuit(fcn, start, limits):
    names = list(start)
    m = Minuit(lambda x: fcn(dict(zip(names, x))), np.array([start[n] for n in names], float), name=names)
    m.errordef = Minuit.LEAST_SQUARES
    for n in names:
        m.limits[n] = limits.get(n, (-np.inf, np.inf))
        m.errors[n] = step(n, start[n])
    m.migrad()
    if not m.valid:
        m.strategy = 2
        m.migrad()
    m.hesse()
    return m


# ------------------------------------------------------------------------------------------------- standard fit
def standard(an):
    """Sample components of the standard (config.toml) fit, (nu MHz, sigma us^-1, A f), and its Ag start."""
    r, mdl = an.result, an.model
    comps = [(r.derived[f"nu_{c}"][0], r.values[mdl.rate_name(c)], r.values["A"] * r.derived[f"f_{c}"][0])
             for c in mdl.comp_names() if c != mdl.ref]
    nu0 = GAMMA_MU * an.data.B0
    agx = (r.values["nu_ref"] / nu0 - 1) * 1e6
    ok = AG_PPM_RANGE[0] < agx < AG_PPM_RANGE[1] and mdl.rate_name(mdl.ref) not in r.at_limit
    ag = dict(agx=agx, agr=r.values[mdl.rate_name(mdl.ref)], aga=max(r.values["A"] * r.derived[f"f_{mdl.ref}"][0],
                                                                      0.002)) if ok else None
    return comps, ag


# ------------------------------------------------------------------------------------------------- fits
def std_summary(std, nu0):
    """Standard-fit sample lines sorted by frequency (low-field first): weights, centres and rms (ppm), and the
    total amplitude, mean and rms of their mixture."""
    comps = sorted(std, key=lambda c: c[0])
    w = np.array([max(c[2], 0.005) for c in comps])
    x = np.array([(c[0] / nu0 - 1) * 1e6 for c in comps])
    rms = np.array([c[1] / (2 * np.pi) / nu0 * 1e6 for c in comps])
    W = w.sum()
    xm = float((w * x).sum() / W)
    sm = float(np.sqrt((w * (rms ** 2 + (x - xm) ** 2)).sum() / W))
    return w, x, rms, W, xm, sm


def starts(code, std, nu0, phi0):
    """Start values of the sample components from the standard GG fit: as fitted, and a symmetric guess."""
    w, x, rms, W, xm, sm = std_summary(std, nu0)
    r_of = lambda ppm: 2 * np.pi * ppm * 1e-6 * nu0                     # noqa: E731  rms ppm -> sigma us^-1
    if len(code) == 1:
        guesses = [([xm], [sm], [W]), ([xm], [0.7 * sm], [W])]
    elif len(code) == 2:
        guesses = [(x, rms, w), ([xm - 0.6 * sm, xm + 0.6 * sm], [0.6 * sm] * 2, [W / 2] * 2)]
    else:
        guesses = [([x[0], 0.5 * (x[0] + x[1]), x[1]], [rms[0], 0.5 * rms[1], rms[1]], [w[0], 0.2 * W, w[1]]),
                   ([xm - sm, xm, xm + sm], [0.5 * sm] * 3, [W / 3] * 3)]
    out = []
    for xs, rs, ws in guesses:
        p = {"phi": phi0}
        for i, ch in enumerate(code):
            p.update({f"x{i}": float(xs[i]), f"r{i}": r_of(rs[i]), f"a{i}": float(ws[i])})
            if ch == "J":
                p[f"delta{i}"] = rs[i] * 1e-6 * nu0               # horns at +-rms, broadened by rms / 2
                p[f"r{i}"] = r_of(rs[i]) * 0.5
            if ch == "S":
                p["beta" if code in SHARED_BETA else f"beta{i}"] = 1.5
        out.append(p)
    return out


def random_starts(code, std, nu0, phi0, n, rng):
    """n random starts: centres uniform over the line (mean - 2 rms ... mean + 1.5 rms), widths 0.15-1 x its rms,
    amplitudes split at random (Dirichlet), beta 1-2.5, horn half-width 0.3-1.5 x rms."""
    _, _, _, W, xm, sm = std_summary(std, nu0)
    r_of = lambda ppm: 2 * np.pi * ppm * 1e-6 * nu0                     # noqa: E731
    out = []
    for _ in range(n):
        xs = np.sort(rng.uniform(xm - 2 * sm, xm + 1.5 * sm, len(code)))
        rs = rng.uniform(0.15, 1.0, len(code)) * sm
        ws = rng.dirichlet(np.ones(len(code))) * W
        p = {"phi": phi0}
        for i, ch in enumerate(code):
            p.update({f"x{i}": float(xs[i]), f"r{i}": r_of(rs[i]), f"a{i}": float(ws[i])})
            if ch == "J":
                p[f"delta{i}"] = rng.uniform(0.3, 1.5) * sm * 1e-6 * nu0
                p[f"r{i}"] *= 0.5
            if ch == "S":
                p["beta" if code in SHARED_BETA else f"beta{i}"] = rng.uniform(1.0, 2.5)
        out.append(p)
    return out


def seeds_from(base, code):
    """Starts for `code` from a fitted 3-line model's parameters (phase, Ag and the lines' x, r, a); SSS gets the
    beta values in SEED_FROM_GGG. Exponential lines start with lambda = sigma (similar FWHM)."""
    keep = {k: v for k, v in base.items() if k in ("phi", "agx", "agr", "aga") or (k[0] in "xra" and k[1:].isdigit())}
    out = []
    for beta in SEED_FROM_GGG.get(code, []):
        p = dict(keep)
        if beta is not None:
            p["beta"] = beta
        out.append(p)
    return out


def fit(d, code, std, ag_start, phi0, with_ag=True, extra_starts=(), ag_rate_max=AG_RATE_MAX, n_random=0, rng=None,
        ag_fixed=None):
    """Ag (exp, rate <= ag_rate_max) + sample model `code`, common phase. Best of the standard starts, `extra_starts`
    and n_random random starts. 'spread': range of rms and skew over the solutions within SYST_DCHI2 of the best.
    ag_fixed = {agx, agr, aga}: Ag held at these values (not fitted, not counted in k; its phase is the common phi).
    'seconds' and 'nfcn' (chi2 evaluations) record the cost of the fit."""
    t_start = time.perf_counter()
    nu0 = GAMMA_MU * d.B0
    lim = {"phi": (-360.0, 360.0), "agx": AG_PPM_RANGE, "agr": (0.0, ag_rate_max), "aga": (0.0, 0.1)}
    for i, ch in enumerate(code):
        lim.update({f"x{i}": (-20000.0, 5000.0), f"r{i}": (0.0, 200.0), f"a{i}": (0.0, 0.6)})
        if ch == "S":
            lim["beta" if code in SHARED_BETA else f"beta{i}"] = (0.3, 3.0)
        if ch == "J":
            lim[f"delta{i}"] = (0.0, 20.0)
    fit_ag = with_ag and ag_fixed is None

    def fcn(p):
        return chi2_of(d, sample_model(d, code, p) + ag_model(d, dict(p, **ag_fixed) if ag_fixed else p))

    all_starts = starts(code, std, nu0, phi0) + [dict(s) for s in extra_starts]
    if n_random:
        all_starts += random_starts(code, std, nu0, phi0, n_random, rng)
    best, sols, nfcn = None, [], 0
    for st in all_starts:
        if fit_ag:
            if "aga" not in st:
                st.update(ag_start)
            st["agr"] = min(st["agr"], 0.9 * ag_rate_max)
        else:
            st = {k: v for k, v in st.items() if not k.startswith("ag")}
        m = minuit(fcn, st, lim)
        nfcn += m.nfcn
        q = {n: float(m.values[n]) for n in m.parameters}
        sols.append((m.fval, moments(code, q, nu0), q.get("aga", ag_fixed["aga"] if ag_fixed else np.nan)))
        if best is None or m.fval < best.fval:
            best = m
    near = [s for s in sols if s[0] - best.fval <= SYST_DCHI2]
    rng_of = lambda key: (min(s[1][key] for s in near), max(s[1][key] for s in near))   # noqa: E731
    spread = dict(rms=rng_of("rms_ppm"), skew=rng_of("skew"), ag_amp=(min(s[2] for s in near), max(s[2] for s in near)),
                  n_near=len(near), n_starts=len(sols))
    p, e = canonical(code, {n: float(best.values[n]) for n in best.parameters},
                     {n: float(best.errors[n]) for n in best.parameters})
    k = len(best.parameters)
    n = 2 * len(d.t)
    at_lim = [q for q in best.parameters if q != "phi" and np.isfinite(lim[q][0])
              and min(abs(p[q] - lim[q][0]), abs(lim[q][1] - p[q])) < 1e-3 * max(e[q], 1e-9)]
    if ag_fixed:                                    # so ag_model(d, p) and the tables see the (fixed) Ag
        p.update(ag_fixed)
        e.update({q: 0.0 for q in ag_fixed})
    res = dict(code=code, p=p, e=e, chi2=best.fval, k=k, n=n, bic=best.fval + k * np.log(n), valid=best.valid,
               at_limit=at_lim, spread=spread, ag_fixed=bool(ag_fixed), seconds=time.perf_counter() - t_start,
               nfcn=nfcn, **moments(code, p, nu0))
    if with_ag:
        nu_ag = nu0 * (1 + p["agx"] * 1e-6)
        res.update(ag_ppm=p["agx"], ag_ppm_err=e["agx"], ag_hwhm=p["agr"] / (2 * np.pi * nu_ag) * 1e6,
                   ag_hwhm_err=e["agr"] / (2 * np.pi * nu_ag) * 1e6, ag_amp=p["aga"], ag_amp_err=e["aga"])
    return res


LINE_KEYS = ("x", "r", "a", "beta", "delta")


def canonical(code, p, e):
    """Lines of a model with one shape only (GG, GGG, SS, EEE, ...) ordered by position, low-field line first: a fit
    from a random start can return them in any order. Mixed models (GE, JG, ...) keep the order of their letters."""
    if len(code) == 1 or len(set(code)) != 1:
        return p, e
    order = np.argsort([p[f"x{i}"] for i in range(len(code))])

    def perm(dct):
        out = {k: v for k, v in dct.items() if not (k[-1].isdigit() and k.rstrip("0123456789") in LINE_KEYS)}
        for new, old in enumerate(order):
            for base in LINE_KEYS:
                if f"{base}{old}" in dct:
                    out[f"{base}{new}"] = dct[f"{base}{old}"]
        return out
    return perm(p), perm(e)


def moments(code, p, nu0):
    """Weights, mean, rms and skewness (ppm of gamma B0) of the sample field distribution. rms and skew only where
    defined (no Lorentzian or stretched component). J: arcsine of half-width Delta (variance Delta^2 / 2, no skew)."""
    a = np.array([p[f"a{i}"] for i in range(len(code))])
    w = a / a.sum()
    x = np.array([p[f"x{i}"] for i in range(len(code))])
    if any(ch in "ES" for ch in code):
        return dict(mean_ppm=float((w * x).sum()), rms_ppm=np.nan, skew=np.nan, w=w)
    var_k = []
    for i, ch in enumerate(code):
        v = (p[f"r{i}"] / (2 * np.pi) / nu0 * 1e6) ** 2
        if ch == "J":
            v += (p[f"delta{i}"] / nu0 * 1e6) ** 2 / 2
        var_k.append(v)
    var_k = np.array(var_k)
    m = (w * x).sum()
    var = (w * (var_k + (x - m) ** 2)).sum()
    mu3 = (w * ((x - m) ** 3 + 3 * (x - m) * var_k)).sum()
    return dict(mean_ppm=float(m), rms_ppm=float(np.sqrt(var)), skew=float(mu3 / var ** 1.5), w=w)


# ------------------------------------------------------------------------------------------------- per run
def prepare_run(num, cfg, pin_ppm):
    """Reduced data, standard-fit start values and Ag start of one run."""
    run = load_run(find_run_file(num, HERE, cfg["data"]["pattern"]))
    an = analyse(run, cfg, TFModel(cfg["model"]))
    an.run = an.spec = an.spec_fit = None           # raw histograms and spectra are not needed (and are large)
    std, ag0 = standard(an)
    return dict(an=an, d=an.data, std=std, ag_start=ag0 or dict(agx=pin_ppm, agr=1.0, aga=0.003),
                phi0=an.result.values["phi"])


def check_run(num, cfg, pin_ppm):
    """Every fit of one run (one process per run: fits of one run run one after the other).
    Check 1: Ag free (rate to AG_RATE_MAX), standard starts; Ag significance from refits without Ag.
    Checks 2, 3: GG first (Ag rate <= AG_RATE_MAX_SAMPLE, random starts); then, with AG_MODE = 'fixed_GG', every
    sample model with Ag held at GG's values ('capped': each model fits its own Ag, rate capped). Random starts are
    seeded by run and model (reproducible)."""
    t0 = time.perf_counter()
    prep = prepare_run(num, cfg, pin_ppm)
    d, std, ag_start, phi0 = prep["d"], prep["std"], prep["ag_start"], prep["phi0"]
    ag_fits = {c: fit(d, c, std, ag_start, phi0) for c in AG_MODELS}
    no_ag = {c: fit(d, c, std, ag_start, phi0, with_ag=False) for c in ("GG", "JG")}
    sig = {c: np.sqrt(max(no_ag[c]["chi2"] - ag_fits[c]["chi2"], 0.0)) for c in no_ag}

    def sample_fit(code, ag_fixed=None, extra=()):
        return fit(d, code, std, ag_start, phi0, extra_starts=extra, ag_rate_max=AG_RATE_MAX_SAMPLE,
                   n_random=N_RANDOM_STARTS if len(code) > 1 else 0,
                   rng=np.random.default_rng([num, MODELS.index(code)]), ag_fixed=ag_fixed)

    ag_source = sample_fit("GG")                                        # GG with its own (capped) Ag
    ag_fixed = {q: ag_source["p"][q] for q in ("agx", "agr", "aga")} if AG_MODE == "fixed_GG" else None
    models = {}
    for code in MODELS:
        extra = seeds_from(models["GGG"]["p"], code) if code in SEED_FROM_GGG and "GGG" in models else ()
        models[code] = sample_fit(code, ag_fixed, extra)
    fits = [(f"{c} (free Ag)", m) for c, m in ag_fits.items()] + [(f"{c} (no Ag)", m) for c, m in no_ag.items()]
    fits += [("GG (Ag source)", ag_source)] + list(models.items())
    slow = sorted(fits, key=lambda cm: -cm[1]["seconds"])[:3]
    print(f"run {num}  {d.B0:4.1f} T  done in {time.perf_counter() - t0:.0f} s; slowest: " + ", ".join(
        f"{c} {m['seconds']:.0f} s ({m['nfcn']} calls)" for c, m in slow), flush=True)
    return dict(an=prep["an"], d=d, std=std, models=models, ag_fits=ag_fits, no_ag=no_ag, ag_source=ag_source,
                ag_sig=sig["JG"], ag_sig_gg=sig["GG"], ag_detected=sig["JG"] >= AG_MIN_SIGMA,
                times={c: (m["seconds"], m["nfcn"]) for c, m in fits})


@contextlib.contextmanager
def keep_awake():
    """With KEEP_AWAKE on Windows: ask Windows not to sleep or turn the screen off (SetThreadExecutionState) until the
    block ends. Elsewhere, or with KEEP_AWAKE = False, nothing."""
    if not (KEEP_AWAKE and sys.platform == "win32"):
        yield
        return
    ES_CONTINUOUS, ES_SYSTEM_REQUIRED, ES_DISPLAY_REQUIRED = 0x80000000, 0x00000001, 0x00000002
    kernel32 = ctypes.windll.kernel32
    kernel32.SetThreadExecutionState(ES_CONTINUOUS | ES_SYSTEM_REQUIRED | ES_DISPLAY_REQUIRED)
    try:
        yield
    finally:
        kernel32.SetThreadExecutionState(ES_CONTINUOUS)


def run_all(cfg, pin_ppm):
    """check_run for every run, WORKERS runs at a time (one process each), or here if WORKERS = 1."""
    with keep_awake():
        if WORKERS <= 1:
            return [check_run(n, cfg, pin_ppm) for n in RUNS]
        with ProcessPoolExecutor(max_workers=min(WORKERS, len(RUNS))) as ex:
            return list(ex.map(check_run, RUNS, [cfg] * len(RUNS), [pin_ppm] * len(RUNS)))


# ------------------------------------------------------------------------------------------------- figures
def ag_mode_text():
    return ("Ag held at the GG fit's values" if AG_MODE == "fixed_GG"
            else f"Ag fitted, rate <= {AG_RATE_MAX_SAMPLE:g} /us")


def colours(n):
    return [plt.get_cmap("plasma")(x) for x in np.linspace(0.0, 0.78, max(n, 2))][:n]


def mark_focus(ax):
    ax.axvspan(FOCUS_T - 0.25, 9.75, color="0.92", zorder=0)


def fig_ag(rs, path):
    B = np.array([r["d"].B0 for r in rs])
    det = np.array([r["ag_detected"] for r in rs])
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.5), layout="constrained")
    a = ax[0, 0]
    for j, code in enumerate(AG_MODELS):
        y = np.array([r["ag_fits"][code]["ag_hwhm"] for r in rs])
        ye = np.array([r["ag_fits"][code]["ag_hwhm_err"] for r in rs])
        off = (j - 1) * 0.07
        a.errorbar(B[det] + off, y[det], ye[det], fmt="os^"[j], ms=6, capsize=3, color=f"C{j}",
                   label=f"Ag HWHM, sample model {code}")
        a.plot(B[~det] + off, y[~det], "os^"[j], ms=6, mfc="none", color="0.55")
    a.set_ylabel("Ag relative width, Lorentzian HWHM (ppm of B)")
    a.set_title(f"1. Ag width (open grey: Ag below {AG_MIN_SIGMA:g} sigma, not interpretable)", fontsize=9, loc="left")
    a.set_ylim(0, None)
    a = ax[0, 1]
    for j, (code, mk) in enumerate((("G", "o"), ("GG", "s"), ("GGG", "^"), ("JG", "D"))):
        y = np.array([r["models"][code]["rms_ppm"] for r in rs])
        lo = np.array([r["models"][code]["spread"]["rms"][0] for r in rs])
        hi = np.array([r["models"][code]["spread"]["rms"][1] for r in rs])
        a.errorbar(B + (j - 1.5) * 0.05, y, np.clip([y - lo, hi - y], 0, None), fmt=mk + "-", capsize=3,
                   label=f"sample rms, {code}" + (" (one line: poor fit)" if len(code) == 1 else ""))
    y = np.array([r["ag_fits"]["JG"]["ag_hwhm"] for r in rs])
    a.plot(B[det], y[det], "k*", ms=11, label="Ag HWHM (JG, free Ag)")
    a.set_yscale("log")
    a.set_ylabel("relative width (ppm of B)")
    a.set_title(f"sample rms (bars: spread over solutions within Δχ² {SYST_DCHI2:g}) vs Ag width", fontsize=9,
                loc="left")
    a = ax[1, 0]
    amp = np.array([r["ag_fits"]["JG"]["ag_amp"] for r in rs])
    ampe = np.array([r["ag_fits"]["JG"]["ag_amp_err"] for r in rs])
    a.errorbar(B, amp, ampe, fmt="o", capsize=3, label="Ag amplitude (JG fit, free Ag)")
    for b, r in zip(B, rs):
        a.annotate(f"{r['ag_sig']:.0f}σ", (b, r["ag_fits"]["JG"]["ag_amp"]), textcoords="offset points",
                   xytext=(6, -12), fontsize=8)
    a.set_yscale("log")
    a.set_ylim(1e-4, 0.1)
    a.set_ylabel("Ag amplitude A f_Ag")
    a.set_title("Ag amplitude and significance sqrt(chi2(no Ag) - chi2)", fontsize=9, loc="left")
    a = ax[1, 1]
    y = np.array([r["ag_fits"]["JG"]["ag_ppm"] for r in rs])
    ye = np.array([r["ag_fits"]["JG"]["ag_ppm_err"] for r in rs])
    a.errorbar(B[det], y[det], ye[det], fmt="o", capsize=3, label="detected")
    a.plot(B[~det], y[~det], "o", mfc="none", color="0.55", label="not detected")
    a.axhspan(*AG_PPM_RANGE, color="C0", alpha=0.05)
    a.set_ylabel("B_Ag / B0 - 1 (ppm)")
    a.set_title(f"Ag position against the header field (shaded: allowed {AG_PPM_RANGE[0]:g}-{AG_PPM_RANGE[1]:g})",
                fontsize=9, loc="left")
    for a in ax.flat:
        mark_focus(a)
        a.set_xlabel("B0 (T)")
        a.grid(alpha=0.3)
        a.legend(fontsize=8, frameon=False)
    fig.suptitle("alpha-RuCl3, HAL-9500, base temperature: is the field dependence of the width instrumental? "
                 f"(grey band: B0 >= {FOCUS_T:g} T)", fontsize=11)
    save(fig, path)


def fig_envelope(rs, path):
    B = np.array([r["d"].B0 for r in rs])
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.5), layout="constrained")
    a = ax[0, 0]
    cmap = plt.get_cmap("tab20")
    for j, code in enumerate(MODELS):
        y = [r["models"][code]["bic"] - min(m["bic"] for m in r["models"].values()) for r in rs]
        a.plot(B, np.maximum(y, 0.3), ("o-" if len(code) == 1 else "s--" if len(code) == 2 else "^-."),
               color=cmap(j), label=code)
    a.set_yscale("log")
    a.axhline(10, color="0.5", lw=0.8, ls=":")
    a.set_ylabel("BIC - best BIC   (0.3 = best)")
    a.set_title(f"2. sample models ({ag_mode_text()}, common phase): > 10 strongly disfavoured", fontsize=9, loc="left")
    a.legend(fontsize=7, ncol=4, frameon=False)
    a = ax[0, 1]
    SS = [r["models"]["SS"] for r in rs]
    for i, mk, lab in ((0, "o", "SS line 1 (low field)"), (1, "s", "SS line 2")):
        a.errorbar(B + (i - 0.5) * 0.06, [m["p"][f"beta{i}"] for m in SS], [m["e"][f"beta{i}"] for m in SS],
                   fmt=mk, capsize=3, label=lab)
    SSS = [r["models"]["SSS"] for r in rs]
    a.errorbar(B, [m["p"]["beta"] for m in SSS], [m["e"]["beta"] for m in SSS], fmt="k*", ms=11, capsize=3,
               label="SSS: one beta, three lines (main result)")
    a.plot(B, [r["models"]["S"]["p"]["beta0"] for r in rs], "x", color="0.5", label="S (one line: poor fit)")
    a.axhline(2, color="C2", ls="--", lw=1, label="2: Gaussian (static, dense)")
    a.axhline(1, color="C3", ls="--", lw=1, label="1: exponential (Lorentzian / dynamic)")
    a.set_ylim(0.2, 3.1)
    a.set_ylabel("stretch exponent beta")
    a.set_title("envelope exp(-(lambda t)^beta) per line", fontsize=9, loc="left")
    a = ax[1, 0]
    nu0 = GAMMA_MU * np.array([r["d"].B0 for r in rs])
    JG = [r["models"]["JG"] for r in rs]
    a.plot(B, [m["p"]["delta0"] / n * 1e6 for m, n in zip(JG, nu0)], "D-", label="JG horn half-width Delta")
    a.plot(B, [m["p"]["r0"] / (2 * np.pi) / n * 1e6 for m, n in zip(JG, nu0)], "d:", label="JG horn broadening (rms)")
    a.plot(B, [m["p"]["r1"] / (2 * np.pi) / n * 1e6 for m, n in zip(JG, nu0)], "o:", label="JG Gaussian line rms")
    a.plot(B, [abs(m["p"]["x1"] - m["p"]["x0"]) for m in JG], "s:", label="|JG Gaussian centre - J centre|")
    a.plot(B, [r["models"]["GG"]["rms_ppm"] for r in rs], "k*-", label="GG total rms")
    a.set_ylabel("ppm of B")
    a.set_title("double-horned (J0) fit", fontsize=9, loc="left")
    a = ax[1, 1]
    a.plot(B, [r["models"]["GG"]["w"][0] for r in rs], "o-", label="GG weight of the low-field line")
    a.plot(B, [r["models"]["JG"]["w"][1] for r in rs], "D:", label="JG weight of the Gaussian")
    for j, (code, mk) in enumerate((("GG", "s"), ("GGG", "^"))):
        y = np.array([r["models"][code]["skew"] for r in rs])
        lo = np.array([r["models"][code]["spread"]["skew"][0] for r in rs])
        hi = np.array([r["models"][code]["spread"]["skew"][1] for r in rs])
        a.errorbar(B + (j - 0.5) * 0.06, y, np.clip([y - lo, hi - y], 0, None), fmt=mk + "-", capsize=3,
                   label=f"skewness, {code} (bars: spread within Δχ² {SYST_DCHI2:g})")
    a.axhline(0, color="0.6", lw=0.8)
    a.set_title("3. asymmetry and minority fraction", fontsize=9, loc="left")
    for a in ax.flat:
        mark_focus(a)
        a.set_xlabel("B0 (T)")
        a.grid(alpha=0.3)
        if a is not ax[0, 0]:
            a.legend(fontsize=8, frameon=False)
    fig.suptitle("alpha-RuCl3, HAL-9500, base temperature: envelope and lineshape models", fontsize=11)
    save(fig, path)


def fig_lineshape(rs, path):
    fig, axes = plt.subplots(len(rs), 2, figsize=(13, 2.6 * len(rs) + 1), layout="constrained",
                             gridspec_kw={"width_ratios": [1.5, 1]}, squeeze=False)
    for (a, b), r, c in zip(axes, rs, colours(len(rs))):
        d, M = r["d"], r["models"]
        best = min(M, key=lambda q: M[q]["bic"])
        G = M["G"]
        phi = M[best]["p"]["phi"]
        y = d.z - ag_model(d, M[best]["p"])
        sc = 0.1 / d.B0
        sp = spectrum(d.t, y, d.nu_rrf, d.B0, SPEC_APOD, 17, phi, d.pack_us)
        k = (sp.dB_mT * sc >= SPEC_RANGE_PCT[0]) & (sp.dB_mT * sc <= SPEC_RANGE_PCT[1])
        a.plot(sp.dB_mT[k] * sc, sp.re[k], color=c, lw=2.0, alpha=0.6, label=f"data - Ag ({best})")
        shown = [("G", ":", "0.45"), ("GG", "-.", "C0"), ("JG", "--", "k"), ("GGG", (0, (1, 1)), "C2")]
        for code, ls, col in shown:
            zm = sample_model(d, code, M[code]["p"])
            sm = spectrum(d.t, zm, d.nu_rrf, d.B0, SPEC_APOD, 17, M[code]["p"]["phi"], d.pack_us)
            a.plot(sm.dB_mT[k] * sc, sm.re[k], ls=ls, color=col, lw=1.2,
                   label=f"{code}  (chi2 - best = {M[code]['chi2'] - M[best]['chi2']:.0f})")
        a.axhline(0, color="0.8", lw=0.6)
        a.set_xlim(SPEC_RANGE_PCT)
        a.set_title(f"{d.B0:g} T, {fmt_T(d.T)} (run {d.run}): Re FFT ({SPEC_APOD} apod.); GG skew "
                    f"{M['GG']['skew']:+.2f}, GGG skew {M['GGG']['skew']:+.2f}", fontsize=9, loc="left")
        a.legend(fontsize=7, frameon=False, loc="upper left")
        a.grid(alpha=0.3)
        # complex envelope, demodulated at the G centre, best-model phase removed
        dnu = GAMMA_MU * d.B0 * (1 + G["p"]["x0"] * 1e-6) - d.nu_rrf
        rot = np.exp(-1j * (2 * np.pi * dnu * d.t + np.deg2rad(phi))) / dirichlet(dnu, d.n_pack, d.bin_us)
        nb = max(1, int(round(ENV_BIN_ns / (d.pack_us * 1e3))))
        m = len(d.t) // nb * nb
        tb = d.t[:m].reshape(-1, nb).mean(1)
        e = (y * rot)[:m].reshape(-1, nb).mean(1)
        kk = (tb >= ENV_RANGE_us[0]) & (tb <= ENV_RANGE_us[1])
        b.plot(tb[kk], e.real[kk], "o", ms=2.2, color=c, alpha=0.6, label="Re")
        b.plot(tb[kk], e.imag[kk], "o", ms=2.2, color="C0", alpha=0.6, label="Im")
        tt = d.t <= ENV_RANGE_us[1]
        for code, ls, col in (("G", ":", "0.3"), ("JG", "--", "k"), ("GG", "-.", "C1")):
            em = sample_model(d, code, M[code]["p"]) * rot
            b.plot(d.t[tt], em.real[tt], ls=ls, color=col, lw=1.1)
            b.plot(d.t[tt], em.imag[tt], ls=ls, color=col, lw=1.1, label=code)
        b.axhline(0, color="0.7", lw=0.6)
        b.set_xlim(ENV_RANGE_us)
        b.set_title("envelope at the G centre (Im = 0 if symmetric)", fontsize=9, loc="left")
        b.legend(fontsize=7, frameon=False, ncol=2)
        b.grid(alpha=0.3)
    axes[-1, 0].set_xlabel(r"$B / B_0 - 1$ (%),  $B_0$ = header field")
    axes[-1, 1].set_xlabel("t (us)")
    fig.suptitle("alpha-RuCl3, HAL-9500, base temperature: sample lineshape (Ag subtracted) and complex envelope",
                 fontsize=11)
    save(fig, path)


def save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=130)
    print("saved", path)
    if not SHOW:
        plt.close(fig)


# ------------------------------------------------------------------------------------------------- tables
def print_tables(rs):
    print(f"\n=== 1. Ag line (joint fits, Ag rate free to {AG_RATE_MAX:g} /us; HWHM and position in ppm of B0)")
    print(" run     B0   sig(JG) sig(GG)  " + "".join(f"{'HWHM ' + c:>16s}" for c in AG_MODELS)
          + "     pos (JG)        amp (JG)")
    for r in rs:
        M = r["ag_fits"]
        print(f"{r['d'].run}  {r['d'].B0:4.1f}   {r['ag_sig']:5.1f}  {r['ag_sig_gg']:5.1f}   " + "".join(
            f"{M[c]['ag_hwhm']:7.0f} +- {M[c]['ag_hwhm_err']:4.0f}" + ("*" if "agr" in M[c]["at_limit"] else " ")
            for c in AG_MODELS)
            + f"  {M['JG']['ag_ppm']:+6.0f} +- {M['JG']['ag_ppm_err']:3.0f}   {M['JG']['ag_amp']:.4f} +- "
              f"{M['JG']['ag_amp_err']:.4f}" + ("" if r["ag_detected"] else "   (not detected)"))
    print(f"\n=== 2. sample models ({ag_mode_text()}, best of {N_RANDOM_STARTS} random + standard starts): "
          "chi2 - best chi2  [BIC - best BIC]   (* = a parameter at a bound)")
    print(" Ag held at (from GG):  " + "   ".join(
        f"{r['d'].run}: {r['ag_source']['p']['agx']:+.0f} ppm, {r['ag_source']['p']['agr']:.2f} /us, "
        f"{r['ag_source']['p']['aga']:.4f}" for r in rs) if AG_MODE == "fixed_GG" else "")
    print(" run     B0  " + "".join(f"{c:>15s}" for c in MODELS))
    for r in rs:
        cb = min(m["chi2"] for m in r["models"].values())
        bb = min(m["bic"] for m in r["models"].values())
        print(f"{r['d'].run}  {r['d'].B0:4.1f}  " + "".join(
            f"{r['models'][c]['chi2'] - cb:7.0f} [{r['models'][c]['bic'] - bb:5.0f}]"
            + ("*" if r["models"][c]["at_limit"] else " ") for c in MODELS))
    print("\n=== 2./3. details (ppm of gamma B0)")
    print(" run     B0 |  S beta | SSS beta (chi2 - GGG) | SS beta1, beta2   |  GG: x1, x2 (w1)   rms  skew |"
          " GGG rms skew | JG: xJ   Delta  rmsJ | xG   rmsG  wG | rms")
    for r in rs:
        d, M = r["d"], r["models"]
        nu0 = GAMMA_MU * d.B0
        pp = lambda v: v / nu0 * 1e6                       # noqa: E731  MHz -> ppm
        S, SS, GG, GGG, JG, SSS = M["S"], M["SS"], M["GG"], M["GGG"], M["JG"], M["SSS"]
        print(f"{d.run}  {d.B0:4.1f} | {S['p']['beta0']:5.2f}   | {SSS['p']['beta']:4.2f}+-{SSS['e']['beta']:.2f} "
              f"({SSS['chi2'] - GGG['chi2']:+6.1f})   | {SS['p']['beta0']:4.2f}+-{SS['e']['beta0']:.2f}, "
              f"{SS['p']['beta1']:4.2f}+-{SS['e']['beta1']:.2f} | {GG['p']['x0']:+6.0f}, {GG['p']['x1']:+6.0f} "
              f"({GG['w'][0]:.2f}) {GG['rms_ppm']:5.0f} {GG['skew']:+.2f} | {GGG['rms_ppm']:5.0f} {GGG['skew']:+.2f}"
              f" | {JG['p']['x0']:+6.0f} {pp(JG['p']['delta0']):5.0f} {pp(JG['p']['r0'] / 2 / np.pi):5.0f}"
              f" | {JG['p']['x1']:+6.0f} {pp(JG['p']['r1'] / 2 / np.pi):5.0f} {JG['w'][1]:.2f} | {JG['rms_ppm']:5.0f}")
    print(f"\n=== 2./3. robustness: range of rms and skewness over the solutions within dchi2 <= {SYST_DCHI2:g} of the "
          "best (n = solutions within / starts), and the Ag amplitude range over them")
    print(" run     B0 | " + " | ".join(f"{c}: rms range      skew range     n     Ag amp" for c in ("GG", "GGG")))
    for r in rs:
        parts = []
        for c in ("GG", "GGG"):
            s = r["models"][c]["spread"]
            parts.append(f"{c}: {s['rms'][0]:5.0f}-{s['rms'][1]:5.0f}  {s['skew'][0]:+.2f} to {s['skew'][1]:+.2f}  "
                         f"{s['n_near']:2d}/{s['n_starts']:2d}  {s['ag_amp'][0]:.4f}-{s['ag_amp'][1]:.4f}")
        print(f"{r['d'].run}  {r['d'].B0:4.1f} | " + " | ".join(parts))


def write_csv(rs, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for r in rs:
        d = r["d"]
        for tag, group in (("", r["models"]), ("_freeAg", r["ag_fits"]), ("_noAg", r["no_ag"])):
            for code, m in group.items():
                s = m["spread"]
                row = dict(run=d.run, B0_T=d.B0, T_K=d.T, model=code + tag, chi2=m["chi2"], n=m["n"], k=m["k"],
                           bic=m["bic"], valid=m["valid"], mean_ppm=m["mean_ppm"], rms_ppm=m["rms_ppm"],
                           skew=m["skew"], rms_lo=s["rms"][0], rms_hi=s["rms"][1], skew_lo=s["skew"][0],
                           skew_hi=s["skew"][1], n_near=s["n_near"], n_starts=s["n_starts"], ag_sigma=r["ag_sig"],
                           at_limit=" ".join(m["at_limit"]))
                for q in ("ag_ppm", "ag_ppm_err", "ag_hwhm", "ag_hwhm_err", "ag_amp", "ag_amp_err"):
                    row[q] = m.get(q, "")
                for q, v in m["p"].items():
                    row[q], row[q + "_err"] = v, m["e"][q]
                rows.append(row)
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, keys)
        w.writeheader()
        w.writerows(rows)
    print("saved", path)


def main():
    t_start = time.time()
    cfg = load_config(HERE / CONFIG)
    pin = float(np.mean(cfg["rrf"]["offset_ppm"])) if isinstance(cfg["rrf"]["offset_ppm"], (int, float)) else 690.0
    if REFIT or not CACHE.exists():
        rs = run_all(cfg, pin)
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        with open(CACHE, "wb") as f:
            pickle.dump(rs, f)
        print("saved", CACHE)
    else:
        with open(CACHE, "rb") as f:
            rs = pickle.load(f)
        print(f"loaded the fits from {CACHE} (REFIT = False): tables and figures only")
    rs.sort(key=lambda r: r["d"].B0)
    print_tables(rs)
    write_csv(rs, HERE / "results" / "checks.csv")
    fig_ag(rs, HERE / "figures" / "checks_ag.png")
    fig_envelope(rs, HERE / "figures" / "checks_envelope.png")
    fig_lineshape(rs, HERE / "figures" / "checks_lineshape.png")
    print(f"done in {time.time() - t_start:.0f} s")
    if SHOW:
        plt.show()


if __name__ == "__main__":
    main()
