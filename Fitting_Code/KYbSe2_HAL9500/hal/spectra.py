"""Spectra, for display only: line positions, widths, fractions and phases always come from the time-domain fit
(model.py). Every spectrum of the data is shown with the fitted model processed in exactly the same way.

kind "re"   phase-corrected real FFT: each detector's transform is rotated by the phase of its fitted Ag line and
            the real part taken (WiMDA's phase-corrected cosine transform, Lancaster et al.; KV3Sb5 Ext. Data
            Fig. 9). A line in phase with Ag is a symmetric absorption peak at its field; the spectrum is linear,
            so the fit splits exactly into its components. Lines with a phase offset psi from Ag (all the KYbSe2
            sample lines, -20..-50 deg) come out skewed: their maximum lies on the low-field side of the centre.
kind "mag"  |FFT| (old plot_musr.py): independent of phases, but overlapping lines interfere and the noise adds a
            positive floor.
kind "power" |FFT|^2 (musrview's "power"): as "mag", squared: tall peaks stand out further above the noise floor.
Detectors are combined with weights A_d (fitted total amplitude of detector d): S = sum_d A_d S_d / sum_d A_d^2
("re", "mag"), S = sum_d A_d^2 S_d / sum_d A_d^4 ("power"); a signal A_d u(t) in every detector gives the spectrum of
u, so spectra are per unit of each run's total fitted signal (squared for "power").
Time origin t = 0 is the muon arrival (t0), so the phases agree with the fit.
peak_positions: the maxima read from the power spectrum (the same places as in |FFT|), with their noise spread."""
import numpy as np
from scipy.signal import find_peaks

from . import AG_ZONE, GAMMA_G, TAU_MU

APODS = ("none", "weak", "medium", "strong")
PAD_TOL = 0.005      # zero padding: smallest factor whose interpolated spectrum is within 0.5% of the highest peak


def apodisation(n, kind):
    """musrfit's apodisation window (PFourier::ApodizeData): polynomial in (i/n)^2, from 1 to ~0 over the window."""
    if kind == "none":
        return np.ones(n)
    if kind == "weak":
        cw = (0.384093, -0.087577, 0.703484)
        c = [sum(cw), -(cw[1] + 2 * cw[2]), cw[2]]
    elif kind == "medium":
        cm = (0.152442, -0.136176, 0.983734)
        c = [sum(cm), -(cm[1] + 2 * cm[2]), cm[2]]
    elif kind == "strong":
        cs = (0.045335, 0.554883, 0.399782)
        c = [sum(cs), -2 * (cs[1] + 2 * cs[2]), cs[1] + 6 * cs[2], -4 * cs[2], cs[2]]
    else:
        raise ValueError(f"apodisation {kind!r}")
    x = np.arange(n) / n
    return sum(cj * x ** (2 * j) for j, cj in enumerate(c))


def ft(t, y, tmax, apod, n, sel=slice(None)):
    """Fourier transform of y(t) (last axis) over t <= tmax, apodised, zero padded to n points:
    F(f) = dt sum_k w_k y_k exp(-2 pi i f t_k), phase referenced to t = 0.
    sel: the frequency bins returned (default all). Returns f (MHz), F."""
    m = t <= tmax + 1e-12
    tt = t[m]
    dt = tt[1] - tt[0]
    f = np.fft.rfftfreq(n, dt)[sel]
    F = np.fft.rfft(y[..., m] * apodisation(int(m.sum()), apod), n, axis=-1)[..., sel]
    return f, F * dt * np.exp(-2j * np.pi * f * tt[0])


def nfft(t, tmax, pad):
    """FFT length: pad x the number of points in the window, rounded up to a power of 2."""
    return 1 << int(np.ceil(np.log2(pad * np.sum(t <= tmax + 1e-12))))


def zmat(fit, dets):
    """(detectors, components) complex amplitudes: component j in detector d is Re[z e^{(2 pi i f_j - lam_j) t}]."""
    return np.array([[complex(*c) for c in fit["z"][str(d)]] for d in dets])


def component_signals(t, fit, dets):
    """(detectors, components, points): the fitted oscillation of every component."""
    s = 2j * np.pi * np.array(fit["f"]) - np.array(fit["lam"])
    return np.real(zmat(fit, dets)[:, :, None] * np.exp(s[None, :, None] * t[None, None, :]))


def nuisance(t, fit, dets):
    """(detectors, points): the fitted constant + exp((t - t_end)/tau) terms."""
    nu = np.array([fit["nuis"][str(d)] for d in dets])
    return nu[:, [0]] + nu[:, [1]] * np.exp((t - fit["window"][1]) / TAU_MU)[None, :]


def det_spec(F, rot, kind):
    """Spectrum of one detector's transform F (rot = exp(-i phi_Ag), used by "re" only)."""
    if kind == "re":
        return (F * rot).real
    if kind == "mag":
        return np.abs(F)
    if kind == "power":
        return np.abs(F) ** 2
    raise ValueError(f"spectrum kind {kind!r}")


def _combine(S, A, kind):
    """Detector spectra S (detectors first) combined: sum_d A_d^p S_d / sum_d A_d^2p, p = 2 for power, else 1."""
    p = 2 if kind == "power" else 1
    return np.tensordot(A ** p, S, axes=(0, 0)) / np.sum(A ** (2 * p))


def combine_ft(t, Y, rot, A, kind, tmax, apod, n, sel=slice(None)):
    """Spectrum of the signals Y (detectors, ..., points), detectors combined (one at a time: long transforms);
    sel: the frequency bins returned (default all)."""
    p = 2 if kind == "power" else 1
    acc = 0.0
    for y, r, a in zip(Y, rot, A):
        f, F = ft(t, y, tmax, apod, n, sel)
        acc = acc + a ** p * det_spec(F, r, kind)
    return f, acc / np.sum(A ** (2 * p))


def detector_weights(fit, dets):
    z = zmat(fit, dets)
    return np.abs(z).sum(1), np.conj(z[:, 0]) / np.abs(z[:, 0])     # A_d, exp(-i phi_Ag,d)


def run_spectrum(run, fit, kind, win, subtract=()):
    """Spectrum of one run with win = {'tmax', 'apod', 'pad'} (from the first data point).
    subtract: roles ('Ag', 'bkg') whose fitted signal is removed from the data before the transform.
    Returns {'B' (G), 'data', 'model' (remaining components, same processing), 'comps' ('re' only: one spectrum per
    remaining component, they add up to 'model'), 'keep' (their indices)}."""
    dets = sorted(run["data"])
    t = run["t"]
    C = component_signals(t, fit, dets)
    keep = [i for i, role in enumerate(fit["role"]) if role not in subtract]
    drop = [i for i in range(C.shape[1]) if i not in keep]
    Y = np.array([run["data"][d][0] for d in dets]) - nuisance(t, fit, dets) - C[:, drop, :].sum(1)
    A, rot = detector_weights(fit, dets)
    n = nfft(t, win["tmax"], win["pad"])
    f, data = combine_ft(t, Y, rot, A, kind, win["tmax"], win["apod"], n)
    if kind == "re":
        comps = np.array([combine_ft(t, C[:, i, :], rot, A, "re", win["tmax"], win["apod"], n)[1] for i in keep])
        model = comps.sum(0)
    else:
        comps = None
        model = combine_ft(t, C[:, keep, :].sum(1), rot, A, kind, win["tmax"], win["apod"], n)[1]
    return {"B": f / GAMMA_G, "data": data, "model": model, "comps": comps, "keep": keep}


def ag_halfwidth(B0, win):
    """G: half width of the Ag peak in the spectra: the Ag-like background zone AG_ZONE * B0 or the window's
    resolution 2 / (window length * gamma), whichever is larger."""
    return max(AG_ZONE * B0, 2.0 / ((win["tmax"] - win["tmin"]) * GAMMA_G))


def peak_shape(B, S, k, stop_lo=-1, stop_hi=None):
    """The peak of S(B) at sample k: [position, B at half height below, B at half height above]. Position: vertex of
    the parabola through k and its neighbours. Half height: half the vertex height, crossed (linear interpolation)
    walking out from k, stopping at samples stop_lo / stop_hi (neighbouring peaks), the ends, or a sample taller than
    the peak; a side that does not fall to half height before that mirrors the other side (both: nan)."""
    stop_hi = len(S) if stop_hi is None else stop_hi
    pos, top = B[k], S[k]
    if 0 < k < len(S) - 1:
        y0, y1, y2 = S[k - 1], S[k], S[k + 1]
        c = y0 - 2 * y1 + y2
        d = 0.5 * (y0 - y2) / c if c else 0.0
        pos, top = B[k] + d * 0.5 * (B[k + 1] - B[k - 1]), y1 - 0.25 * (y0 - y2) * d
    half = 0.5 * top
    sides = []
    for step, stop in ((-1, stop_lo), (1, stop_hi)):
        j, x = k, np.nan
        while j + step != stop and 0 <= j + step < len(S) and S[j + step] <= S[k]:
            if S[j + step] <= half:
                x = B[j] + (B[j + step] - B[j]) * (S[j] - half) / (S[j] - S[j + step])
                break
            j += step
        sides.append(x)
    lo, hi = sides
    lo = 2 * pos - hi if np.isnan(lo) else lo
    hi = 2 * pos - lo if np.isnan(hi) else hi
    return np.array([pos, lo, hi])


def read_peaks(B, S, lo, hi, n):
    """The n most prominent local maxima of the spectrum S(B) with lo < B < hi, lowest field first, as peak_shape rows
    (each half-height walk stops at the neighbouring peaks); nan rows where fewer than n are found. Prominence (height
    above the higher of the minima that separate a maximum from taller ones) picks peaks, not ripples on them."""
    idx = np.flatnonzero((B > lo) & (B < hi))
    pk, prop = find_peaks(S[idx], prominence=0)
    ks = np.sort(idx[pk[np.argsort(prop["prominences"])[::-1][:n]]])
    out = [peak_shape(B, S, k, ks[m - 1] if m else -1, ks[m + 1] if m + 1 < len(ks) else len(S))
           for m, k in enumerate(ks)]
    return np.array(out + [[np.nan] * 3] * (n - len(out))).reshape(n, 3)


def read_ag(B, S, B_ag, d_ag):
    """The Ag peak: the highest sample within d_ag of the fitted Ag line, as a peak_shape row."""
    idx = np.flatnonzero(np.abs(B - B_ag) < d_ag)
    return peak_shape(B, S, idx[np.argmax(S[idx])]) if len(idx) else np.full(3, np.nan)


def peak_positions(run, fit, win, nsim, seed=0):
    """Peaks read from the raw power spectrum of one run (nothing subtracted, as plotted): the Ag peak, then as many
    maxima beyond it (up to 3 half widths past the outermost fitted line) as the fit has sample lines. Each row:
    [position, half height below, half height above] (G). The FWHM is taken on the power spectrum: for one line it is
    the usual Lorentzian width lambda / (pi gamma), broadened by the window's resolution (the Ag peak's FWHM).
    'data': read from the data; 'model': from the fit processed identically (no noise); 'sim' (nsim, rows, 3): from
    the fit plus Gaussian noise of the data's size (the Poisson errors of a(t)), so their spread is the reading's
    error; 'lines': the fit's sample-line indices, in order."""
    lines = [i for i, role in enumerate(fit["role"]) if role.startswith("line")]
    B_ag, d_ag = fit["B"][0], ag_halfwidth(run["B0"], win)
    lo = B_ag + d_ag
    hi = max([fit["B"][i] + 3 * fit["lam"][i] / (2 * np.pi * GAMMA_G) for i in lines], default=lo)
    sp = run_spectrum(run, fit, "power", win)
    reg = np.flatnonzero((sp["B"] > B_ag - 2 * d_ag) & (sp["B"] < 2 * hi - B_ag))   # room for the half heights
    sel = slice(reg[0], reg[-1] + 1)                                                  # only the bins read here
    B = sp["B"][sel]

    def read(S):
        return np.vstack([read_ag(B, S, B_ag, d_ag), read_peaks(B, S, lo, hi, len(lines))])

    dets = sorted(run["data"])
    m = run["t"] <= win["tmax"] + 1e-12
    t = run["t"][m]
    Y = component_signals(t, fit, dets).sum(1)
    sig = np.array([run["data"][d][1] for d in dets])[:, m]
    A, rot = detector_weights(fit, dets)
    n = nfft(t, win["tmax"], win["pad"])
    rng = np.random.default_rng(seed)
    sim = []
    for c in range(0, nsim, 50):                           # 50 simulations per batch of transforms
        Ys = Y[:, None, :] + sig[:, None, :] * rng.standard_normal((len(dets), min(50, nsim - c), t.size))
        sim += [read(s) for s in combine_ft(t, Ys, rot, A, "power", win["tmax"], win["apod"], n, sel)[1]]
    return {"data": read(sp["data"][sel]), "model": read(sp["model"][sel]), "sim": np.array(sim), "lines": lines}


def exact_ft(fit, dets, keep, f, tmin):
    """(detectors, len(f)): transform of the kept fitted components from tmin to infinity (no window, no noise),
    the spectrum a windowed FFT tries to estimate. Re[z e^{s t}]: 0.5 z e^{(s - iW) tmin} / (iW - s) + c.c. term."""
    z = zmat(fit, dets)[:, keep]
    s = (2j * np.pi * np.array(fit["f"]) - np.array(fit["lam"]))[keep]
    iW = 2j * np.pi * np.asarray(f)
    F = 0
    for zz, ss in ((z, s), (np.conj(z), np.conj(s))):
        F = F + 0.5 * zz @ (np.exp((ss[:, None] - iW[None, :]) * tmin) / (iW[None, :] - ss[:, None]))
    return F


def choose_window(runs, fits, kinds, subtract, rel_range, tmin, log=print):
    """FFT window (tmin..tmax), apodisation and zero padding from the fitted lines of every run.
    For each candidate (tmax, apodisation) the expected error of the plotted spectrum is
        bias^2  = | s * spectrum of the noise-free fit in that window - exact infinite-window spectrum |^2
        noise^2 = s^2 * counting-noise variance (Poisson errors of a(t), same window and weights; to first order in
                  the noise for |FFT| and power: var |F| = E|dF|^2 / 2, var |F|^2 = 2 |F|^2 E|dF|^2)
    over B_Ag * (1 + rel_range), relative to the exact spectrum, s the best overall scale; summed over runs and
    spectrum kinds. Short windows truncate and broaden the lines, long ones add noise after the lines have decayed.
    Padding: the smallest factor whose (linearly interpolated) spectrum is within PAD_TOL of a finely sampled one."""
    tmaxs = np.round(np.geomspace(0.02, 1.0, 26), 4)
    err = {a: np.zeros(len(tmaxs)) for a in APODS}
    parts = {a: np.zeros((len(tmaxs), 2)) for a in APODS}
    keepers = []
    for run in runs:
        fit = fits[run["run"]]
        dets, t = sorted(run["data"]), run["t"]
        sig = np.array([run["data"][d][1] for d in dets])
        dt = t[1] - t[0]
        N = 1 << int(np.ceil(np.log2(8.0 / dt)))
        f = np.fft.rfftfreq(N, dt)
        B, Bag = f / GAMMA_G, fit["B"][0]
        reg = (B >= Bag * (1 + rel_range[0])) & (B <= Bag * (1 + rel_range[1]))
        if "Ag" not in subtract:
            reg &= np.abs(B - Bag) > AG_ZONE * run["B0"]
        keep = [i for i, role in enumerate(fit["role"]) if role not in subtract]
        A, rot = detector_weights(fit, dets)
        Finf = exact_ft(fit, dets, keep, f[reg], tmin)
        target = {k: _combine(det_spec(Finf, rot[:, None], k), A, k) for k in kinds}
        Y = component_signals(t, fit, dets)[:, keep, :].sum(1)
        keepers.append((fit, t, Y, A, rot))
        for ap in APODS:
            for j, tm in enumerate(tmaxs):
                m = t <= tm + 1e-12
                F = ft(t, Y, tm, ap, N)[1][:, reg]
                w = apodisation(int(m.sum()), ap)
                v = np.sum((w * sig[:, m] * dt) ** 2, axis=1)               # E|dF_d|^2, per detector
                for kind in kinds:
                    S = _combine(det_spec(F, rot[:, None], kind), A, kind)
                    if kind == "power":                                     # summed over the region
                        nvar = np.sum(A ** 4 * 2 * v * np.sum(np.abs(F) ** 2, axis=1)) / np.sum(A ** 4) ** 2
                    else:
                        nvar = reg.sum() * np.sum(A ** 2 * 0.5 * v) / np.sum(A ** 2) ** 2
                    T_ = target[kind]
                    norm = np.sum(T_ ** 2)
                    s = np.sum(S * T_) / (np.sum(S ** 2) + nvar)
                    b2, n2 = np.sum((s * S - T_) ** 2) / norm, s ** 2 * nvar / norm
                    err[ap][j] += b2 + n2
                    parts[ap][j] += (b2, n2)
    ap = min(APODS, key=lambda a: err[a].min())
    j = int(np.argmin(err[ap]))
    tmax = float(tmaxs[j])
    nrm = len(runs) * len(kinds)
    log(f"spectra: window {tmin:g}-{tmax:g} us, {ap} apodisation (expected relative error per spectrum "
        f"{err[ap][j] / nrm:.3f}: bias {parts[ap][j][0] / nrm:.3f}, noise {parts[ap][j][1] / nrm:.3f})")
    pads = [1, 2, 4, 8, 16, 32, 64, 128]
    perr = np.zeros(len(pads))
    for fit, t, Y, A, rot in keepers:
        Bag = fit["B"][0]
        for kind in kinds:
            f, S = combine_ft(t, Y, rot, A, kind, tmax, ap, nfft(t, tmax, 256))
            m = (f / GAMMA_G >= Bag * (1 + rel_range[0])) & (f / GAMMA_G <= Bag * (1 + rel_range[1]))
            fr, Sr = f[m], S[m]
            for i, p in enumerate(pads):
                f2, S2 = combine_ft(t, Y, rot, A, kind, tmax, ap, nfft(t, tmax, p))
                perr[i] = max(perr[i], np.max(np.abs(np.interp(fr, f2, S2) - Sr)) / np.max(np.abs(Sr)))
    pad = next((p for p, e in zip(pads, perr) if e < PAD_TOL), pads[-1])
    log(f"spectra: zero padding x{pad} (max interpolation error {100 * perr[pads.index(pad)]:.2f}% of the highest "
        f"peak; without padding {100 * perr[0]:.1f}%)")
    return {"tmin": float(tmin), "tmax": tmax, "apod": ap, "pad": pad}
