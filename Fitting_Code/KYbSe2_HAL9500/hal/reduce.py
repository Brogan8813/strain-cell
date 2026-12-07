"""Single-histogram reduction of every detector:  a_d(t) = (N_d(t) - b_d) e^{t/tau} / N0_d - 1,  Poisson errors.

    b_d   mean counts per raw bin before t0 (bins 10%..90% of t0, clear of the histogram start and of t0)
    N0_d  mean of (N_d - b_d) e^{t/tau} over the first good points, lo .. lo + n0_window (an average, not one bin:
          a single bin has ~18% Poisson noise and still contains the oscillation)
t is measured from each detector's t0 bin (header 'Time Zero Bin'), at the centres of the packed bins."""
import numpy as np

from . import TAU_MU


def pack(x, n):
    m = len(x) // n * n
    return x[:m].reshape(-1, n).sum(axis=1)


def reduce_run(run, dets, window, packing, n0_window):
    """(t in us, {det: (a, sigma)}) on window = (lo, hi), every detector on the same time grid."""
    lo, hi = window
    out, t_keep = {}, None
    for d in dets:
        if d not in run["hists"]:
            continue
        h = run["hists"][d]
        t0 = run["t0"].get(d, float(np.argmax(h)))
        b = h[int(0.1 * t0):int(0.9 * t0)].mean() if t0 > 50 else 0.0
        raw = pack(h[int(round(t0)):], packing)
        t = (np.arange(len(raw)) + 0.5) * packing * run["res"] * 1e-3
        e = np.exp(t / TAU_MU)
        y = (raw - b * packing) * e
        N0 = y[(t >= lo) & (t <= lo + n0_window)].mean()
        m = (t >= lo) & (t <= hi)
        out[d] = (y[m] / N0 - 1.0, np.sqrt(np.maximum(raw[m], 1.0)) * e[m] / N0)
        if t_keep is None or m.sum() < len(t_keep):
            t_keep = t[m]
    n = len(t_keep)
    return t_keep, {d: (a[:n], s[:n]) for d, (a, s) in out.items()}
