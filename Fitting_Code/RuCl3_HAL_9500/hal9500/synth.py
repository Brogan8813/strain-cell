"""Synthetic HAL-9500 runs with known parameters, in the same Run structure the reader returns.

Counts are generated in the LAB frame, bin by bin (24.4 ps), for each of the 8 counters with its own t0,
N0, background, asymmetry and phase, then Poisson-sampled. The whole chain (background, N0, asymmetry, RRF,
packing, detector combination, fit) is therefore tested against the truth, including the
counter-rotating image and the packing transfer function, which the RRF model treats approximately or analytically.
"""
from __future__ import annotations

import numpy as np

from . import TAU_MU
from .io import Detector, Run
from .model import TFModel

# Defaults close to KYbSe2 run 1768 (musrfit file): per-counter asymmetry, Ag phase, header t0
DET_NAMES = [f"F{i}" for i in range(1, 9)]
DET_A = [0.288, 0.349, 0.325, 0.326, 0.289, 0.259, 0.201, 0.264]
DET_PHASE = [-76.2, -158.3, -182.1, -266.0, -275.7, -316.7, -1.6, -47.5]
DET_T0 = [20067.0, 20052.0, 20035.0, 20043.0, 20054.0, 20054.0, 20051.0, 20036.0]


def synthetic_run(model: TFModel, p_true: dict, *, B0=6.5, run=1, T=1.0, n0=33.0, bkg=0.047,
                  det_phase=None, det_A=None, det_t0=None, nbins=409601, lgb=409190, bin_ns=0.0244140625,
                  seed=0, noiseless=False) -> Run:
    """p_true: model parameters by name (A is ignored: each counter gets det_A[i]; phi is added to det_phase).
    Returns a Run with an MV junk histogram plus F1..F8."""
    rng = np.random.default_rng(seed)
    det_phase = DET_PHASE if det_phase is None else det_phase
    det_A = DET_A if det_A is None else det_A
    det_t0 = DET_T0 if det_t0 is None else det_t0
    bins = np.arange(nbins, dtype=float)
    dets = [Detector("MV", 1, 20097.0, 20107, lgb, True, rng.poisson(5.0, nbins).astype(float))]
    for i, name in enumerate(DET_NAMES):
        p = np.array([p_true[n] for n in model.names], dtype=float)
        p[model.idx["A"]] = det_A[i]
        t = (bins - det_t0[i]) * bin_ns * 1e-3
        after = t >= 0
        mu = np.full(nbins, bkg)
        ta = t[after]
        mu[after] += n0 * np.exp(-ta / TAU_MU) * (1 + model.lab(p, ta, np.deg2rad(det_phase[i])))
        counts = mu if noiseless else rng.poisson(mu).astype(float)
        dets.append(Detector(name, i + 2, det_t0[i], int(det_t0[i]) + 200, lgb, False, counts))
    return Run(path=f"<synthetic {run}>", run=run, title=f"synthetic, {T} K, {B0} T", sample="synthetic",
               T=T, T_err=0.0, B0=B0, bin_ns=bin_ns, start="", stop="", detectors=dets, info={})
