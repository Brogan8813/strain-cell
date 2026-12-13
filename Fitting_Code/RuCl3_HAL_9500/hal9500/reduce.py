"""Histograms -> per-detector asymmetry -> rotating reference frame (RRF) -> detector-combined complex signal.

Physics and statistics assumed here
-----------------------------------
* Counts of positron detector i (TF geometry: B along the beam, spin rotated perpendicular to it, F1..F8
  in a ring around the field axis, so each sees the precession with its own geometric phase phi_i):
      N_i(t) = N0_i exp(-t/tau_mu) [1 + a_i(t)] + B_i ,   a_i(t) = A_i P(t, phi_i).
* B_i is flat: positrons uncorrelated with the stopped muon (continuous beam). It is the mean of the
  pre-t0 bins [bkg_first_bin, t0 - bkg_gap_bins), where no correlated positron can arrive.
* N0_i is the Poisson maximum-likelihood value of N0 exp(-t/tau) + B_i with the oscillation neglected.
  Over ~10^4 precession periods the oscillation averages to ~0, and any leftover N0 or B error only adds a
  non-oscillating term to a_i(t). The RRF moves that term to -nu_rrf (about -1 GHz) and the packing
  removes it, so N0 and B errors do not bias frequencies or rates.
* sigma(a) uses the expected counts N0 e^(-t/tau) + B, not the observed counts: weighting by observed
  counts biases fits at late times where a 24 ps bin holds < 1 count.
* RRF: z_i(t) = 2 a_i(t) exp(-i (2 pi nu_rrf t + phi_i)). A line cos(2 pi nu t + phi_i + phi) becomes
  exp(i(2 pi (nu - nu_rrf) t + phi)) plus a counter-rotating image at -(nu + nu_rrf). Packing averages n bins.
  n is chosen so the pack spans a whole number of RRF periods, which suppresses the image to ~|nu/nu_rrf - 1|/2.
  Combining the 8-counter ring suppresses it again, but only by |sum_i w_i exp(-2 i phi_i)| / sum_i w_i,
  ~0.35 for the real HAL phases (not an even 45 deg ring). That ring factor C(t) is kept in RRFData.image and the
  model includes the image with it, which matters at low field (weak TF), where packing gives no suppression. The packing's own transfer
  function for the wanted term is included exactly in the model (model.dirichlet).
* Re z and Im z of a pack are treated as independent Gaussian variables with the variances computed
  below (their covariance sum 4 s^2 cos sin averages to ~0 over a pack of whole periods).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import GAMMA_MU, TAU_MU
from .io import Run


@dataclass
class DetSignal:
    """One detector after background subtraction, normalisation, demodulation and packing."""
    name: str
    t0: float
    bkg: float
    bkg_err: float
    n0: float
    phase_deg: float            # detector phase removed in the demodulation
    t: np.ndarray               # us since t0, pack centres
    z: np.ndarray               # complex RRF signal
    s_re: np.ndarray
    s_im: np.ndarray


@dataclass
class RRFData:
    """Detector-combined RRF signal of one run, plus the bookkeeping a fit and a plot need."""
    run: int
    title: str
    path: str
    T: float | None
    T_err: float | None
    B0: float                   # header field [T]
    nu_rrf: float               # MHz
    bin_us: float
    n_pack: int
    t: np.ndarray
    z: np.ndarray
    s_re: np.ndarray
    s_im: np.ndarray
    dets: list[DetSignal] = field(default_factory=list)
    phase_source: str = ""
    image: np.ndarray | None = None    # ring factor C(t) of the counter-rotating image (model.image_unit)

    @property
    def pack_us(self):
        return self.n_pack * self.bin_us


def detector_t0(det, dcfg: dict) -> float:
    return float(dcfg["t0"].get(det.name, det.t0 + dcfg["t0_shift_bins"]))


def background(counts, t0, first_bin, gap_bins):
    """Mean counts/bin of the flat pre-t0 region and its Poisson error."""
    seg = counts[int(first_bin):int(np.floor(t0)) - int(gap_bins)]
    if seg.size < 100:
        raise ValueError(f"background window too short ({seg.size} bins): check bkg_first_bin/bkg_gap_bins")
    return seg.mean(), np.sqrt(max(seg.mean(), 1e-12) / seg.size)


def n0_ml(c, e, bkg, iters=8):
    """Poisson ML of N0 in mu = N0 e + bkg (oscillation neglected). Newton on the score function."""
    n0 = max((c.sum() - bkg * c.size) / e.sum(), 1e-9)
    for _ in range(iters):
        mu = n0 * e + bkg
        g = np.sum(c * e / mu) - e.sum()
        h = -np.sum(c * e * e / mu ** 2)
        step = g / h
        n0 -= step
        if abs(step) < 1e-10 * n0:
            break
    return n0


def choose_pack(nu_rrf, bin_us, pack_ns):
    """Bins per pack so that the pack spans (nearly) a whole number m >= 1 of RRF periods.

    Low field (weak TF, e.g. 10 mT: RRF period ~740 ns): one whole period would leave only ~10 packs in the fit
    window, so when a period is longer than ten packs the pack is just pack_ns. The counter-rotating image is then
    not suppressed by the packing (only partly by the detector ring): the model includes it (model.image_unit).
    Between (e.g. 3 T: period 2.5 ns) the pack is one whole period, which removes the image."""
    periods = pack_ns * 1e-3 * nu_rrf
    if periods < 0.1:
        return max(1, int(round(pack_ns * 1e-3 / bin_us)))
    m = max(1, int(round(periods)))
    return max(1, int(round(m / (nu_rrf * bin_us))))


def ag_expected(cfg, B0):
    """Frequency [MHz] where the Ag line is expected: gamma_mu * B0(header) * (1 + [rrf] offset_ppm * 1e-6)."""
    return GAMMA_MU * B0 * (1 + cfg["rrf"]["offset_ppm"] * 1e-6)


def rrf_frequency(cfg, B0):
    f = cfg["rrf"]["freq_MHz"]
    if isinstance(f, str):
        return ag_expected(cfg, B0)
    return float(f)


def demodulate(counts, t0, bin_us, i_first, n_pack, n_packs, n0, bkg, nu_rrf, phase_deg):
    """Packed complex RRF signal of one detector: returns t, z, s_re, s_im."""
    idx = i_first + np.arange(n_pack * n_packs)
    t = (idx - t0) * bin_us
    e = n0 * np.exp(-t / TAU_MU)
    a = (counts[idx] - bkg) / e - 1.0
    var_a = (e + bkg) / e ** 2
    ph = 2 * np.pi * nu_rrf * t + np.deg2rad(phase_deg)
    c, s = np.cos(ph), np.sin(ph)
    z = (2 * a * c - 2j * a * s).reshape(n_packs, n_pack).mean(1)
    v = 4 * var_a.reshape(n_packs, n_pack)
    s_re = np.sqrt((v * c.reshape(n_packs, n_pack) ** 2).sum(1)) / n_pack
    s_im = np.sqrt((v * s.reshape(n_packs, n_pack) ** 2).sum(1)) / n_pack
    return t.reshape(n_packs, n_pack).mean(1), z, s_re, s_im


def detector_signals(run: Run, cfg: dict, phases: dict | None, nu_rrf: float):
    """Per-detector RRF signals on a common pack grid (same pack count, ~same times relative to t0)."""
    dc = cfg["detectors"]
    bin_us = run.bin_ns * 1e-3
    n_pack = choose_pack(nu_rrf, bin_us, cfg["rrf"]["pack_ns"])
    dets = [d for d in run.detectors if not d.junk and d.counts is not None
            and (not dc["use"] or d.name in dc["use"])]
    if not dets:
        raise ValueError(f"run {run.run}: no positron detectors selected")
    prep = []
    for d in dets:
        t0 = detector_t0(d, dc)
        i_first = int(np.ceil(t0 + dc["fit_start_ns"] / run.bin_ns))
        i_last = min(int(np.floor(t0 + dc["fit_end_ns"] / run.bin_ns)), d.lgb, len(d.counts) - 1)
        prep.append((d, t0, i_first, (i_last - i_first + 1) // n_pack))
    n_packs = min(p[3] for p in prep)
    out = []
    for d, t0, i_first, _ in prep:
        bkg, bkg_err = background(d.counts, t0, dc["bkg_first_bin"], dc["bkg_gap_bins"])
        sl = slice(i_first, i_first + n_pack * n_packs)
        tt = (np.arange(sl.start, sl.stop) - t0) * bin_us
        n0 = n0_ml(d.counts[sl], np.exp(-tt / TAU_MU), bkg)
        ph = 0.0 if phases is None else float(phases[d.name])
        t, z, s_re, s_im = demodulate(d.counts, t0, bin_us, i_first, n_pack, n_packs, n0, bkg, nu_rrf, ph)
        out.append(DetSignal(d.name, t0, bkg, bkg_err, n0, ph, t, z, s_re, s_im))
    return out, n_pack


def combine(dets: list[DetSignal]):
    """Inverse-variance average of phase-aligned detector signals, pack by pack.
    Also returns the ring factor C = sum_i w_i exp(-2 i psi_i) / sum_i w_i of the counter-rotating image
    (psi_i = demodulation phase; assumes similar per-detector asymmetries A_i)."""
    w = np.array([2.0 / (d.s_re ** 2 + d.s_im ** 2) for d in dets])
    W = w.sum(0)
    z = sum(wi * d.z for wi, d in zip(w, dets)) / W
    s_re = np.sqrt(sum((wi * d.s_re) ** 2 for wi, d in zip(w, dets))) / W
    s_im = np.sqrt(sum((wi * d.s_im) ** 2 for wi, d in zip(w, dets))) / W
    t = sum(wi * d.t for wi, d in zip(w, dets)) / W
    image = sum(wi * np.exp(-2j * np.deg2rad(d.phase_deg)) for wi, d in zip(w, dets)) / W
    return t, z, s_re, s_im, image


def single_detector_data(run: Run, d: DetSignal, nu_rrf, bin_us, n_pack) -> RRFData:
    return RRFData(run.run, run.title, run.path, run.T, run.T_err, run.B0, nu_rrf, bin_us, n_pack,
                   d.t, d.z, d.s_re, d.s_im, [d], f"single detector {d.name}",
                   np.full(len(d.t), np.exp(-2j * np.deg2rad(d.phase_deg))))


def reduce_run(run: Run, cfg: dict, phases: dict | None, phase_source: str = "", nu_rrf=None) -> RRFData:
    """Run -> detector-combined RRFData. phases {det: deg}; None demodulates every detector with phase 0."""
    nu_rrf = rrf_frequency(cfg, run.B0) if nu_rrf is None else nu_rrf
    dets, n_pack = detector_signals(run, cfg, phases, nu_rrf)
    t, z, s_re, s_im, image = combine(dets)
    return RRFData(run.run, run.title, run.path, run.T, run.T_err, run.B0, nu_rrf, run.bin_ns * 1e-3, n_pack,
                   t, z, s_re, s_im, dets, phase_source, image)
