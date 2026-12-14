"""Fourier transform of the complex RRF signal, phase corrected, on a B - B0 axis.

The RRF signal is complex, so the spectrum is one-sided: a line at nu sits at f = nu - nu_rrf with its sign
(no mirror image as in the FFT of a real asymmetry). The transform uses absolute time,
    F(f) = sum_k w_k z_k exp(-2 pi i f t_k),  t_k counted from t0 (not from the first fitted point),
so a line exp(i(2 pi nu' t + phi)) peaks at f = nu' with phase phi. Multiplying by exp(-i phi) (phi from the
fit, or from the Ag peak) makes every line absorptive (Re > 0), with no frequency-dependent phase left.
Re F after this correction gives line positions. |F| does not: overlapping lines interfere in it, so a
narrow feature can become its tallest point.

Apodization w is Gaussian, exp(-(t - t_first)^2 / (2 s^2)) with s = T/2, T/3, T/5 for weak/medium/strong
(T = time window). It convolves each line with a Gaussian of rms 1/(2 pi s) in frequency. These filters are
not identical to musrfit's apodizations of the same names.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import GAMMA_MU

APOD = {"none": None, "weak": 1 / 2, "medium": 1 / 3, "strong": 1 / 5}


@dataclass
class Spectrum:
    f: np.ndarray           # MHz, relative to nu_rrf
    nu: np.ndarray          # MHz, absolute
    dB_mT: np.ndarray       # (nu / gamma_mu - B0) in mT
    F: np.ndarray           # complex, phase corrected by phi_deg
    phi_deg: float

    @property
    def re(self):
        return self.F.real

    @property
    def mag(self):
        return np.abs(self.F)


def spectrum(t, z, nu_rrf, B0, apodization="medium", pad_pow2=17, phi_deg=0.0, dt=None) -> Spectrum:
    t = np.asarray(t, dtype=float)
    dt = float(np.median(np.diff(t))) if dt is None else dt
    T = t[-1] - t[0]
    frac = APOD[apodization.lower()] if isinstance(apodization, str) else apodization
    w = np.ones_like(t) if frac is None else np.exp(-0.5 * ((t - t[0]) / (frac * T)) ** 2)
    n = max(2 ** int(pad_pow2), len(t))
    F = np.fft.fft(z * w, n) / w.sum()
    f = np.fft.fftfreq(n, dt)
    F = F * np.exp(-2j * np.pi * f * t[0] - 1j * np.deg2rad(phi_deg))
    order = np.argsort(f)
    f, F = f[order], F[order]
    nu = nu_rrf + f
    return Spectrum(f, nu, (nu / GAMMA_MU - B0) * 1e3, F, phi_deg)


def resample(spec: Spectrum, B0, nu_rrf, step_ppm, range_pct) -> Spectrum:
    """`spec` linearly interpolated (Re and Im separately) onto a fixed grid in x = B/B0 - 1:
    x_k = k * step_ppm * 1e-6 for every integer k with x_k inside range_pct (%). The grid is anchored at B = B0, so
    every run (any field, any pack) gets exactly the same number of points at exactly the same x. Points outside the
    transform's frequency range are NaN.

    Why this is enough: the FFT spacing is 1 / (N * pack) with N = 2**pad_pow2 for every run, but the pack (~1 ns,
    rounded to whole RRF periods and whole 24 ps bins) changes with field, so the native spacing is 7.5-7.7 ppm of
    B0 and its points sit at different x for each run. The medium apodization smooths each line by a Gaussian of rms
    1 / (2 pi T/3) ~ 60 kHz (~ 45 ppm at 9.5 T), so a native point every ~7.6 ppm samples even the narrowest feature
    ~ 6 times per rms: linear interpolation onto a 5 ppm grid changes the curve by < ~0.5 % of the peak.

    Future alternative (exact grid, no interpolation), two ways:
      (a) choose N per run instead of 2**pad_pow2: the spacing in x is 1 / (N * pack * gamma_mu * B0), so
          N = round(1 / (step_ppm * 1e-6 * pack_us * GAMMA_MU * B0)) gives step_ppm to ~1/N. The grid points then
          sit at x = offset_ppm * 1e-6 + k * step (nu_rrf = Ag expected, see reduce.rrf_frequency), the same for
          every run only if offset_ppm is a multiple of step_ppm (or choose nu_rrf = gamma_mu B0 for the transform).
          np.fft accepts any N, but a prime-heavy N is slow: N >= len(t) always holds here (2 x 10^4 points at 5 ppm).
      (b) evaluate the transform directly at the wanted frequencies, F(f_k) = sum_j w_j z_j exp(-2 pi i f_k t_j),
          with f_k = gamma_mu B0 (1 + x_k) - nu_rrf: a chirp-z / zoom FFT (scipy.signal.czt or zoom_fft, the grid is
          uniform in f) or a plain matrix product (~1e4 times x 1e4 f: ~1 s per run). No padding, and exactly the
          same x_k for every run. Replace the np.fft.fft call in spectrum() by this when [fft] grid_step_ppm > 0."""
    lo, hi = sorted(range_pct)
    k = np.arange(int(np.ceil(lo * 1e4 / step_ppm)), int(np.floor(hi * 1e4 / step_ppm)) + 1)
    x = k * step_ppm * 1e-6
    nu = GAMMA_MU * B0 * (1 + x)
    f = nu - nu_rrf
    F = (np.interp(f, spec.f, spec.F.real, left=np.nan, right=np.nan)
         + 1j * np.interp(f, spec.f, spec.F.imag, left=np.nan, right=np.nan))
    return Spectrum(f, nu, x * B0 * 1e3, F, spec.phi_deg)


def peak_near(spec: Spectrum, f_center, halfwidth):
    """(f, phase [deg]) of the |F| maximum within f_center +- halfwidth (MHz)."""
    sel = np.abs(spec.f - f_center) <= halfwidth
    if not sel.any():
        raise ValueError("peak search window outside the spectrum")
    i = np.flatnonzero(sel)[np.argmax(np.abs(spec.F[sel]))]
    return spec.f[i], np.rad2deg(np.angle(spec.F[i])) + spec.phi_deg
