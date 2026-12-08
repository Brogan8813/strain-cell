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


def peak_near(spec: Spectrum, f_center, halfwidth):
    """(f, phase [deg]) of the |F| maximum within f_center +- halfwidth (MHz)."""
    sel = np.abs(spec.f - f_center) <= halfwidth
    if not sel.any():
        raise ValueError("peak search window outside the spectrum")
    i = np.flatnonzero(sel)[np.argmax(np.abs(spec.F[sel]))]
    return spec.f[i], np.rad2deg(np.angle(spec.F[i])) + spec.phi_deg
