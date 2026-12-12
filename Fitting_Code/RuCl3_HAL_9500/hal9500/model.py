"""N-component TF model, evaluated directly in the rotating reference frame.

Lab frame (what one detector sees, after normalisation):
    a(t) = A * sum_k f_k G_k(t) cos(2 pi nu_k t + phi + dphi_k)
    G_k = exp(-lambda_k t)          ('exp':   Lorentzian field distribution, or fluctuating fields)
    G_k = exp(-(sigma_k t)^2 / 2)   ('gauss': dense static distribution; field rms = sigma / gamma_mu / 2 pi)
    nu_ref = Ag line;  nu_k = nu_ref * (1 + K_k * 1e-6),  so K_k = (nu_k - nu_Ag) / nu_Ag is a fit parameter.

RRF (what the fit sees, see reduce.py): the positive-frequency part shifted down by nu_rrf and averaged over
a pack of n bins of width dt:
    z(t) = A * sum_k f_k G_k(t) D_n(nu_k - nu_rrf) exp(i (2 pi (nu_k - nu_rrf) t + phi + dphi_k))
plus, when the data carry a ring factor C(t) (RRFData.image), the counter-rotating image
    conj(A e^{i phi}) f_k G_k(t) C(t) D_n(-(nu_k + nu_rrf)) exp(-i (2 pi (nu_k + nu_rrf) t + dphi_k))
(see image_unit; it matters only at low field, where a pack is much shorter than an RRF period).
D_n is the Dirichlet kernel of the pack average: exact for undamped lines. For damped lines the pack average
adds a time-independent factor 1 + (rate * pack)^2 / 24 (exponential), which A and f_k absorb: < 1e-6
below 5 us^-1 and 0.17 % at 200 us^-1 with a 1 ns pack. For Gaussian damping it varies weakly with t.

Assumptions:
* One phase phi for all lines: every muon starts with the same polarisation direction at t0, whatever
  site it stops in. dphi_k (fixed at 0 by default) exists for an asymmetric field distribution, whose
  Fourier transform carries a phase, or for checks. Freeing it costs a lot of correlation with K_k.
* f_k are fractions of the observed asymmetry. They are proportional to stopping fractions only if every
  line is reduced equally by the HAL timing resolution (factor exp(-(2 pi nu sigma_t)^2 / 2), the same for
  lines a few % apart). A carries that factor, so A depends on field and should not be shared across fields.
* K is relative to the Ag line, which sits outside the sample (and in the sample's stray field). It is not
  corrected for the Ag Knight shift (~ +90 ppm, T independent) or for demagnetisation/Lorentz fields.
"""
from __future__ import annotations

import numpy as np

from . import GAMMA_MU


def dirichlet(dnu, n, dt):
    """Mean of exp(2 pi i dnu t_j) over n equally spaced samples, relative to its value at the centre."""
    x = np.pi * np.asarray(dnu, dtype=float) * dt
    num = np.sin(n * x)
    den = n * np.sin(x)
    small = np.abs(den) < 1e-12
    return np.where(small, 1.0, num / np.where(small, 1.0, den))


class TFModel:
    """Parameter bookkeeping and evaluation. Parameter order is self.names."""

    def __init__(self, mcfg: dict):
        self.ref = mcfg["reference"]
        self.comps = [{"name": c["name"], "shape": c.get("shape", "exp").lower()} for c in mcfg["component"]]
        names = [c["name"] for c in self.comps]
        if self.ref not in names:
            raise ValueError(f"reference component {self.ref!r} not in model components {names}")
        if len(set(names)) != len(names):
            raise ValueError(f"duplicate component names {names}")
        for c in self.comps:
            if c["shape"] not in ("exp", "gauss"):
                raise ValueError(f"component {c['name']}: shape must be 'exp' or 'gauss'")
        rest = [c["name"] for c in mcfg["component"] if c.get("frac") == "rest"]
        if len(rest) > 1:
            raise ValueError(f"only one component may have frac = 'rest', got {rest}")
        self.rest = rest[0] if rest else self.ref
        self.specs = {"A": mcfg.get("A", 0.25), "phi": mcfg.get("phi", "auto"), "nu_ref": mcfg.get("nu_ref", "auto")}
        self.names = ["A", "phi", "nu_ref"]
        for c, raw in zip(self.comps, mcfg["component"]):
            n = c["name"]
            if n != self.ref:
                self.names.append(f"K_{n}")
                self.specs[f"K_{n}"] = raw.get("K", "auto")
            self.names.append(self.rate_name(n))
            self.specs[self.rate_name(n)] = raw.get("rate", {"value": 0.5, "min": 0.0})
            if n != self.rest:
                self.names.append(f"frac_{n}")
                self.specs[f"frac_{n}"] = raw.get("frac", {"value": 0.5, "min": 0.0, "max": 1.0})
            self.names.append(f"dphi_{n}")
            self.specs[f"dphi_{n}"] = raw.get("dphi", {"value": 0.0, "fix": True})
        self.idx = {n: i for i, n in enumerate(self.names)}

    # ------------------------------------------------------------------ helpers
    def shape(self, name):
        return next(c["shape"] for c in self.comps if c["name"] == name)

    def rate_name(self, name):
        return ("sigma_" if self.shape(name) == "gauss" else "lambda_") + name

    def comp_names(self):
        return [c["name"] for c in self.comps]

    def fractions(self, p):
        """{name: f} with the 'rest' component = 1 - sum(others)."""
        fr = {n: p[self.idx[f"frac_{n}"]] for n in self.comp_names() if n != self.rest}
        fr[self.rest] = 1.0 - sum(fr.values())
        return {n: fr[n] for n in self.comp_names()}

    def nus(self, p):
        """{name: nu [MHz]}"""
        nu_ref = p[self.idx["nu_ref"]]
        return {n: nu_ref if n == self.ref else nu_ref * (1 + p[self.idx[f"K_{n}"]] * 1e-6)
                for n in self.comp_names()}

    # ------------------------------------------------------------------ evaluation
    def unit(self, name, p, t, nu_rrf, n_pack, bin_us):
        """Component `name` with A * f = 1 and phi = 0: G(t) D exp(i (2 pi (nu - nu_rrf) t + dphi))."""
        p = np.asarray(p, dtype=float)
        r = p[self.idx[self.rate_name(name)]]
        G = np.exp(-0.5 * (r * t) ** 2) if self.shape(name) == "gauss" else np.exp(-r * t)
        dnu = self.nus(p)[name] - nu_rrf
        return G * dirichlet(dnu, n_pack, bin_us) * np.exp(
            1j * (2 * np.pi * dnu * t + np.deg2rad(p[self.idx[f"dphi_{name}"]])))

    def image_unit(self, name, p, t, nu_rrf, n_pack, bin_us, image):
        """Counter-rotating image of `name` with A * f = 1 and phi = 0, times the ring factor `image`
        C(t) = sum_i w_i exp(-2 i psi_i) / sum_i w_i (psi_i = demodulation phase of detector i; see reduce.py):
            C G(t) D(-(nu + nu_rrf)) exp(-i (2 pi (nu + nu_rrf) t + dphi)).
        The full signal of a component with complex amplitude c = A f e^{i phi} is c * unit + conj(c) * image_unit.
        Negligible at high field (D ~ 0 for a pack of whole RRF periods); at low field (weak TF) it is the
        'mirror' line at B - B0 ~ -2 B0, with |C| ~ 0.3 for the HAL ring and 1 for a single detector."""
        p = np.asarray(p, dtype=float)
        r = p[self.idx[self.rate_name(name)]]
        G = np.exp(-0.5 * (r * t) ** 2) if self.shape(name) == "gauss" else np.exp(-r * t)
        snu = self.nus(p)[name] + nu_rrf
        return image * G * dirichlet(-snu, n_pack, bin_us) * np.exp(
            -1j * (2 * np.pi * snu * t + np.deg2rad(p[self.idx[f"dphi_{name}"]])))

    def components(self, p, t, nu_rrf, n_pack, bin_us, image=None):
        """List of complex RRF signals, one per component (with the image term if `image` is given)."""
        p = np.asarray(p, dtype=float)
        amp = p[self.idx["A"]] * np.exp(1j * np.deg2rad(p[self.idx["phi"]]))
        fr = self.fractions(p)
        out = []
        for n in self.comp_names():
            z = amp * fr[n] * self.unit(n, p, t, nu_rrf, n_pack, bin_us)
            if image is not None:
                z = z + np.conj(amp) * fr[n] * self.image_unit(n, p, t, nu_rrf, n_pack, bin_us, image)
            out.append(z)
        return out

    def __call__(self, p, t, nu_rrf, n_pack, bin_us, image=None):
        return sum(self.components(p, t, nu_rrf, n_pack, bin_us, image))

    def lab(self, p, t, phase_extra=0.0):
        """Lab-frame a(t) for one detector with extra (detector) phase [rad]; used by synth.py."""
        p = np.asarray(p, dtype=float)
        A, phi = p[self.idx["A"]], np.deg2rad(p[self.idx["phi"]])
        fr, nu = self.fractions(p), self.nus(p)
        a = np.zeros_like(t)
        for c in self.comps:
            n = c["name"]
            r = p[self.idx[self.rate_name(n)]]
            G = np.exp(-0.5 * (r * t) ** 2) if c["shape"] == "gauss" else np.exp(-r * t)
            a += A * fr[n] * G * np.cos(2 * np.pi * nu[n] * t + phi + np.deg2rad(p[self.idx[f"dphi_{n}"]])
                                        + phase_extra)
        return a


def field_T(nu_MHz):
    return nu_MHz / GAMMA_MU
