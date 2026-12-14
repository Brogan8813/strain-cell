"""Run file -> phases -> RRF data -> fit -> spectra. Shared by quicklook, batch, globalfit, fit_phases, make_msr.

Detector phases. The phase of counter i is phi_i = phi_geometric,i + 2 pi nu * dt0_i, where dt0_i is that
counter's t0 error. At 1 GHz a 1-bin (24 ps) t0 error is 9 deg, so phases are stored per field and must be
determined with the same t0 settings they are used with. Calibration from a reference run:
  1. rough phase of each counter = phase of its own FFT at its tallest point (line region);
  2. combine with these, fit the full model -> line shapes;
  3. refit each counter alone with only A and phi free (shapes fixed from 2) -> phi_i.
A reference run is best a high-T / paramagnetic one, where the lines are narrow and well separated.
"""
from __future__ import annotations

from dataclasses import dataclass

from . import GAMMA_MU
from .config import phases_for_field
from .fft import Spectrum, peak_near, resample, spectrum
from .fit import FitResult, fit_run, params_from_values, start_params, wrap_deg
from .io import Run, find_run_file, load_run
from .model import TFModel
from .reduce import RRFData, ag_expected, detector_signals, reduce_run, rrf_frequency, single_detector_data


def selected_detectors(run: Run, cfg):
    use = cfg["detectors"]["use"]
    return [d.name for d in run.detectors if not d.junk and d.counts is not None and (not use or d.name in use)]


def calibrate_phases(run: Run, cfg: dict, model: TFModel):
    """{det: phase deg}, {det: FitResult of step 3}, FitResult of step 2."""
    nu_rrf = rrf_frequency(cfg, run.B0)
    dets, n_pack = detector_signals(run, cfg, None, nu_rrf)
    # rough phase at the tallest point of the whole line region (not just near Ag: above 8.5 T Ag is ~0.1 % of
    # the signal). Only relative rough phases matter; steps 2-3 refit them.
    halfwidth = cfg["fit"]["peak_search_ppm"] * 1e-6 * GAMMA_MU * run.B0
    rough = {}
    for d in dets:
        sp = spectrum(d.t, d.z, nu_rrf, run.B0, "medium", 16)
        rough[d.name] = peak_near(sp, ag_expected(cfg, run.B0) - nu_rrf, halfwidth)[1]
    data = reduce_run(run, cfg, rough, "rough (FFT phase at the tallest point)", nu_rrf)
    template = start_params(model, cfg, data)
    combined = fit_run(data, model, template, cfg, minos=False)
    phases, per = {}, {}
    for d in dets:
        dd = single_detector_data(run, d, nu_rrf, run.bin_ns * 1e-3, n_pack)
        vals = dict(combined.values, phi=rough[d.name] + combined.values["phi"])
        ps = params_from_values(model, vals, template, free={"A", "phi"})
        ps[model.idx["A"]].hi = None            # A_i is a nuisance here: a bound would bias phi_i
        r = fit_run(dd, model, ps, cfg, minos=False, two_stage=False)
        phases[d.name] = wrap_deg(r.values["phi"])
        per[d.name] = r
    return phases, per, combined


def choose_phases(run: Run, cfg: dict, model: TFModel):
    """(phases, description): stored phases for this field, else self-calibration (or error)."""
    stored, key = phases_for_field(cfg, run.B0)
    names = selected_detectors(run, cfg)
    if stored and all(n in stored for n in names):
        return {n: stored[n] for n in names}, f'config [phases."{key}"]'
    if cfg["phases"]["fallback"] == "error":
        raise ValueError(f"run {run.run}: no stored detector phases for B0 = {run.B0} T "
                         f"(run fit_phases.py on a reference run at this field)")
    phases, _, _ = calibrate_phases(run, cfg, model)
    return phases, "SELF-CALIBRATED from this run (no stored phases for this field)"


class FieldOutsideRange(ValueError):
    """The run's header field is outside [data] field_range_T of this config (fit it with another config)."""


def check_field(run: Run, cfg: dict):
    rng = cfg["data"].get("field_range_T") or []
    if len(rng) == 2 and not (rng[0] <= run.B0 <= rng[1]):
        other = cfg["data"].get("other_config")
        raise FieldOutsideRange(f"run {run.run}: B0 = {run.B0:g} T is outside field_range_T = {list(rng)} of "
                                f"{cfg.get('_path', 'this config')}" + (f": use --config {other}" if other else ""))


@dataclass
class Analysis:
    run: Run
    data: RRFData
    model: TFModel
    result: FitResult
    spec: Spectrum                 # data, phase corrected with the fitted phi
    spec_fit: Spectrum             # fitted model, same transform


def spectra(data: RRFData, model: TFModel, result: FitResult | None, cfg):
    fc = cfg["fft"]
    p = [result.values[n] for n in model.names] if result else None
    phi = result.values["phi"] if result else 0.0
    sp = spectrum(data.t, data.z, data.nu_rrf, data.B0, fc["apodization"], fc["pad_pow2"], phi, data.pack_us)
    sf = None
    if result:
        zm = model(p, data.t, data.nu_rrf, data.n_pack, data.bin_us, data.image)
        sf = spectrum(data.t, zm, data.nu_rrf, data.B0, fc["apodization"], fc["pad_pow2"], phi, data.pack_us)
    return on_grid(sp, data, cfg), (on_grid(sf, data, cfg) if sf is not None else None)


def on_grid(sp: Spectrum, data: RRFData, cfg) -> Spectrum:
    """sp on the common B/B0 - 1 grid of [fft] grid_step_ppm / grid_range_pct (fft.resample), so every run has the
    same number of points at the same x; unchanged when grid_step_ppm <= 0 (native FFT grid).
    For an exact grid without interpolation in future, see the 'Future alternative' note in fft.resample."""
    fc = cfg["fft"]
    if fc.get("grid_step_ppm", 0) <= 0:
        return sp
    return resample(sp, data.B0, data.nu_rrf, fc["grid_step_ppm"], fc["grid_range_pct"])


def analyse(run_or_path, cfg: dict, model: TFModel | None = None, phases=None, minos=None,
            data_dir=None) -> Analysis:
    model = model or TFModel(cfg["model"])
    if isinstance(run_or_path, Run):
        run = run_or_path
    else:
        run = load_run(find_run_file(run_or_path, data_dir or cfg["data"]["dir"], cfg["data"]["pattern"]))
    check_field(run, cfg)
    if phases is None:
        phases, source = choose_phases(run, cfg, model)
    else:
        source = "given"
    data = reduce_run(run, cfg, phases, source)
    result = fit_run(data, model, start_params(model, cfg, data), cfg, minos=minos)
    sp, sf = spectra(data, model, result, cfg)
    return Analysis(run, data, model, result, sp, sf)
