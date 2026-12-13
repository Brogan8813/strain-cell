"""Validation on synthetic data with known parameters.   Run:  python -m pytest tests -q

Every synthetic run is made in the lab frame, counter by counter and bin by bin, with Poisson noise
(hal9500/synth.py). The analysis then goes through the whole chain: background, N0, asymmetry, RRF,
packing, detector combination and fit. Tolerances are in units of the fit's own errors (pulls), so these
tests check both the values and the error bars. Seeds are fixed, so the results are deterministic.
"""
import copy
import os

import numpy as np
import pytest

from hal9500 import GAMMA_MU
from hal9500.config import DEFAULTS, _merge, phases_for_field, write_phases, load_config
from hal9500.fft import spectrum
from hal9500.fit import fit_global, fit_run, params_from_values, parse_param, start_params
from hal9500.io import load_run, parse_info_line, parse_quantity
from hal9500.model import TFModel, dirichlet
from hal9500.pipeline import analyse, calibrate_phases
from hal9500.reduce import background, n0_ml, reduce_run
from hal9500.synth import DET_NAMES, DET_PHASE, synthetic_run
from hal9500.table import fitted, make_row, upsert

SAMPLE_FILE = os.path.join(os.path.dirname(__file__), "..", "..", "KYbSe2_HAL_9500", "deltat_tdc_hifi_2026_1768.root")
TRUE_PHASES = dict(zip(DET_NAMES, DET_PHASE))


def make_cfg(components, **over):
    cfg = _merge(DEFAULTS, {"model": {"reference": "Ag", "A": {"value": "auto", "min": 0.0, "max": 0.6},
                                      "phi": "auto", "nu_ref": "auto", "component": components}})
    return _merge(cfg, over)


AG = {"name": "Ag", "shape": "exp", "rate": 0.1, "frac": "rest"}
CFG_1 = make_cfg([AG, {"name": "s1", "shape": "gauss", "K": "auto", "rate": 3.0, "frac": "auto"}])
CFG_2 = make_cfg([AG, {"name": "s1", "shape": "exp", "K": "auto", "rate": 2.0, "frac": "auto"},
                  {"name": "s2", "shape": "gauss", "K": "auto", "rate": 2.0, "frac": "auto"}],
                 fit={"peak_search_ppm": 20000.0})


def truth_1(B0=6.5, K=-2500.0, sigma=4.0, frac=0.6):
    return {"A": 0.28, "phi": 0.0, "nu_ref": GAMMA_MU * B0 * (1 + 90e-6), "lambda_Ag": 0.10, "dphi_Ag": 0.0,
            "K_s1": K, "sigma_s1": sigma, "frac_s1": frac, "dphi_s1": 0.0}


def assert_pulls(result, truth, names, max_pull=4.0):
    for n in names:
        pull = (result.values[n] - truth[n]) / result.errors[n]
        assert abs(pull) < max_pull, f"{n}: fit {result.values[n]:.6g} +- {result.errors[n]:.3g}, true {truth[n]}"


# ------------------------------------------------------------------------------------------------ reader
def test_header_parsing():
    assert parse_info_line("019 - Sample Temperature: 0.6000 +- 0.0007 K; SP: 0.6 -@3") == \
        ("Sample Temperature", "0.6000 +- 0.0007 K; SP: 0.6")
    assert parse_quantity("0.6000 +- 0.0007 K; SP: 0.6") == (0.6, 0.0007, "K")
    assert parse_quantity("65000 G; FC_TargetField(T)") == (65000.0, None, "G")
    assert parse_quantity("0.0244140625 ns; TDC CAEN V1290A") == (0.0244140625, None, "ns")
    assert parse_quantity("20.5 +- 0.1 mK") == (20.5, 0.1, "mK")


@pytest.mark.skipif(not os.path.exists(SAMPLE_FILE), reason="sample MusrRoot file not present")
def test_reader_on_real_file():
    r = load_run(SAMPLE_FILE)
    assert r.run == 1768 and r.T == pytest.approx(0.6) and r.B0 == pytest.approx(6.5)
    assert r.bin_ns == pytest.approx(0.0244140625)
    assert [d.name for d in r.detectors] == ["MV"] + DET_NAMES
    assert r.detectors[0].junk and not any(d.junk for d in r.detectors[1:])
    assert r.det("F1").t0 == 20067.0 and r.det("F1").histo == 2 and r.det("F1").lgb == 409190
    assert len(r.det("F1").counts) == 409601 and r.det("F1").counts.sum() == 3003296


# ------------------------------------------------------------------------------------------------ reduction
def test_background_and_n0():
    model = TFModel(CFG_1["model"])
    run = synthetic_run(model, truth_1(), n0=33.0, bkg=0.05, seed=3)
    d = run.det("F1")
    b, be = background(d.counts, d.t0, 500, 1000)
    assert abs(b - 0.05) < 4 * be
    i0 = int(d.t0) + 410
    t = (np.arange(i0, i0 + 300000) - d.t0) * run.bin_ns * 1e-3
    n0 = n0_ml(d.counts[i0:i0 + 300000], np.exp(-t / 2.1969811), b)
    assert n0 == pytest.approx(33.0, rel=3e-3)        # oscillation neglected: bias << 0.3 %


def test_dirichlet():
    n, dt = 46, 0.0244140625e-3
    for dnu in (0.0, 3.0, 31.7, 200.0):
        t = (np.arange(n) - (n - 1) / 2) * dt
        assert np.mean(np.exp(2j * np.pi * dnu * t)) == pytest.approx(dirichlet(dnu, n, dt), abs=1e-12)


@pytest.mark.parametrize("B0,K", [(6.0, -2500.0), (9.0, 30000.0)])
def test_rrf_reduction_matches_model_noiseless(B0, K):
    """Noise-free lab-frame counts -> RRF -> must equal the RRF model: checks demodulation, packing transfer
    function, image suppression and detector combination together."""
    model = TFModel(CFG_1["model"])
    tr = truth_1(B0, K)
    run = synthetic_run(model, tr, B0=B0, noiseless=True, bkg=0.05)
    data = reduce_run(run, CFG_1, TRUE_PHASES)
    p = np.array([tr[n] for n in model.names])
    p[model.idx["A"]] = 1.0
    unit = model(p, data.t, data.nu_rrf, data.n_pack, data.bin_us)
    A_eff = np.real(np.vdot(unit, data.z) / np.vdot(unit, unit))       # combined asymmetry
    resid = np.abs(data.z - A_eff * unit)
    assert resid.max() < 2e-3 * A_eff                                   # < 0.2 % of the signal anywhere
    assert A_eff == pytest.approx(np.average([0.288, 0.349, 0.325, 0.326, 0.289, 0.259, 0.201, 0.264]), rel=0.02)


# ------------------------------------------------------------------------------------------------ fits
@pytest.mark.parametrize("B0,K,sigma,frac,seed", [(6.0, -2500.0, 4.0, 0.6, 11), (9.0, 1500.0, 2.0, 0.4, 12),
                                                  (7.5, 12000.0, 8.0, 0.7, 13)])
def test_single_fit_recovers_truth(B0, K, sigma, frac, seed):
    model = TFModel(CFG_1["model"])
    tr = truth_1(B0, K, sigma, frac)
    run = synthetic_run(model, tr, B0=B0, seed=seed)
    data = reduce_run(run, CFG_1, TRUE_PHASES)
    r = fit_run(data, model, start_params(model, CFG_1, data), CFG_1)
    assert r.valid and not r.at_limit
    assert_pulls(r, tr, ["nu_ref", "phi", "lambda_Ag", "K_s1", "sigma_s1", "frac_s1"])
    assert 0.95 < r.chi2_red < 1.05
    # derived nu_s1 error = analytic propagation through (nu_ref, K) incl. covariance
    i, j = model.idx["nu_ref"], model.idx["K_s1"]
    J = np.array([1 + r.values["K_s1"] * 1e-6, r.values["nu_ref"] * 1e-6])
    C = r.cov[np.ix_([i, j], [i, j])]
    assert r.derived["nu_s1"][1] == pytest.approx(np.sqrt(J @ C @ J), rel=1e-3)
    assert r.derived["K_s1"][0] == pytest.approx(r.values["K_s1"])


def test_two_sample_lines_and_exp_gauss_shapes():
    model = TFModel(CFG_2["model"])
    B0 = 8.0
    tr = {"A": 0.28, "phi": 0.0, "nu_ref": GAMMA_MU * B0 * (1 + 90e-6), "lambda_Ag": 0.08, "dphi_Ag": 0.0,
          "K_s1": -6000.0, "lambda_s1": 1.5, "frac_s1": 0.35, "dphi_s1": 0.0,
          "K_s2": 9000.0, "sigma_s2": 3.0, "frac_s2": 0.35, "dphi_s2": 0.0}
    run = synthetic_run(model, tr, B0=B0, seed=21)
    data = reduce_run(run, CFG_2, TRUE_PHASES)
    r = fit_run(data, model, start_params(model, CFG_2, data), CFG_2)
    assert r.valid
    assert_pulls(r, tr, ["nu_ref", "K_s1", "lambda_s1", "frac_s1", "K_s2", "sigma_s2", "frac_s2"])
    f_ag, f_ag_err = r.derived["f_Ag"]
    assert abs(f_ag - 0.30) < 4 * f_ag_err


def test_pull_distribution():
    """Errors are right on average: pulls over 12 independent runs have mean ~0 and rms ~1."""
    model = TFModel(CFG_1["model"])
    tr = truth_1(7.0, -3000.0, 3.0, 0.5)
    pulls = {n: [] for n in ("nu_ref", "K_s1", "sigma_s1", "frac_s1", "lambda_Ag")}
    for seed in range(100, 112):
        run = synthetic_run(model, tr, B0=7.0, n0=15.0, seed=seed)
        data = reduce_run(run, CFG_1, TRUE_PHASES)
        r = fit_run(data, model, start_params(model, CFG_1, data), CFG_1)
        for n in pulls:
            pulls[n].append((r.values[n] - tr[n]) / r.errors[n])
    for n, p in pulls.items():
        p = np.array(p)
        assert abs(p.mean()) < 3 / np.sqrt(len(p)) + 0.15, f"{n}: mean pull {p.mean():.2f}"
        assert 0.5 < p.std(ddof=1) < 1.6, f"{n}: pull rms {p.std(ddof=1):.2f}"


def test_phase_calibration_from_reference():
    model = TFModel(CFG_1["model"])
    run = synthetic_run(model, truth_1(6.5), seed=31)
    phases, per, _ = calibrate_phases(run, CFG_1, model)
    for n in DET_NAMES[1:]:                       # relative to F1 (a common offset is absorbed by phi)
        d_fit = (phases[n] - phases["F1"] + 180) % 360 - 180
        d_true = (TRUE_PHASES[n] - TRUE_PHASES["F1"] + 180) % 360 - 180
        err = np.hypot(per[n].errors["phi"], per["F1"].errors["phi"])
        assert abs(d_fit - d_true) < 4 * err, f"{n}: {d_fit:.2f} vs {d_true:.2f} +- {err:.2f}"
    # the pipeline with these phases recovers the physics
    an = analyse(synthetic_run(model, truth_1(6.5), seed=32), CFG_1, model, phases=phases)
    assert_pulls(an.result, truth_1(6.5), ["nu_ref", "K_s1", "sigma_s1", "frac_s1"])


def test_global_fit_shared_parameters():
    model = TFModel(CFG_1["model"])
    Ks = [-1500.0, -2500.0, -3500.0]
    truths = [truth_1(6.5, K, 3.0, 0.55) for K in Ks]
    datasets, singles = [], []
    for k, tr in enumerate(truths):
        run = synthetic_run(model, tr, B0=6.5, run=100 + k, seed=40 + k, n0=20.0)
        d = reduce_run(run, CFG_1, TRUE_PHASES)
        datasets.append(d)
        singles.append(fit_run(d, model, start_params(model, CFG_1, d), CFG_1))
    template = [parse_param(n, model.specs[n]) for n in model.names]
    per_run = [params_from_values(model, s.values, template) for s in singles]
    shared = {"frac_s1", "lambda_Ag", "sigma_s1"}
    res, m = fit_global(datasets, model, per_run, shared)
    assert m.valid
    for r, tr, s in zip(res, truths, singles):
        assert_pulls(r, tr, ["K_s1", "nu_ref", "frac_s1", "sigma_s1"])
        assert r.values["frac_s1"] == res[0].values["frac_s1"]           # really one parameter
        assert r.errors["frac_s1"] < s.errors["frac_s1"]                  # and better determined
    gchi2, gndf = res[0].global_chi2
    assert 0.95 < gchi2 / gndf < 1.05


# ------------------------------------------------------------------------------------------------ FFT
def test_fft_line_positions_and_phase():
    model = TFModel(CFG_1["model"])
    tr = truth_1(6.5, -2500.0, 1.0, 0.5)
    tr["phi"] = 40.0
    run = synthetic_run(model, tr, B0=6.5, noiseless=True)
    data = reduce_run(run, CFG_1, TRUE_PHASES)
    sp = spectrum(data.t, data.z, data.nu_rrf, data.B0, "medium", 17, phi_deg=40.0, dt=data.pack_us)
    nu_s = tr["nu_ref"] * (1 - 2500e-6)
    for nu in (tr["nu_ref"], nu_s):
        win = np.abs(sp.nu - nu) < 0.5
        peak = sp.nu[win][np.argmax(sp.re[win])]
        assert abs(peak - nu) < 0.01                                       # MHz
        assert sp.re[win].max() > 0                                        # absorptive after correction
    dB = (tr["nu_ref"] / GAMMA_MU - 6.5) * 1e3
    assert sp.dB_mT[np.argmax(sp.re)] == pytest.approx(dB, abs=0.05)       # Ag at +0.585 mT


# ------------------------------------------------------------------------------------------------ files
def test_csv_upsert_and_phase_config(tmp_path):
    model = TFModel(CFG_1["model"])
    run = synthetic_run(model, truth_1(), seed=5)
    data = reduce_run(run, CFG_1, TRUE_PHASES)
    r = fit_run(data, model, start_params(model, CFG_1, data), CFG_1)
    csv = tmp_path / "fits.csv"
    row = make_row(data, r, model)
    upsert(csv, row)
    upsert(csv, row)
    assert list(fitted(csv)) == [1]
    bad = dict(row, extra=1)
    with pytest.raises(ValueError):
        upsert(csv, bad)

    cfg_file = tmp_path / "c.toml"
    src = os.path.join(os.path.dirname(__file__), "..", "config.toml")
    cfg_file.write_text(open(src, encoding="utf-8").read(), encoding="utf-8")
    write_phases(cfg_file, "6.5", TRUE_PHASES, "test")
    write_phases(cfg_file, "6.5", {k: v + 1 for k, v in TRUE_PHASES.items()}, "test again")
    cfg = load_config(cfg_file)
    ph, key = phases_for_field(cfg, 6.51)
    assert key == "6.5" and ph["F2"] == pytest.approx(TRUE_PHASES["F2"] + 1)
    assert phases_for_field(cfg, 12.0) == (None, None)     # no stored phases there (config.toml has 3-9.5 T)
