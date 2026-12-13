"""Detector phases from a reference run, for combining F1..F8 in the RRF.

    python fit_phases.py RUN [--config config.toml] [--data-dir DIR] [--write]

Steps (see hal9500/pipeline.py): FFT phase at its tallest point per counter -> combined fit of the configured
model -> per-counter refit with only A and phi free. Prints phases, per-counter asymmetries and chi2.
--write stores them as [phases."<B0>"] in the config, used for every run at that field (+- match_tol_T).

Use a reference run at each field, with the same t0 settings as the data: a counter's phase includes
2 pi nu * (its t0 error), which changes by ~70 deg between 6 and 9 T for a 0.5 ns t0 error.
"""
import argparse

from hal9500.config import load_config, write_phases
from hal9500.io import find_run_file, load_run
from hal9500.model import TFModel
from hal9500.pipeline import calibrate_phases, check_field
from hal9500.plots import fmt_ve


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("--config", default=None)
    ap.add_argument("--data-dir", default=None)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    cfg = load_config(a.config)
    run = load_run(find_run_file(a.run, a.data_dir or cfg["data"]["dir"], cfg["data"]["pattern"]))
    check_field(run, cfg)
    model = TFModel(cfg["model"])
    phases, per, comb = calibrate_phases(run, cfg, model)
    print(f"reference run {run.run} '{run.title}'  B0 = {run.B0} T  T = {run.T} K")
    print(f"combined fit: chi2/ndf = {comb.chi2_red:.4f}, nu_Ag = {fmt_ve(comb.values['nu_ref'], comb.errors['nu_ref'])} MHz")
    print(f"{'det':4s} {'phase (deg)':>16s} {'A_i':>16s} {'chi2/ndf':>9s}")
    for n, r in per.items():
        print(f"{n:4s} {fmt_ve(phases[n], r.errors['phi']):>16s} {fmt_ve(r.values['A'], r.errors['A']):>16s} "
              f"{r.chi2_red:9.4f}")
    key = f"{run.B0:.2f}".rstrip("0").rstrip(".")
    print(f'\n[phases."{key}"]   # from run {run.run}')
    for n, v in phases.items():
        print(f"{n} = {v:.2f}")
    if a.write:
        write_phases(cfg["_path"], key, phases, f"from run {run.run} ({run.title}), t0 as in [detectors]")
        print(f"written to {cfg['_path']}")


if __name__ == "__main__":
    main()
