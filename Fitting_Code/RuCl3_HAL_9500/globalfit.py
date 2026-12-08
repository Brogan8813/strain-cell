"""Global fit: several runs, one chi2, some parameters shared across all of them.

    python globalfit.py RUNS [--share frac_s1,lambda_Ag] [--csv out.csv] [--minos] [--config ...]

RUNS like 2001-2005,2010. Shared = parameters with `share = true` in the config, plus --share.
Every run is first fitted alone (start values, and the comparison below); then the joint fit.
Output: shared values once, a per-run table, a CSV (default [data] plots/global_<runs>.csv) and its trend plot.

Is sharing justified? chi2_global - sum(chi2_single) is ~ chi2 with (n_runs - 1) * n_shared degrees of
freedom if the shared parameters really are equal in all runs; the p-value is printed.
Physics: share what the sample and setup fix (e.g. fractions at one field, the Ag rate), not A across
fields (the timing-resolution loss depends on frequency), and not K or rates across temperatures.
"""
import argparse
from pathlib import Path

from scipy.stats import chi2 as chi2_dist

from batch import parse_runs
from hal9500.config import load_config
from hal9500.fit import fit_global, params_from_values, parse_param
from hal9500.model import TFModel
from hal9500.pipeline import analyse
from hal9500.plots import fmt_ve, trend_plots
from hal9500.table import make_row, upsert


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs")
    ap.add_argument("--share", default="")
    ap.add_argument("--csv", default=None)
    ap.add_argument("--minos", action="store_true")
    ap.add_argument("--config", default=None)
    ap.add_argument("--data-dir", default=None)
    a = ap.parse_args()
    cfg = load_config(a.config)
    model = TFModel(cfg["model"])
    runs = parse_runs(a.runs)
    template = [parse_param(n, model.specs[n]) for n in model.names]      # limits, fix and share flags
    shared = {p.name for p in template if p.share}
    shared |= {s.strip() for s in a.share.split(",") if s.strip()}
    bad = shared - set(model.names)
    if bad:
        raise SystemExit(f"unknown parameter(s) {sorted(bad)}; model parameters: {model.names}")
    if not shared:
        raise SystemExit("nothing shared: set share = true in the config or use --share")

    singles = []
    for rn in runs:
        an = analyse(rn, cfg, model, data_dir=a.data_dir)
        singles.append(an)
        print(f"single fit run {rn}: chi2/ndf = {an.result.chi2:.1f}/{an.result.ndf:.0f}  ({an.data.phase_source})")
    datasets = [s.data for s in singles]
    per_run = [params_from_values(model, s.result.values, template) for s in singles]
    results, m = fit_global(datasets, model, per_run, shared, minos=a.minos)

    g_chi2, g_ndf = results[0].global_chi2
    s_chi2 = sum(s.result.chi2 for s in singles)
    n_free_shared = sum(1 for n in shared if not m.fixed[n])
    dndf = (len(runs) - 1) * n_free_shared
    p = chi2_dist.sf(g_chi2 - s_chi2, dndf) if dndf > 0 else float("nan")
    print(f"\nglobal fit: chi2/ndf = {g_chi2:.1f}/{g_ndf:.0f} = {g_chi2 / g_ndf:.4f}  valid={m.valid}")
    print(f"sharing test: chi2_global - sum chi2_single = {g_chi2 - s_chi2:.1f} for {dndf} dof  (p = {p:.3g})")
    print("shared:")
    for n in sorted(shared):
        print(f"  {n:14s} {fmt_ve(results[0].values[n], results[0].errors[n])}"
              f"{'  (fixed)' if n in results[0].fixed else ''}")
    per_names = [n for n in model.names if n not in shared and not (n.startswith("dphi_") and n in results[0].fixed)]
    print("per run:")
    print("  run     T(K)    B0(T)  " + "  ".join(f"{n:>18s}" for n in per_names))
    for r, d in zip(results, datasets):
        print(f"  {d.run:<6d} {d.T:7.4f} {d.B0:7.3f}  " +
              "  ".join(f"{fmt_ve(r.values[n], r.errors[n]):>18s}" for n in per_names))

    csv_path = a.csv or str(Path(cfg["data"]["plots"]) / f"global_{a.runs.replace(',', '_')}.csv")
    if Path(csv_path).exists():
        Path(csv_path).unlink()
    for r, d in zip(results, datasets):
        upsert(csv_path, make_row(d, r, model))
    png = trend_plots(csv_path, csv_path.replace(".csv", ".png"), model.ref)
    print(f"wrote {csv_path}\n      {png}")


if __name__ == "__main__":
    main()
