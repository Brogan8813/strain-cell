"""Fit many runs; one CSV row each; trend plots K(T), lambda/sigma(T), fractions(T) grouped by field.

    python batch.py --runs 2001-2010,2015 [--refit] [--no-png]      fit a run list
    python batch.py --watch [--interval 60]                         poll the data folder, fit new runs

A run already in the CSV is skipped unless --refit (run lists), or (when watching) its file changed since it was
fitted: the DAQ rewrites the file on intermediate dumps. A watched file is only fitted once its size and
time stamp are unchanged between two polls. CSV and plot locations: [data] csv / plots in the config.
Ctrl-C stops watching.
"""
import argparse
import glob
import os
import re
import time
import traceback
from pathlib import Path

from hal9500.config import load_config
from hal9500.io import find_run_file
from hal9500.model import TFModel
from hal9500.pipeline import FieldOutsideRange, analyse
from hal9500.plots import quicklook_figure, trend_plots
from hal9500.table import fitted, make_row, upsert


def parse_runs(s):
    out = []
    for part in s.split(","):
        if "-" in part:
            a, b = map(int, part.split("-"))
            out += range(a, b + 1)
        elif part.strip():
            out.append(int(part))
    return out


def fit_one(path, cfg, model, args):
    t0 = time.perf_counter()
    an = analyse(path, cfg, model)
    row = make_row(an.data, an.result, model)
    upsert(cfg["data"]["csv"], row)
    if not args.no_png:
        quicklook_figure(an, Path(cfg["data"]["plots"]) / f"quicklook_{an.data.run}.png", cfg["fft"])
    r = an.result
    k = "  ".join(f"K_{c}={r.values[f'K_{c}']:+.0f}+-{r.errors[f'K_{c}']:.0f}" for c in model.comp_names()
                  if c != model.ref)
    print(f"run {an.data.run:6d}  T={an.data.T:8.4f} K  B0={an.data.B0:.3f} T  {k}  chi2r={r.chi2_red:.3f}"
          f"{'' if r.valid else '  FIT NOT VALID'}{'  AT LIMIT: ' + ' '.join(sorted(r.at_limit)) if r.at_limit else ''}"
          f"  ({time.perf_counter() - t0:.1f} s)", flush=True)


def update_trends(cfg, model):
    out = Path(cfg["data"]["plots"]) / "trends.png"
    if trend_plots(cfg["data"]["csv"], out, model.ref):
        print(f"  trends -> {out}")


def run_number(path, pattern):
    """Run number from a file name, using the {run} position of the glob pattern."""
    rx = re.escape(pattern).replace(r"\*", ".*").replace(r"\{run:04d\}", r"(\d+)").replace(r"\{run\}", r"(\d+)")
    m = re.fullmatch(rx, os.path.basename(path))
    return int(m.group(1)) if m else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", default=None)
    ap.add_argument("--watch", action="store_true")
    ap.add_argument("--interval", type=float, default=60.0)
    ap.add_argument("--refit", action="store_true")
    ap.add_argument("--no-png", action="store_true")
    ap.add_argument("--config", default=None)
    ap.add_argument("--data-dir", default=None)
    args = ap.parse_args()
    cfg = load_config(args.config)
    if args.data_dir:
        cfg["data"]["dir"] = args.data_dir
    model = TFModel(cfg["model"])
    print(f"CSV: {cfg['data']['csv']}\nplots: {cfg['data']['plots']}")

    if args.runs:
        done = fitted(cfg["data"]["csv"])
        for rn in parse_runs(args.runs):
            if rn in done and not args.refit:
                print(f"run {rn}: already in CSV (use --refit)")
                continue
            try:
                fit_one(find_run_file(rn, cfg["data"]["dir"], cfg["data"]["pattern"]), cfg, model, args)
            except FieldOutsideRange as e:
                print(f"skipped: {e}")
            except Exception as e:                                       # keep going through the list
                print(f"run {rn}: FAILED: {e}")
                traceback.print_exc()
        update_trends(cfg, model)

    if args.watch:
        pattern = cfg["data"]["pattern"]
        globpat = os.path.join(cfg["data"]["dir"], re.sub(r"\{run[^}]*\}", "*", pattern))
        print(f"watching {globpat} every {args.interval:.0f} s (Ctrl-C to stop)")
        seen = {}                                                        # path -> (size, mtime) at last poll
        try:
            while True:
                done = fitted(cfg["data"]["csv"])
                new = False
                for path in sorted(glob.glob(globpat)):
                    st = os.stat(path)
                    sig = (st.st_size, st.st_mtime)
                    stable = seen.get(path) == sig
                    seen[path] = sig
                    rn = run_number(path, pattern)
                    if rn is None or not stable:
                        continue
                    if rn in done and st.st_mtime <= done[rn] + 1:
                        continue
                    try:
                        fit_one(path, cfg, model, args)
                        new = True
                    except FieldOutsideRange as e:
                        print(f"skipped: {e}")
                    except Exception as e:
                        print(f"run {rn}: FAILED: {e}")
                    done[rn] = st.st_mtime
                if new:
                    update_trends(cfg, model)
                time.sleep(args.interval)
        except KeyboardInterrupt:
            print("stopped")


if __name__ == "__main__":
    main()
