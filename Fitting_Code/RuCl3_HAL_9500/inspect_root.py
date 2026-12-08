"""Print the structure of MusrRoot file(s) before trusting any analysis of them.

    python inspect_root.py FILE_OR_RUN [more ...] [--data-dir DIR] [--edges]

One argument: the full tree (histograms, header strings, parsed run/T/B/t0/bin width/detectors).
Several: a one-line-per-run table, to see whether header t0's, fields and temperatures are consistent.
--edges also prints, per detector, where the counts rise at the muon arrival (half-height of the edge)
and the pre-t0 background, to compare with the header t0.
"""
import argparse

import numpy as np

from hal9500.config import load_config
from hal9500.io import describe, find_run_file, load_run


def edge_report(run):
    """Half-height of the rising edge of each positron histogram, and the flat pre-t0 background."""
    print("\n  rising edge (half height, 2-bin smoothing) vs header t0; pre-t0 background:")
    for d in run.detectors:
        if d.junk or d.counts is None:
            continue
        c = d.counts
        t0 = int(round(d.t0))
        bkg = c[500:t0 - 1000].mean()
        plateau = c[t0 + 100:t0 + 600].mean()          # average over ~10 precession periods
        sm = np.convolve(c[t0 - 400:t0 + 200], np.ones(2) / 2, mode="same")
        rise = t0 - 400 + int(np.argmax(sm > bkg + 0.5 * (plateau - bkg)))
        print(f"    {d.name}: header t0 {d.t0:8.1f}   edge {rise:6d}  ({rise - d.t0:+6.1f} bins = "
              f"{(rise - d.t0) * run.bin_ns:+.3f} ns)   bkg {bkg:.4f}/bin  plateau {plateau:.2f}/bin "
              f"(bkg/plateau {bkg / plateau:.2e})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--config", default=None)
    ap.add_argument("--data-dir", default=None)
    ap.add_argument("--edges", action="store_true")
    a = ap.parse_args()
    cfg = load_config(a.config)
    data_dir = a.data_dir or cfg["data"]["dir"]
    paths = [find_run_file(r, data_dir, cfg["data"]["pattern"]) for r in a.runs]

    if len(paths) == 1:
        print(describe(paths[0]))
        if a.edges:
            edge_report(load_run(paths[0]))
        return
    for p in paths:
        r = load_run(p)
        t0s = " ".join(f"{d.t0:.0f}" for d in r.detectors if not d.junk)
        print(f"{r.run:6d}  T={r.T:8.4f} K  B0={r.B0:7.4f} T  bin={r.bin_ns:.6f} ns  "
              f"ndet={sum(not d.junk for d in r.detectors)}  t0: {t0s}   '{r.title}'")
        if a.edges:
            edge_report(r)


if __name__ == "__main__":
    main()
