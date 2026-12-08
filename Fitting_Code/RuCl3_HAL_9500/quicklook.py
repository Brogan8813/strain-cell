"""Quick look at one run: RRF asymmetry, FFT vs B - B0 and the fit, in one PNG.

    python quicklook.py RUN [--config config.toml] [--data-dir DIR] [--out PNG] [--minos] [--rrf MHz]

RUN is a run number (found with [data] pattern in [data] dir) or a path to a .root file.
Prints the fit summary; the PNG goes to [data] plots/quicklook_RUN.png unless --out is given.
"""
import argparse
import time
from pathlib import Path

t_start = time.perf_counter()

from hal9500.config import load_config  # noqa: E402
from hal9500.plots import fmt_ve, quicklook_figure  # noqa: E402
from hal9500.pipeline import analyse  # noqa: E402


def summary(an):
    r, m = an.result, an.model
    out = [f"run {an.data.run}  '{an.data.title}'  T={an.data.T} K  B0={an.data.B0} T  RRF {an.data.nu_rrf:.4f} MHz",
           f"phases: {an.data.phase_source}",
           f"chi2/ndf = {r.chi2:.1f}/{r.ndf:.0f} = {r.chi2_red:.4f}   valid={r.valid}"]
    for n in m.names:
        if n.startswith("dphi_") and n in r.fixed:
            continue
        v, e = r.values[n], r.errors[n]
        mn = f"   minos {r.minos[n][0]:+.3g}/{r.minos[n][1]:+.3g}" if r.minos and n in r.minos else ""
        out.append(f"  {n:14s} {fmt_ve(v, e)}{'  (fixed)' if n in r.fixed else ''}{'  AT LIMIT' if n in r.at_limit else ''}{mn}")
    for c in m.comp_names():
        out.append(f"  {c:6s} nu = {fmt_ve(*r.derived[f'nu_{c}'])} MHz   B - B0 = {fmt_ve(*r.derived[f'dB_{c}'])} mT"
                   f"   f = {fmt_ve(*r.derived[f'f_{c}'])}")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("--config", default=None)
    ap.add_argument("--data-dir", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--minos", action="store_true")
    ap.add_argument("--rrf", type=float, default=None, help="RRF frequency [MHz] (overrides config)")
    a = ap.parse_args()
    cfg = load_config(a.config)
    if a.rrf:
        cfg["rrf"]["freq_MHz"] = a.rrf
    an = analyse(a.run, cfg, minos=a.minos or None, data_dir=a.data_dir)
    print(summary(an))
    out = a.out or str(Path(cfg["data"]["plots"]) / f"quicklook_{an.data.run}.png")
    quicklook_figure(an, out, cfg["fft"])
    print(f"wrote {out}   ({time.perf_counter() - t_start:.1f} s total)")


if __name__ == "__main__":
    main()
