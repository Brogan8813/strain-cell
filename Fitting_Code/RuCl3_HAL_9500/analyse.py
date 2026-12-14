"""alpha-RuCl3 on HAL-9500: fit every run and overlay all the fits.

    python analyse.py            (or the VS Code Run button; settings below)

Every run file in DATA is fitted with the config whose [data] field_range_T holds its header field (config.toml for
the high-field runs, config_wtf.toml for weak TF), exactly as quicklook.py / batch.py fit it, and its row is put in
that config's CSV (results/fits.csv, results/wtf/fits_wtf.csv).

Outputs (figures/)
    overlay_fields_<kind>.png   every high-field run on one axis, data (solid) and fit (dashed, same colour):
                                top against B - B_Ag (mT), bottom against B / B_Ag - 1 (%), where lines whose shift
                                scales with the field fall on top of each other
    overlay_wtf_<kind>.png      every weak-TF run on one axis against B - B_Ag (mT), same style
    overlay_B0_<kind>.png       every run against B - B0 (G), B0 = header field: nothing referenced to the fitted Ag
                                line. High field and weak TF in their own panels, vertical scale set by the sample
                                lines (B0_YSCALE; the Ag peak runs off the top); bottom panel: every run zoomed on
                                the Ag line at full scale, so its position and size can be compared. Fitted Ag dotted
    unscaled_overlay_<kind>.png the base-temperature (coldest) run at each field, one panel per field, all on the same
                                B - B0 axis in G (nothing scaled by the field or referenced to Ag), raw, each panel's
                                own full vertical scale (UNSCALED_SHAREY); data solid, fit dashed, fitted Ag dotted
    normalised_overlay_<kind>.png   the same base-temperature runs at high field against B / B0 - 1 (%), B0 = header
                                field: top, all overlaid (vertical scale from the sample lines, Ag runs off the top);
                                below, one panel per field on the same axis, full scale. Weak TF left out (its lines
                                sit at +9 % and +50 %)
    field_sets_<kind>.png       one panel per high field, highest (9.5 T) first: every run at that field overlaid,
                                colour = temperature (coldest blue, then green, warmest red), data solid, fit dashed, fitted Ag dotted,
                                against B / B0 - 1 (%); the legend gives each run's fitted phase and chi2/ndf
    overlay_time.png            Re of the signal in the frame rotating with each run's Ag line (phase removed),
                                data points and fit, early times: high field on top, weak TF below
    rates.png                   every fitted relaxation rate (lambda_Ag, sigma_s1, ...) of the base-temperature high-field
                                runs against B0 (RATE_X): one row per line, each on its own y axis, rate (left) and
                                relative width rate / (2 pi nu) in ppm (right); then the fractions; open = at a bound
                                or line too weak (RATE_MIN_FRAC); bottom: static rms width of the whole sample
                                line. rates_wtf.png: the same for weak TF against T. Printed as a table at the end too
    rates_T.png                 the same against T for the fields measured at more than one temperature, one curve per
                                field; bottom: the extra relaxation of the spin-gap analysis with the gap-model curves
    gap.png                     spin gap (settings GAP_*): each run refitted with its field's base-temperature line
                                frozen, times an extra relaxation (lambda_x), with every shift and width scaled by s =
                                M(T)/M(base). lambda_x and 1 - s against T and 1/T, fitted over all fields with a power
                                law C T^n (gapless) and activated laws C exp(-Delta/T), one Delta or Delta = a (B - Bc);
                                and the static rms width at base temperature against B0. Printed as tables too.
                                Thermally excited excitations reduce M (1 - s ~ their number) and make the local field
                                fluctuate (lambda_x ~ their number x correlation time): gapped ~ exp(-Delta/T), steep and
                                slower to start at higher field (the gap grows with B); gapless ~ T^n at every field.
                                Two finite-T points at one field fit either law exactly: the comparison needs the global
                                fit over fields, and more temperatures to be decisive.
    (<kind> = re: phase-corrected Re FFT (line positions), mag: |FFT|, power: |FFT|^2)
    quicklook_<run>.png         per run, in each config's plots folder (if QUICKLOOKS)
FFT settings (apodisation, padding) are each config's [fft]; data and fit go through the same transform.
"""
import re
import time
from pathlib import Path

import numpy as np

# ------------------------------------------------------------------------------------------------- settings: data
HERE = Path(__file__).resolve().parent
DATA = HERE                                     # folder with the run files
CONFIGS = ["config.toml", "config_wtf.toml"]   # each run goes to the first config whose field_range_T holds B0
RUNS = None                                     # None = every run file in DATA; or a list, e.g. [1833, 1834]
QUICKLOOKS = True                               # also write the per-run quick-look PNG

# ---------------------------------------------------------------------------------------------- settings: display
SPECTRA = ["re", "power"]                       # any of "re", "mag", "power": one figure each
NORMALISE = "none"                              # "none": raw (asymmetry units); "A": each run divided by its fitted A
FIELDS_RANGE_mT = (-60.0, 20.0)                 # B - B_Ag range, high-field overlay
FIELDS_RANGE_PCT = (-1.2, 0.3)                  # B / B_Ag - 1 range (%), high-field overlay
WTF_RANGE_mT = (-30.0, 30.0)                    # B - B_Ag range, weak-TF overlay (mirror line at ~ -2 B0)
B0_RANGE_G = (-700.0, 200.0)                    # B - B0 range (G), all-runs overlay against the header field
B0_ZOOM_G = (-60.0, 100.0)                      # B - B0 range (G) of its lower panel, zoomed on the Ag line
B0_YSCALE = "sample"                            # "sample": y-limits from the sample lines (Ag runs off the top);
                                                # "full": from everything, Ag included
UNSCALED_RANGE_G = (-700.0, 200.0)              # B - B0 range (G) of unscaled_overlay: the same for every field
NORM_RANGE_PCT = (-1.3, 0.3)                    # B / B0 - 1 range (%) of normalised_overlay (high-field runs only)
UNSCALED_SHAREY = False                         # True: one vertical scale for all panels too
AG_MASK_FRAC = 0.10                             # Ag region (ignored for "sample"): fitted Ag spectrum > this x peak
RATE_X = "B0"                                   # x axis of rates.png (high field): "B0" or "T"; rates_wtf.png uses T
RATE_MIN_FRAC = 0.02                            # rates of lines weaker than this are drawn open (not meaningful)
GAP_EXTRA = "exp"                               # spin-gap broadening of the frozen base-T line: "exp" = extra
                                                # exp(-lambda_x t) (fluctuating fields, Lorentzian); "gauss" = extra
                                                # static width, exp(-sigma_x^2 t^2 / 2), sigma_x^2 fitted
GAP_SCALE = True                                # also fit s: every sample shift K_k scaled by s = M(T)/M(base)
GAP_SCALE_WIDTH = True                          # ... and every sample width sigma_k by the same s (static width ~ M)
GAP_FREE_SHIFT = True                           # also fit a common translation dppm of every line, Ag included (the
                                                # magnet is re-ramped between temperatures: persistent-mode field not
                                                # reproducible to ppm); False: same nu_ref as the base run
GAP_BC_T = 7.3                                  # critical field (T) of the "act. Delta(B)" model, Delta = a (B - Bc)
GAP_SIGNIF_DCHI2 = 6.0                          # a gap model (2 parameters) counts as seen if it beats y = 0 by this
TIME_RANGE_us = (0.0, 0.5)                      # overlay_time.png
TIME_BIN_ns = 4.0                               # data points shown every TIME_BIN_ns (display only)
SHOW = False                                    # True: also open the figures in windows

import matplotlib                               # noqa: E402

if not SHOW:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt                 # noqa: E402
from matplotlib.lines import Line2D             # noqa: E402

from hal9500.config import load_config          # noqa: E402
from hal9500.fft import spectrum                 # noqa: E402
from hal9500.io import find_run_file, load_run  # noqa: E402
from hal9500.model import TFModel               # noqa: E402
from hal9500.pipeline import analyse, on_grid   # noqa: E402
from hal9500.plots import fmt_T, quicklook_figure  # noqa: E402
from hal9500.table import make_row, upsert      # noqa: E402

KIND_LABEL = {"re": "Re FFT, phase corrected", "mag": "|FFT|", "power": "power |FFT|²"}


# ------------------------------------------------------------------------------------------------- fitting
def run_numbers(cfg):
    """RUNS, or every file in DATA matching [data] pattern."""
    if RUNS is not None:
        return list(RUNS)
    pat = cfg["data"]["pattern"]
    rx = re.escape(pat).replace(r"\*", ".*").replace(r"\{run:04d\}", r"(\d+)")
    return sorted({int(m[1]) for p in DATA.glob(pat.replace("{run:04d}", "*")) if (m := re.fullmatch(rx, p.name))})


def config_for(B0, cfgs):
    for name, cfg in cfgs:
        rng = cfg["data"].get("field_range_T") or []
        if len(rng) != 2 or rng[0] <= B0 <= rng[1]:
            return name, cfg
    return None, None


def fit_all():
    cfgs = [(name, load_config(HERE / name)) for name in CONFIGS]
    models = {name: TFModel(cfg["model"]) for name, cfg in cfgs}
    out = []
    for num in run_numbers(cfgs[0][1]):
        try:
            run = load_run(find_run_file(num, DATA, cfgs[0][1]["data"]["pattern"]))
        except FileNotFoundError as e:
            print(e)
            continue
        name, cfg = config_for(run.B0, cfgs)
        if cfg is None:
            print(f"run {num}: B0 = {run.B0:g} T is in no config's field_range_T: skipped")
            continue
        t0 = time.perf_counter()
        an = analyse(run, cfg, models[name])
        an.cfg = cfg                              # FFT settings, for the Ag region of overlay_B0
        upsert(cfg["data"]["csv"], make_row(an.data, an.result, an.model))
        if QUICKLOOKS:
            quicklook_figure(an, Path(cfg["data"]["plots"]) / f"quicklook_{run.run}.png", cfg["fft"])
        out.append((name, an))
        r = an.result
        lines = "  ".join(f"{c}: {r.derived[f'dB_{c}'][0] - r.derived['dB_' + an.model.ref][0]:+7.2f} mT "
                          f"f={r.derived[f'f_{c}'][0]:.3f}" for c in an.model.comp_names() if c != an.model.ref)
        print(f"run {run.run}  {run.B0:6.3f} T  {fmt_T(run.T):>9s}  [{name}]  chi2r = {r.chi2_red:.3f}"
              f"{'' if r.valid else '  NOT VALID'}{'  AT LIMIT: ' + ' '.join(sorted(r.at_limit)) if r.at_limit else ''}"
              f"   {lines}   ({time.perf_counter() - t0:.1f} s)", flush=True)
    return out


# ------------------------------------------------------------------------------------------------- figures
def colours(n):
    """plasma without its pale end (as the KYbSe2 overlays)."""
    return [plt.get_cmap("plasma")(x) for x in np.linspace(0.0, 0.78, max(n, 2))][:n]


def y_of(spec, kind, A):
    y = {"re": spec.re, "mag": spec.mag, "power": spec.mag ** 2}[kind]
    if NORMALISE == "A":
        y = y / (A ** 2 if kind == "power" else A)
    return y


def ag_offset_mT(an):
    """(B_Ag - B0) in mT and B_Ag in T, from the fit."""
    ref = an.model.ref
    return an.result.derived[f"dB_{ref}"][0], an.result.derived[f"B_{ref}"][0]


def label(an):
    return f"{an.data.B0:g} T, {fmt_T(an.data.T)} (run {an.data.run})"


def style_legend(ax, handles):
    proxies = [Line2D([], [], color="0.6", lw=2.2, alpha=0.6, label="data"),
               Line2D([], [], color="0.3", lw=1.2, ls="--", label="fit, same transform")]
    ax.legend(handles=handles + proxies, fontsize=8, frameon=False, loc="upper left")


def ylabel(kind):
    return KIND_LABEL[kind] + (" / A" if NORMALISE == "A" and kind != "power" else
                               " / A²" if NORMALISE == "A" else " (asymmetry units)")


def plot_fields(ans, kind, path):
    ans = sorted(ans, key=lambda a: (a.data.B0, a.data.T or 0))
    cols = colours(len(ans))
    fig, axes = plt.subplots(2, 1, figsize=(11, 9), layout="constrained")
    handles = []
    for an, c in zip(ans, cols):
        off, B_ag = ag_offset_mT(an)
        A = an.result.values["A"]
        for ax, scale, rng in ((axes[0], 1.0, FIELDS_RANGE_mT), (axes[1], 100.0 / (B_ag * 1e3), FIELDS_RANGE_PCT)):
            for sp, ls, lw, al in ((an.spec, "-", 2.2, 0.55), (an.spec_fit, "--", 1.2, 1.0)):
                x = (sp.dB_mT - off) * scale
                k = (x >= rng[0]) & (x <= rng[1])
                h, = ax.plot(x[k], y_of(sp, kind, A)[k], ls=ls, lw=lw, alpha=al, color=c)
        handles.append(Line2D([], [], color=c, lw=2.2, label=label(an)))
    axes[0].set_xlabel(r"$B - B_\mathrm{Ag}$ (mT)")
    axes[0].set_xlim(FIELDS_RANGE_mT)
    axes[1].set_xlabel(r"$B / B_\mathrm{Ag} - 1$ (%)")
    axes[1].set_xlim(FIELDS_RANGE_PCT)
    axes[0].set_title("against the shift from the fitted Ag line", fontsize=10)
    axes[1].set_title("against the relative shift: lines with K independent of field overlap", fontsize=10)
    for ax in axes:
        ax.axvline(0, color="0.5", lw=0.8)
        ax.axhline(0, color="0.8", lw=0.6)
        ax.set_ylabel(ylabel(kind))
        ax.grid(alpha=0.3)
    style_legend(axes[0], handles)
    fig.suptitle(f"alpha-RuCl3, HAL-9500, high field: {KIND_LABEL[kind]}, data and fit of every run "
                 f"({'normalised by A' if NORMALISE == 'A' else 'raw, nothing normalised'})", fontsize=11)
    save(fig, path)


def plot_wtf(ans, kind, path):
    ans = sorted(ans, key=lambda a: (a.data.T or 0, a.data.run))
    cols = colours(len(ans))
    fig, ax = plt.subplots(figsize=(11, 5.5), layout="constrained")
    handles = []
    for an, c in zip(ans, cols):
        off, _ = ag_offset_mT(an)
        A = an.result.values["A"]
        for sp, ls, lw, al in ((an.spec, "-", 2.2, 0.55), (an.spec_fit, "--", 1.2, 1.0)):
            x = sp.dB_mT - off
            k = (x >= WTF_RANGE_mT[0]) & (x <= WTF_RANGE_mT[1])
            ax.plot(x[k], y_of(sp, kind, A)[k], ls=ls, lw=lw, alpha=al, color=c)
        handles.append(Line2D([], [], color=c, lw=2.2, label=label(an)))
    ax.axvline(0, color="0.5", lw=0.8)
    ax.axhline(0, color="0.8", lw=0.6)
    ax.set_xlim(WTF_RANGE_mT)
    ax.set_xlabel(r"$B - B_\mathrm{Ag}$ (mT)   (the line near $-2B_0$ is the counter-rotating image, in the fit too)")
    ax.set_ylabel(ylabel(kind))
    ax.grid(alpha=0.3)
    style_legend(ax, handles)
    ax.set_title(f"alpha-RuCl3, HAL-9500, weak TF: {KIND_LABEL[kind]}, data and fit of every run", fontsize=11)
    save(fig, path)


def ag_mask(an):
    """True where the fitted Ag component (with its image) is above AG_MASK_FRAC of its own peak, on the same
    frequency grid as an.spec (same transform as the data)."""
    d, r, m = an.data, an.result, an.model
    p = [r.values[n] for n in m.names]
    z_ag = m.components(p, d.t, d.nu_rrf, d.n_pack, d.bin_us, d.image)[m.comp_names().index(m.ref)]
    fc = an.cfg["fft"]
    sp = spectrum(d.t, z_ag, d.nu_rrf, d.B0, fc["apodization"], fc["pad_pow2"], r.values["phi"], d.pack_us)
    a = np.abs(on_grid(sp, d, an.cfg).F)          # same grid as an.spec (common B/B0 - 1 grid if configured)
    return a > AG_MASK_FRAC * np.nanmax(a)


def plot_B0_panel(ax, ans, kind, rng, sample_scale):
    """Data (solid) and fit (dashed) of `ans` against B - B0 (G), fitted Ag of each run dotted. With sample_scale
    the y-limits come from the points outside each run's Ag region, so the Ag peak runs off the top."""
    handles, lo, hi = [], 0.0, 0.0
    for an, c in zip(ans, colours(len(ans))):
        off, _ = ag_offset_mT(an)
        A = an.result.values["A"]
        f_ag = an.result.derived[f"f_{an.model.ref}"][0]
        keep = ~ag_mask(an) if sample_scale else None
        for sp, ls, lw, al in ((an.spec, "-", 2.2, 0.55), (an.spec_fit, "--", 1.2, 1.0)):
            x, y = sp.dB_mT * 10.0, y_of(sp, kind, A)
            k = (x >= rng[0]) & (x <= rng[1])
            ax.plot(x[k], y[k], ls=ls, lw=lw, alpha=al, color=c)
            kk = (k & keep if sample_scale else k) & np.isfinite(y)
            if kk.any():
                lo, hi = min(lo, y[kk].min()), max(hi, y[kk].max())
        ax.axvline(off * 10.0, color=c, lw=0.9, ls=":")
        handles.append(Line2D([], [], color=c, lw=2.2,
                              label=f"{label(an)}: Ag {off * 10:+.1f} G, A f_Ag = {A * f_ag:.3f}"))
    ax.axvline(0, color="0.4", lw=0.9)
    ax.axhline(0, color="0.8", lw=0.6)
    ax.set_xlim(rng)
    pad = 0.08 * (hi - lo)
    ax.set_ylim(lo - pad if lo < 0 else 0.0, hi + pad)
    ax.set_xlabel(r"$B - B_0$ (G),  $B_0$ = header field (magnet set point)")
    ax.set_ylabel(ylabel(kind))
    ax.grid(alpha=0.3)
    style_legend(ax, handles)


def plot_B0(high, low, kind, path):
    """Runs against B - B0 (G), B0 = header field, raw: high field and weak TF in their own panels (vertical scale
    from the sample lines if B0_YSCALE = "sample"), then every run zoomed on the Ag line at full scale."""
    key = lambda a: (a.data.B0, a.data.T or 0)            # noqa: E731
    groups = [(t, sorted(g, key=key)) for t, g in (("high field", high), ("weak TF", low)) if g]
    sample = B0_YSCALE == "sample"
    fig, axes = plt.subplots(len(groups) + 1, 1, figsize=(11, 4.6 * (len(groups) + 1)), layout="constrained")
    note = (f"; vertical scale set by the sample lines, Ag peak runs off the top (Ag region = where the fitted Ag "
            f"component is above {AG_MASK_FRAC:.0%} of its peak)") if sample else ""
    for ax, (title, ans) in zip(axes, groups):
        plot_B0_panel(ax, ans, kind, B0_RANGE_G, sample)
        ax.set_title(f"{title}{note}; dotted: fitted Ag line of each run", fontsize=9.5)
    plot_B0_panel(axes[-1], sorted(high + low, key=key), kind, B0_ZOOM_G, False)
    axes[-1].set_title("every run, zoom on the Ag line, full scale", fontsize=9.5)
    fig.suptitle(f"alpha-RuCl3, HAL-9500: {KIND_LABEL[kind]} against the header field, data and fit of every run "
                 f"({'normalised by A' if NORMALISE == 'A' else 'raw, nothing normalised'})", fontsize=11)
    save(fig, path)


def base_runs(ans):
    """Coldest run at each header field, by field."""
    best = {}
    for an in ans:
        key = round(an.data.B0, 3)
        if key not in best or (an.data.T or 0) < (best[key].data.T or 0):
            best[key] = an
    return [best[k] for k in sorted(best)]


def plot_unscaled(ans, kind, path):
    """One panel per field (base-temperature run), the same B - B0 axis in G for all, raw."""
    runs = base_runs(ans)
    if not runs:
        return
    fig, axes = plt.subplots(len(runs), 1, figsize=(11, 2.6 * len(runs) + 1), layout="constrained", sharex=True,
                             sharey=UNSCALED_SHAREY, squeeze=False)
    for ax, an, c in zip(axes[:, 0], runs, colours(len(runs))):
        off, _ = ag_offset_mT(an)
        A = an.result.values["A"]
        for sp, ls, lw, al, lab in ((an.spec, "-", 2.0, 0.6, "data"), (an.spec_fit, "--", 1.2, 1.0, "fit")):
            x = sp.dB_mT * 10.0
            k = (x >= UNSCALED_RANGE_G[0]) & (x <= UNSCALED_RANGE_G[1])
            ax.plot(x[k], y_of(sp, kind, A)[k], ls=ls, lw=lw, alpha=al, color=c if lab == "data" else "0.15",
                    label=lab)
        ax.axvline(off * 10.0, color=c, lw=1.0, ls=":", label=f"fitted Ag, {off * 10:+.1f} G")
        ax.axvline(0, color="0.4", lw=0.9)
        ax.axhline(0, color="0.8", lw=0.6)
        ax.grid(alpha=0.3)
        ax.set_ylabel(KIND_LABEL[kind], fontsize=8)
        ax.set_title(f"{label(an)}   chi2/ndf = {an.result.chi2_red:.3f}", fontsize=9.5, loc="left")
        ax.legend(fontsize=8, frameon=False, loc="upper left")
    axes[-1, 0].set_xlim(UNSCALED_RANGE_G)
    axes[-1, 0].set_xlabel(r"$B - B_0$ (G),  $B_0$ = header field (magnet set point)")
    fig.suptitle(f"alpha-RuCl3, HAL-9500: {KIND_LABEL[kind]} at base temperature, one field per panel, same "
                 f"B - B0 scale (G) for all ({'normalised by A' if NORMALISE == 'A' else 'raw, nothing normalised'})",
                 fontsize=11)
    save(fig, path)


def plot_normalised(ans, kind, path):
    """Base-temperature high-field runs against B / B0 - 1 (%): all overlaid, then one panel per field."""
    runs = base_runs(ans)
    if not runs:
        return
    cols = colours(len(runs))
    fig, axes = plt.subplots(len(runs) + 1, 1, figsize=(11, 2.6 * len(runs) + 5), layout="constrained", sharex=True,
                             gridspec_kw={"height_ratios": [2.2] + [1] * len(runs)})
    lo, hi, handles = 0.0, 0.0, []
    for i, (an, c) in enumerate(zip(runs, cols)):
        off, _ = ag_offset_mT(an)
        A = an.result.values["A"]
        keep = ~ag_mask(an)
        scale = 0.1 / an.data.B0                          # mT -> % of B0
        for sp, ls, lw, al in ((an.spec, "-", 2.0, 0.6), (an.spec_fit, "--", 1.2, 1.0)):
            x, y = sp.dB_mT * scale, y_of(sp, kind, A)
            k = (x >= NORM_RANGE_PCT[0]) & (x <= NORM_RANGE_PCT[1])
            axes[0].plot(x[k], y[k], ls=ls, lw=lw, alpha=al, color=c)
            axes[i + 1].plot(x[k], y[k], ls=ls, lw=lw, alpha=al, color=c if ls == "-" else "0.15",
                             label="data" if ls == "-" else "fit")
            if (k & keep).any():
                lo, hi = min(lo, y[k & keep].min()), max(hi, y[k & keep].max())
        for ax in (axes[0], axes[i + 1]):
            ax.axvline(off * scale, color=c, lw=1.0, ls=":")
        handles.append(Line2D([], [], color=c, lw=2.2, label=f"{label(an)}: Ag {off * scale:+.3f} %"))
        axes[i + 1].set_title(f"{label(an)}   chi2/ndf = {an.result.chi2_red:.3f}   fitted Ag (dotted) "
                              f"{off * scale:+.3f} %", fontsize=9.5, loc="left")
        axes[i + 1].legend(fontsize=8, frameon=False, loc="upper left")
    pad = 0.08 * (hi - lo)
    axes[0].set_ylim(lo - pad if lo < 0 else 0.0, hi + pad)
    style_legend(axes[0], handles)
    axes[0].set_title("all fields overlaid; vertical scale set by the sample lines (Ag peak runs off the top)",
                      fontsize=9.5, loc="left")
    for ax in axes:
        ax.axvline(0, color="0.4", lw=0.9)
        ax.axhline(0, color="0.8", lw=0.6)
        ax.grid(alpha=0.3)
        ax.set_ylabel(KIND_LABEL[kind], fontsize=8)
    axes[-1].set_xlim(NORM_RANGE_PCT)
    axes[-1].set_xlabel(r"$B / B_0 - 1$ (%),  $B_0$ = header field (magnet set point)")
    fig.suptitle(f"alpha-RuCl3, HAL-9500: {KIND_LABEL[kind]} at base temperature against B / B0 - 1 "
                 f"({'normalised by A' if NORMALISE == 'A' else 'raw, nothing normalised'})", fontsize=11)
    save(fig, path)


def plot_field_sets(ans, kind, path):
    """One panel per header field, highest field first, every run at that field overlaid (colour = temperature order:
    coldest blue, then green, warmest red): data solid, fit dashed, fitted Ag dotted, against B / B0 - 1 (%). Raw unless NORMALISE."""
    fields = sorted({round(an.data.B0, 3) for an in ans}, reverse=True)
    if not fields:
        return
    fig, axes = plt.subplots(len(fields), 1, figsize=(11, 2.9 * len(fields) + 1), layout="constrained", sharex=True,
                             squeeze=False)
    palette = {1: ["C0"], 2: ["C0", "C3"], 3: ["C0", "C2", "C3"], 4: ["C0", "C2", "C1", "C3"]}
    for ax, B in zip(axes[:, 0], fields):
        runs = sorted((an for an in ans if round(an.data.B0, 3) == B), key=lambda a: a.data.T or 0)
        cols = palette.get(len(runs), colours(len(runs)))      # coldest blue ... warmest red
        scale = 0.1 / B                                    # mT -> % of B0
        for an, c in zip(runs, cols):
            A = an.result.values["A"]
            for sp, ls, lw, al in ((an.spec, "-", 1.8, 0.75), (an.spec_fit, "--", 1.1, 1.0)):
                x, y = sp.dB_mT * scale, y_of(sp, kind, A)
                k = (x >= NORM_RANGE_PCT[0]) & (x <= NORM_RANGE_PCT[1])
                ax.plot(x[k], y[k], ls=ls, lw=lw, alpha=al, color=c,
                        label=(f"{an.data.run}  {fmt_T(an.data.T)}   phi = {an.result.values['phi']:+.1f} deg   "
                               f"chi2/ndf = {an.result.chi2_red:.3f}") if ls == "-" else None)
            off, _ = ag_offset_mT(an)
            ax.axvline(off * scale, color=c, lw=0.9, ls=":")
        ax.axvline(0, color="0.4", lw=0.9)
        ax.axhline(0, color="0.8", lw=0.6)
        ax.grid(alpha=0.3)
        ax.set_ylabel(KIND_LABEL[kind], fontsize=8)
        ax.set_title(f"{B:g} T: {len(runs)} run{'s' if len(runs) > 1 else ''}", fontsize=10, loc="left")
        ax.legend(fontsize=8, frameon=False, loc="upper left")
    axes[-1, 0].set_xlim(NORM_RANGE_PCT)
    axes[-1, 0].set_xlabel(r"$B / B_0 - 1$ (%),  $B_0$ = header field (magnet set point)")
    fig.suptitle(f"alpha-RuCl3, HAL-9500: {KIND_LABEL[kind]}, every run at each field overlaid (highest field first; "
                 f"data solid, fit dashed, fitted Ag dotted; "
                 f"{'normalised by A' if NORMALISE == 'A' else 'raw, nothing normalised'})", fontsize=10.5)
    save(fig, path)


def ag_table(ans):
    print("\n=== Ag line of every run (B0 = header field; A f_Ag = Ag amplitude in asymmetry units)")
    for an in sorted(ans, key=lambda a: (a.data.B0, a.data.T or 0)):
        r, ref = an.result, an.model.ref
        dB, ddB = r.derived[f"dB_{ref}"]
        f, df = r.derived[f"f_{ref}"]
        lam = r.values[an.model.rate_name(ref)]
        A = r.values["A"]
        print(f"run {an.data.run}  {an.data.B0:6.3f} T  {fmt_T(an.data.T):>9s}:  B_Ag - B0 = {dB * 10:+7.2f} +- "
              f"{ddB * 10:.2f} G ({dB * 1e-3 / an.data.B0 * 1e6:+7.0f} ppm)   f_Ag = {f:.3f} +- {df:.3f}   "
              f"A = {A:.3f}   A f_Ag = {A * f:.4f}   rate_Ag = {lam:.3f} /us")


def rate_rows(an):
    """Per component of one fit: (name, rate name, rate, error, relative width ppm and its error, f, flag).
    Relative width = rate / (2 pi nu_k): the rms of a Gaussian line (sigma), the HWHM of a Lorentzian one (lambda), in
    ppm of the line's own field, so a width that scales with B is flat. flag: 'AT LIMIT' (rate on a bound: value and
    error meaningless), 'weak' (f < RATE_MIN_FRAC: rate not determined), else ''."""
    r, m = an.result, an.model
    out = []
    for c in m.comp_names():
        rn = m.rate_name(c)
        nu = r.derived[f"nu_{c}"][0]
        f = r.derived[f"f_{c}"][0]
        flag = "AT LIMIT" if rn in r.at_limit else "weak" if f < RATE_MIN_FRAC else ""
        out.append((c, rn, r.values[rn], r.errors[rn], r.values[rn] / (2 * np.pi * nu) * 1e6,
                    r.errors[rn] / (2 * np.pi * nu) * 1e6, f, flag))
    return out


def rate_table(ans):
    """Every fitted relaxation rate (lambda for exp lines, sigma for gauss lines) of every run."""
    print("\n=== relaxation rates (us^-1) and relative widths (ppm of the line's field: rms for sigma, HWHM for lambda)")
    for an in sorted(ans, key=lambda a: (a.data.B0, a.data.T or 0)):
        parts = [f"{rn} = {v:7.3f} +- {e:6.3f} ({w:5.0f} ppm, f = {f:.3f}){' ' + flag if flag else ''}"
                 for c, rn, v, e, w, we, f, flag in rate_rows(an)]
        print(f"run {an.data.run}  {an.data.B0:6.3f} T  {fmt_T(an.data.T):>9s}:  " + "   ".join(parts))


def plot_rates(ans, path, x="B0", extra_panel=None, extra_title=""):
    """Every fitted relaxation rate against the header field (x = "B0") or the temperature (x = "T"). One row per line,
    each on its own y axis: left the rate itself, right the relative width rate / (2 pi nu) in ppm; below, the
    fractions of every line (says whether a rate means anything). Open markers: rate at a bound or line weaker than
    RATE_MIN_FRAC. With x = "T", one curve per field (marker and line style = field).
    extra_panel(ax): draws one more full-width panel on the same x axis (static width at base T, or the extra
    relaxation vs T)."""
    if not ans:
        return
    xv = (lambda a: a.data.B0) if x == "B0" else (lambda a: a.data.T or np.nan)      # noqa: E731
    group = (lambda a: "") if x == "B0" else (lambda a: f", {a.data.B0:g} T")         # noqa: E731
    names = ans[0].model.comp_names()
    nc = len(names)
    heights = [1.0] * nc + [1.1] + ([1.6] if extra_panel else [])
    fig = plt.figure(figsize=(12, 2.0 * nc + 2.6 + (3.4 if extra_panel else 0)), layout="constrained")
    gs = fig.add_gridspec(len(heights), 2, height_ratios=heights)
    ax_r = [fig.add_subplot(gs[j, 0]) for j in range(nc)]
    ax_w = [fig.add_subplot(gs[j, 1], sharex=ax_r[0]) for j in range(nc)]
    ax_f = fig.add_subplot(gs[nc, :])
    ax_x = fig.add_subplot(gs[nc + 1, :]) if extra_panel else None
    for ax in ax_r[1:]:
        ax.sharex(ax_r[0])
    markers = "osD^v<>p"
    groups = sorted({group(a) for a in ans}, key=lambda g: float(g.strip(", T") or 0))
    styles = ["-", "--", ":", "-."]
    for j, c in enumerate(names):
        col = f"C{j}"
        for gi, g in enumerate(groups):
            sel = sorted((a for a in ans if group(a) == g), key=xv)
            rows = [next(row for row in rate_rows(a) if row[0] == c) for a in sel]
            X = np.array([xv(a) for a in sel])
            ok = np.array([not row[7] for row in rows])
            # against B0: marker = line (component); against T: marker and line style = field, colour = component
            mk = markers[j % len(markers)] if x == "B0" else markers[gi % len(markers)]
            ls = "-" if x == "B0" else styles[gi % len(styles)]
            for ax, iv, ie in ((ax_r[j], 2, 3), (ax_w[j], 4, 5)):
                v = np.array([row[iv] for row in rows])
                e = np.array([row[ie] for row in rows])
                ax.plot(X, v, ls, color=col, lw=0.8, alpha=0.6)
                ax.errorbar(X[ok], v[ok], e[ok], fmt=mk, color=col, ms=6, capsize=3)
                ax.plot(X[~ok], v[~ok], mk, color=col, ms=7, mfc="none")
            f = np.array([row[6] for row in rows])
            ax_f.plot(X, f, mk + ls, color=col, ms=5, lw=0.8, label=c if gi == 0 else None)
        rn = next(row[1] for row in rate_rows(ans[0]) if row[0] == c)
        kind = "rms" if rn.startswith("sigma") else "HWHM"
        ax_r[j].set_ylabel(f"{rn}\n" + r"($\mu$s$^{-1}$)", fontsize=8.5)
        ax_w[j].set_ylabel(f"{kind} (ppm)", fontsize=8.5)
        ax_r[j].set_title(f"{c}: {rn} ({kind})", fontsize=9, loc="left", color=col)
        ax_w[j].set_title(f"{c}: {rn} / (2 pi nu)", fontsize=9, loc="left", color=col)
    if x == "T":
        ax_r[0].legend(handles=[Line2D([], [], color="0.3", marker=markers[gi % len(markers)],
                                       ls=styles[gi % len(styles)], label=g.strip(", "))
                                for gi, g in enumerate(groups)], fontsize=8, frameon=False, ncol=len(groups),
                       loc="best")
    ax_f.set_ylabel("fraction f")
    ax_f.axhline(RATE_MIN_FRAC, color="0.6", lw=0.8, ls=":")
    ax_f.legend(fontsize=8, frameon=False, ncol=nc, loc="best")
    ax_f.sharex(ax_r[0])
    bottom = [ax_f]
    if ax_x is not None:
        ax_x.sharex(ax_r[0])
        extra_panel(ax_x)
        ax_x.set_title(extra_title, fontsize=9.5, loc="left")
        bottom.append(ax_x)
    xlab = "B0 (T), header field" if x == "B0" else "T (K)"
    bottom[-1].set_xlabel(xlab)
    ax_r[-1].set_xlabel(xlab, fontsize=8.5)
    ax_w[-1].set_xlabel(xlab, fontsize=8.5)
    if x == "T":
        ax_r[0].set_xscale("log")
    for ax in ax_r + ax_w + bottom:
        ax.grid(alpha=0.3)
    what = "base temperature (coldest run at each field)" if x == "B0" else "against temperature, one curve per field"
    fig.suptitle(f"alpha-RuCl3, HAL-9500: relaxation rates of every line, {what}\n"
                 "every line on its own y axis; left: fitted rate; right: relative width rate / (2 pi nu), ppm of the "
                 "line's own field (flat if the width scales with the field)\n"
                 f"open markers: rate at a bound or line weaker than f = {RATE_MIN_FRAC:g}, value meaningless",
                 fontsize=10)
    save(fig, path)


# ------------------------------------------------------------------------------------------------- spin gap
# Physics (see the module docstring, "spin gap"): above B_c ~ 7-7.5 T (in plane) alpha-RuCl3 is field polarised, and
# whether its excitations are gapped is disputed: NMR 1/T1 activated, exp(-Delta/T), Delta growing ~linearly with B
# (Baek et al. PRL 119, 037201 (2017)), or a power law ~T^3, gapless (Zheng et al. PRL 119, 227208 (2017)); specific
# heat Delta ~ |B - Bc|^0.7, a few K near 8-9 T (Wolter et al. PRB 96, 041405 (2017)); neutrons ~0.5-1.2 meV
# (6-14 K) at 8 T. Thermally excited excitations do two things to the muon line:
#   * they reduce the magnetisation, so every shift K_k and every static width (both proportional to M) shrink by
#     s = M(T)/M(base): 1 - s ~ n_exc(T);
#   * they make the local field fluctuate: an extra relaxation lambda_x ~ n_exc(T) (times a correlation time).
# Gapped: n_exc ~ exp(-Delta/T) (times a weak power of T); gapless: n_exc ~ T^n. So the extra width against T, at
# several fields, separates the two: an activated rise is steep, and slower at higher field (Delta grows with B); a
# power law is the same shape at every field.
def static_width(an):
    """rms width of the whole sample line (every component but the reference), from the fit's mixture of Gaussians:
    var = sum f_k (sigma_k^2 + (2 pi (nu_k - mean))^2) / sum f_k. Returns (rms us^-1, err, rms ppm of the mean
    field, err, mean K ppm, err); errors by linear propagation through the fit covariance."""
    m, r = an.model, an.result
    comps = [c for c in m.comp_names() if c != m.ref]
    p0 = np.array([r.values[n] for n in m.names], dtype=float)

    def f(p):
        nu, fr = m.nus(p), m.fractions(p)
        w = np.array([fr[c] for c in comps])
        mu = np.array([nu[c] for c in comps])
        sig = np.array([p[m.idx[m.rate_name(c)]] if m.shape(c) == "gauss" else 0.0 for c in comps])
        mean = (w * mu).sum() / w.sum()
        var = (w * (sig ** 2 + (2 * np.pi * (mu - mean)) ** 2)).sum() / w.sum()
        rms = np.sqrt(var)
        return np.array([rms, rms / (2 * np.pi * mean) * 1e6, (mean / nu[m.ref] - 1) * 1e6])

    base = f(p0)
    J = np.zeros((3, len(p0)))
    for i in range(len(p0)):
        if r.cov[i, i] <= 0:
            continue
        h = np.sqrt(r.cov[i, i]) * 1e-3
        up, dn = p0.copy(), p0.copy()
        up[i] += h
        dn[i] -= h
        J[:, i] = (f(up) - f(dn)) / (2 * h)
    err = np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", J, r.cov, J), 0.0))
    return base[0], err[0], base[1], err[1], base[2], err[2]


def broadening_fit(an, base):
    """Refit run `an` with the sample lineshape of `base` (the base-temperature run at the same field) frozen:
        z = A e^{i phi} [f_Ag u_Ag + (1 - f_Ag) E_x(t) sum_k w_k u_k(s)]   (+ the counter-rotating image term)
    u_k = the base fit's line k with K_k -> s K_k (and sigma_k -> s sigma_k if GAP_SCALE_WIDTH), w_k = its base
    fraction among the sample lines; Ag line (position, rate) as in the base fit; nu_ref as in the base fit (same
    magnet set point, persistent mode). E_x = exp(-lambda_x t) (GAP_EXTRA = "exp") or exp(-sigma_x^2 t^2 / 2)
    ("gauss": x = sigma_x^2, extra static width in quadrature). Free: A, phi, f_Ag, s (if GAP_SCALE), x; x may go
    negative (an unbiased estimate when it is ~0). Also returns dchi2 = chi2(this) - chi2(free fit of the full model),
    which says whether 'same shape, scaled and broadened' describes the run at all (large: the shape changed)."""
    from iminuit import Minuit
    d, m, bv = an.data, base.model, base.result.values
    comps = [c for c in m.comp_names() if c != m.ref]
    p0 = np.array([bv[n] for n in m.names], dtype=float)
    fb = m.fractions(p0)
    w = {c: fb[c] / sum(fb[k] for k in comps) for c in comps}
    t, img = d.t, d.image
    nu_ref0 = bv["nu_ref"]

    def ag(dppm):
        p = p0.copy()
        p[m.idx["nu_ref"]] = nu_ref0 * (1 + dppm * 1e-6)
        return (m.unit(m.ref, p, t, d.nu_rrf, d.n_pack, d.bin_us),
                m.image_unit(m.ref, p, t, d.nu_rrf, d.n_pack, d.bin_us, img) if img is not None else 0.0)

    def sample(s, dppm):
        p = p0.copy()
        p[m.idx["nu_ref"]] = nu_ref0 * (1 + dppm * 1e-6)
        for c in comps:
            p[m.idx[f"K_{c}"]] = bv[f"K_{c}"] * s
            if GAP_SCALE_WIDTH:
                rn = m.rate_name(c)
                p[m.idx[rn]] = bv[rn] * s
        su = sum(w[c] * m.unit(c, p, t, d.nu_rrf, d.n_pack, d.bin_us) for c in comps)
        sv = sum(w[c] * m.image_unit(c, p, t, d.nu_rrf, d.n_pack, d.bin_us, img) for c in comps) if img is not None \
            else 0.0
        return su, sv

    def model_z(A, phi, fag, s, x, dppm):
        su, sv = sample(s, dppm)
        u_ag, v_ag = ag(dppm)
        E = np.exp(-x * t) if GAP_EXTRA == "exp" else np.exp(-0.5 * x * t ** 2)
        c = A * np.exp(1j * np.deg2rad(phi))
        return c * (fag * u_ag + (1 - fag) * E * su) + np.conj(c) * (fag * v_ag + (1 - fag) * E * sv)

    def chi2(A, phi, fag, s, x, dppm):
        zm = model_z(A, phi, fag, s, x, dppm)
        return float(np.sum(((d.z.real - zm.real) / d.s_re) ** 2 + ((d.z.imag - zm.imag) / d.s_im) ** 2))

    r = an.result
    mi = Minuit(chi2, A=r.values["A"], phi=r.values["phi"], fag=float(np.clip(r.derived[f"f_{m.ref}"][0], 0, 0.5)),
                s=1.0, x=0.0, dppm=0.0)
    mi.errordef = Minuit.LEAST_SQUARES
    mi.limits["A"] = (0.0, 0.6)
    mi.limits["fag"] = (0.0, 1.0)
    mi.limits["s"] = (0.5, 1.5)
    mi.limits["x"] = (-1.0, 50.0) if GAP_EXTRA == "exp" else (-30.0, 2500.0)
    mi.limits["dppm"] = (-500.0, 500.0)
    mi.errors["phi"], mi.errors["s"], mi.errors["dppm"] = 2.0, 0.002, 5.0
    mi.errors["x"] = 0.02 if GAP_EXTRA == "exp" else 1.0
    mi.fixed["s"] = not GAP_SCALE
    mi.fixed["dppm"] = not GAP_FREE_SHIFT or run_is_base(an, base)
    mi.migrad()
    if not mi.valid:
        mi.strategy = 2
        mi.migrad()
    mi.hesse()
    ndf = 2 * len(t) - sum(not mi.fixed[k] for k in mi.parameters)
    return dict(run=d.run, B0=d.B0, T=d.T or np.nan, base_run=base.data.run, x=mi.values["x"], ex=mi.errors["x"],
                s=mi.values["s"], es=mi.errors["s"], fag=mi.values["fag"], phi=mi.values["phi"],
                dppm=mi.values["dppm"], edppm=mi.errors["dppm"], chi2=mi.fval,
                ndf=ndf, valid=mi.valid, dchi2=mi.fval - r.chi2, dndf=ndf - r.ndf)


def run_is_base(an, base):
    return an.data.run == base.data.run


def broadening(ans):
    """broadening_fit of every high-field run against the base-temperature run at its field (the base run itself
    included: x = 0, s = 1 by construction, a check). Only fields with more than one temperature."""
    base = {round(a.data.B0, 3): a for a in base_runs(ans)}
    fields = {round(a.data.B0, 3) for a in ans}
    rows = []
    for B in sorted(fields):
        runs = sorted((a for a in ans if round(a.data.B0, 3) == B), key=lambda a: a.data.T or 0)
        if len(runs) < 2:
            continue
        for an in runs:
            rows.append(broadening_fit(an, base[B]))
    return rows


def gap_models(rows, key="x"):
    """Fits of the extra relaxation (key "x") or of the magnetisation loss 1 - s (key "1-s") against (T, B), using the
    runs above base temperature (the base run is 0 by construction). Models, every one global over the fields:
        null        y = 0
        power law   y = C T^n                              (gapless: same T dependence at every field)
        activated   y = C exp(-Delta/T)                    (one gap for all fields)
        act. Delta(B) y = C exp(-a (B - GAP_BC_T) / T)     (gap opening at B_c, linear in B - B_c)
    C >= 0: broadening and magnetisation loss are positive; with no signal C ends on 0 (= the null model) and the shape
    parameter (n, Delta, a) is undetermined. Returns {name: dict(params, errors, chi2, ndf, valid, at_zero)};
    ndf <= 0 means the model goes through every point."""
    from iminuit import Minuit
    pts = [r for r in rows if r["run"] != r["base_run"]]
    if not pts:
        return {}
    T = np.array([r["T"] for r in pts])
    B = np.array([r["B0"] for r in pts])
    y = np.array([r["x"] if key == "x" else 1 - r["s"] for r in pts])
    e = np.array([r["ex"] if key == "x" else r["es"] for r in pts])
    yscale = max(np.abs(y).max(), e.max())
    out = {"null": dict(params={}, errors={}, chi2=float(np.sum((y / e) ** 2)), ndf=len(y), valid=True)}
    specs = {
        "power law": (lambda C, n: C * T ** n, dict(C=yscale / 4.0, n=2.0), dict(C=(0.0, None), n=(0.1, 12.0))),
        "activated": (lambda C, Delta: C * np.exp(-Delta / T), dict(C=yscale * 3.0, Delta=5.0),
                      dict(C=(0.0, None), Delta=(0.0, 200.0))),
        "act. Delta(B)": (lambda C, a: C * np.exp(-a * np.clip(B - GAP_BC_T, 0, None) / T),
                          dict(C=yscale * 3.0, a=3.0), dict(C=(0.0, None), a=(0.0, 100.0))),
    }
    for name, (f, start, lim) in specs.items():
        def chi2(*q, f=f):
            return float(np.sum(((y - f(*q)) / e) ** 2))
        mi = Minuit(chi2, *start.values(), name=list(start))
        mi.errordef = Minuit.LEAST_SQUARES
        for k, v in lim.items():
            mi.limits[k] = v
        mi.migrad()
        try:
            mi.hesse()
        except RuntimeError:
            pass
        out[name] = dict(params=dict(mi.values.to_dict()), errors=dict(mi.errors.to_dict()), chi2=mi.fval,
                         ndf=len(y) - len(start), valid=mi.valid, f=f, names=list(start),
                         at_zero=mi.values["C"] < 1e-3 * max(mi.errors["C"], 1e-12))
    return out


def significant(fits, name):
    """A gap model counts as a detection only if it beats the null model (y = 0) by GAP_SIGNIF_DCHI2."""
    return fits["null"]["chi2"] - fits[name]["chi2"] >= GAP_SIGNIF_DCHI2


def gap_curve(model, name, T, B):
    """Curve of a fitted gap model at temperatures T and field B (for plotting)."""
    p = model["params"]
    if name == "power law":
        return p["C"] * T ** p["n"]
    if name == "activated":
        return p["C"] * np.exp(-p["Delta"] / T)
    if name == "act. Delta(B)":
        return p["C"] * np.exp(-p["a"] * max(B - GAP_BC_T, 0.0) / T)
    return np.zeros_like(T)


def gap_table(rows, fits_x, fits_s, statics):
    lab = "lambda_x (us^-1)" if GAP_EXTRA == "exp" else "sigma_x^2 (us^-2)"
    print("\n=== spin gap: static width at base temperature (whole sample line, mixture of the fitted lines)")
    for an, (rms, erms, ppm, eppm, K, eK) in statics:
        print(f"run {an.data.run}  {an.data.B0:6.3f} T  {fmt_T(an.data.T):>9s}:  rms = {rms:6.3f} +- {erms:.3f} us^-1"
              f"  = {ppm:6.0f} +- {eppm:.0f} ppm   mean K = {K:+7.0f} +- {eK:.0f} ppm")
    print(f"\n=== spin gap: each run refitted with its field's base-temperature shape frozen, x {lab} extra, "
          f"s = shift/width scale{'' if GAP_SCALE else ' (fixed at 1)'}")
    print("    dchi2 = chi2(frozen shape) - chi2(free full model): >> dndf means the shape changed beyond that")
    for r in rows:
        up = max(r["x"], 0.0) + 1.645 * r["ex"]
        print(f"run {r['run']} (base {r['base_run']})  {r['B0']:6.3f} T  {r['T']:6.3f} K:  x = {r['x']:+8.4f} +- "
              f"{r['ex']:.4f} (95 % upper limit {up:.3f})   s = {r['s']:.5f} +- {r['es']:.5f}   shift "
              f"{r['dppm']:+6.1f} +- {r['edppm']:.1f} ppm   f_Ag = {r['fag']:.3f}   chi2/ndf = "
              f"{r['chi2'] / r['ndf']:.4f}   dchi2 = {r['dchi2']:+7.1f} for {-r['dndf']:+d} fewer parameters"
              f"{'' if r['valid'] else '  NOT VALID'}")
    for what, fits in (("extra relaxation x", fits_x), ("magnetisation loss 1 - s", fits_s)):
        if not fits:
            continue
        print(f"\n    {what} vs T and B: model comparison (points above base temperature only)")
        for name, f in fits.items():
            par = "  ".join(f"{k} = {v:.4g} +- {f['errors'][k]:.2g}" for k, v in f["params"].items())
            note = "  (no dof: goes through every point)" if f["ndf"] <= 0 else ""
            if f.get("at_zero"):
                note += "  (C = 0: no signal, shape parameter undetermined)"
            print(f"      {name:14s} chi2 = {f['chi2']:7.2f} / ndf {f['ndf']}   {par}{note}"
                  f"{'' if f['valid'] else '  (fit not converged / unconstrained)'}")


def plot_gap(rows, fits_x, fits_s, statics, path):
    """Spin-gap figure: (a) extra relaxation against T, one curve per field, with the global power-law and activated
    fits; (b) the same against 1/T (an activated law is a straight line on a log scale here, so a null result reads as
    an upper limit at the lowest 1/T); (c) the magnetisation loss 1 - s against T, same models; (d) static width of the
    whole line at base temperature against B0."""
    if not rows:
        return
    fig, axes = plt.subplots(2, 2, figsize=(14, 10.5), layout="constrained")
    fields = sorted({r["B0"] for r in rows})
    cols = colours(len(fields))
    lab = r"$\lambda_x$ ($\mu$s$^{-1}$)" if GAP_EXTRA == "exp" else r"$\sigma_x^2$ ($\mu$s$^{-2}$)"
    Tmax = max(r["T"] for r in rows) * 1.25
    TT = np.linspace(0.05, Tmax, 300)
    styles = {"power law": "--", "activated": ":", "act. Delta(B)": "-."}
    for (ax_t, ax_inv, ax_s) in [(axes[0, 0], axes[0, 1], axes[1, 0])]:
        for B, c in zip(fields, cols):
            rs = sorted((r for r in rows if r["B0"] == B), key=lambda r: r["T"])
            T = np.array([r["T"] for r in rs])
            for ax, X in ((ax_t, T), (ax_inv, 1 / T)):
                ax.errorbar(X, [r["x"] for r in rs], [r["ex"] for r in rs], fmt="o", color=c, ms=6, capsize=3,
                            label=f"{B:g} T")
            ax_s.errorbar(T, [1 - r["s"] for r in rs], [r["es"] for r in rs], fmt="o", color=c, ms=6, capsize=3,
                          label=f"{B:g} T")
            for name, ls in styles.items():
                for ax, fits, XX in ((ax_t, fits_x, TT), (ax_inv, fits_x, 1 / TT), (ax_s, fits_s, TT)):
                    if name in fits and not fits[name].get("at_zero"):
                        ax.plot(XX, gap_curve(fits[name], name, TT, B), ls=ls, color=c, lw=1.0,
                                alpha=1.0 if significant(fits, name) else 0.3)
    handles = [Line2D([], [], color="0.3", ls=ls, label=f"{n}") for n, ls in styles.items()]

    def summary(fits):
        out = []
        for name, f in fits.items():
            par = ", ".join(f"{k}={v:.3g}" for k, v in f["params"].items())
            d = "" if name == "null" else f", dchi2 {fits['null']['chi2'] - f['chi2']:.1f} vs null"
            out.append(f"{name}: chi2 {f['chi2']:.1f}/{f['ndf']}{d}" + (f" ({par})" if par else ""))
        out.append(f"curves faint unless dchi2 >= {GAP_SIGNIF_DCHI2:g} vs null (C = 0 fits not drawn)")
        return "\n".join(out)

    for ax, fits in ((axes[0, 0], fits_x), (axes[1, 0], fits_s)):
        ax.legend(handles=ax.get_legend_handles_labels()[0] + handles, fontsize=8, frameon=False, loc="upper left")
        ax.text(0.98, 0.03, summary(fits), transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5,
                family="monospace", bbox=dict(fc="white", ec="0.8", alpha=0.9))
    axes[0, 0].set_xlabel("T (K)")
    axes[0, 0].set_ylabel(lab)
    axes[0, 0].set_title("extra relaxation of the frozen base-temperature line, against T", loc="left", fontsize=10)
    axes[0, 1].set_xlabel("1 / T (1/K)")
    axes[0, 1].set_xlim(0, 1.1 / min(r["T"] for r in rows))
    axes[0, 1].set_ylabel(lab)
    axes[0, 1].set_title("the same against 1/T (activated: exp(-Delta/T))", loc="left", fontsize=10)
    axes[1, 0].set_xlabel("T (K)")
    axes[1, 0].set_ylabel("1 - s  (= 1 - M(T)/M(base), from shift and width)")
    axes[1, 0].set_title("magnetisation loss from the line position/width scale s", loc="left", fontsize=10)
    ax = axes[1, 1]
    B0 = np.array([an.data.B0 for an, _ in statics])
    st = np.array([s for _, s in statics])
    ax.errorbar(B0, st[:, 0], st[:, 1], fmt="o-", color="C0", capsize=3, label=r"rms ($\mu$s$^{-1}$)")
    ax.set_ylabel(r"static rms width ($\mu$s$^{-1}$)", color="C0")
    ax2 = ax.twinx()
    ax2.errorbar(B0, st[:, 2], st[:, 3], fmt="s--", color="C3", capsize=3, label="rms (ppm)")
    ax2.set_ylabel("static rms width (ppm of the line's field)", color="C3")
    ax.axvline(GAP_BC_T, color="0.5", ls=":", lw=1)
    ax.set_xlabel("B0 (T)")
    ax.set_title("static width of the whole sample line at base temperature (mixture rms)", loc="left", fontsize=10)
    for a in axes.flat:
        a.grid(alpha=0.3)
        a.axhline(0, color="0.7", lw=0.6)
    fig.suptitle("alpha-RuCl3, HAL-9500: line broadening across the spin gap (base-temperature shape frozen; "
                 f"extra {GAP_EXTRA}, shift/width scale s{'' if GAP_SCALE else ' fixed'})", fontsize=11)
    save(fig, path)


def extra_panel_T(rows, fits):
    """Fourth panel of rates_T.png: the extra relaxation of every run, with the global gap-model curves."""
    def draw(ax):
        fields = sorted({r["B0"] for r in rows})
        styles = {"power law": "--", "activated": ":", "act. Delta(B)": "-."}
        Tg = np.geomspace(min(r["T"] for r in rows) * 0.8, max(r["T"] for r in rows) * 1.25, 200)
        for j, B in enumerate(fields):
            rs = sorted((r for r in rows if r["B0"] == B), key=lambda r: r["T"])
            ax.errorbar([r["T"] for r in rs], [r["x"] for r in rs], [r["ex"] for r in rs], fmt="o", ms=6, capsize=3,
                        color=f"C{j}", label=f"extra relaxation, {B:g} T")
            for name, ls in styles.items():
                if name in fits and not fits[name].get("at_zero"):
                    ax.plot(Tg, gap_curve(fits[name], name, Tg, B), ls=ls, color=f"C{j}", lw=0.9,
                            alpha=1.0 if significant(fits, name) else 0.3)
        ax.axhline(0, color="0.6", lw=0.6)
        ax.set_ylabel(r"$\lambda_x$ ($\mu$s$^{-1}$)" if GAP_EXTRA == "exp" else r"$\sigma_x^2$ ($\mu$s$^{-2}$)")
        ax.legend(handles=ax.get_legend_handles_labels()[0] +
                  [Line2D([], [], color="0.3", ls=ls, label=n) for n, ls in styles.items()], fontsize=8,
                  frameon=False)
    return draw


def extra_panel_B0(statics):
    """Fourth panel of rates.png: static rms width of the whole sample line at base temperature."""
    def draw(ax):
        B0 = [an.data.B0 for an, _ in statics]
        ax.errorbar(B0, [s[0] for _, s in statics], [s[1] for _, s in statics], fmt="o-", color="k", capsize=3,
                    label=r"whole sample line, rms ($\mu$s$^{-1}$)")
        ax.set_ylabel(r"static rms ($\mu$s$^{-1}$)")
        ax.legend(fontsize=8, frameon=False)
    return draw


def ag_frame(an, t, z):
    """Signal in the frame rotating with the fitted Ag line, fitted phase removed."""
    d, r = an.data, an.result
    return z * np.exp(-1j * (2 * np.pi * (r.values["nu_ref"] - d.nu_rrf) * t + np.deg2rad(r.values["phi"])))


def plot_time(groups, path):
    groups = [(title, ans) for title, ans in groups if ans]
    if not groups:
        return
    fig, axes = plt.subplots(len(groups), 1, figsize=(11, 4.5 * len(groups)), layout="constrained", squeeze=False)
    for ax, (title, ans) in zip(axes[:, 0], groups):
        ans = sorted(ans, key=lambda a: (a.data.B0, a.data.T or 0))
        handles = []
        for an, c in zip(ans, colours(len(ans))):
            d = an.data
            p = [an.result.values[n] for n in an.model.names]
            A = an.result.values["A"] if NORMALISE == "A" else 1.0
            nb = max(1, int(round(TIME_BIN_ns / (d.pack_us * 1e3))))
            m = len(d.t) // nb * nb
            tb = d.t[:m].reshape(-1, nb).mean(1)
            zb = ag_frame(an, d.t, d.z)[:m].reshape(-1, nb).mean(1)
            k = (tb >= TIME_RANGE_us[0]) & (tb <= TIME_RANGE_us[1])
            ax.plot(tb[k], zb.real[k] / A, "o", ms=2.5, color=c, alpha=0.6)
            tf = np.linspace(max(TIME_RANGE_us[0], d.t[0]), min(TIME_RANGE_us[1], d.t[-1]), 2000)
            img = None if d.image is None else np.interp(tf, d.t, d.image.real) + 1j * np.interp(tf, d.t, d.image.imag)
            zf = an.model(p, tf, d.nu_rrf, d.n_pack, d.bin_us, img)
            ax.plot(tf, ag_frame(an, tf, zf).real / A, "-", lw=1.3, color=c)
            handles.append(Line2D([], [], color=c, marker="o", lw=1.3, label=label(an)))
        ax.axhline(0, color="0.8", lw=0.6)
        ax.set_xlim(TIME_RANGE_us)
        ax.set_xlabel("t (us)")
        ax.set_ylabel("Re asymmetry, Ag frame" + (" / A" if NORMALISE == "A" else ""))
        ax.set_title(f"{title}: points = data ({TIME_BIN_ns:g} ns bins), lines = fit", fontsize=10)
        ax.grid(alpha=0.3)
        ax.legend(handles=handles, fontsize=8, frameon=False, loc="upper right")
    fig.suptitle("alpha-RuCl3, HAL-9500: signal in the frame rotating with each run's Ag line", fontsize=11)
    save(fig, path)


def save(fig, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=130)
    print("saved", path)
    if not SHOW:
        plt.close(fig)


def main():
    t_start = time.time()
    fits = fit_all()
    high = [an for name, an in fits if name == CONFIGS[0]]
    low = [an for name, an in fits if name != CONFIGS[0]]
    fig_dir = HERE / "figures"
    for kind in SPECTRA:
        if high:
            plot_fields(high, kind, fig_dir / f"overlay_fields_{kind}.png")
        if low:
            plot_wtf(low, kind, fig_dir / f"overlay_wtf_{kind}.png")
        plot_B0(high, low, kind, fig_dir / f"overlay_B0_{kind}.png")
        plot_unscaled(high + low, kind, fig_dir / f"unscaled_overlay_{kind}.png")
        plot_normalised(high, kind, fig_dir / f"normalised_overlay_{kind}.png")
        plot_field_sets(high, kind, fig_dir / f"field_sets_{kind}.png")
    plot_time([("high field", high), ("weak TF", low)], fig_dir / "overlay_time.png")
    statics = [(an, static_width(an)) for an in base_runs(high)]
    plot_rates(base_runs(high), fig_dir / "rates.png", RATE_X, extra_panel_B0(statics),
               "static width of the whole sample line (mixture rms of all sample components)")
    gap_rows = broadening(high)
    fits_x, fits_s = gap_models(gap_rows, "x"), gap_models(gap_rows, "1-s")
    multi_T = [an for an in high if any(r["run"] == an.data.run for r in gap_rows)]
    plot_rates(multi_T, fig_dir / "rates_T.png", "T", extra_panel_T(gap_rows, fits_x) if gap_rows else None,
               f"extra relaxation of the frozen base-temperature line ({GAP_EXTRA}), with the global gap models")
    plot_gap(gap_rows, fits_x, fits_s, statics, fig_dir / "gap.png")
    plot_rates(low, fig_dir / "rates_wtf.png", "T")
    ag_table(high + low)
    rate_table(high + low)
    gap_table(gap_rows, fits_x, fits_s, statics)
    print(f"done in {time.time() - t_start:.0f} s")
    if SHOW:
        plt.show()


if __name__ == "__main__":
    main()
