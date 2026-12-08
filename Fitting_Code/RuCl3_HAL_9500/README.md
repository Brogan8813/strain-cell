# HAL-9500 TF-µSR quick-look and batch analysis (α-RuCl3, 6–9 T, 0.02–20 K)

Plain scripts, the `hal9500/` package they share, and one config file, `config.toml`.
Requirements: Python ≥ 3.11 with numpy, scipy, matplotlib, uproot, iminuit (and pytest for the tests).

| script | does |
|---|---|
| `inspect_root.py RUN [--edges]` | prints the file's structure and parsed header; several runs → one table; `--edges` compares header t0 with the rising edge |
| `fit_phases.py RUN --write` | detector phases from a reference run, stored per field in the config |
| `quicklook.py RUN` (or `quicklook RUN`) | RRF asymmetry, FFT vs B − B0 with Ag marked, fit, residuals: one PNG (~5–8 s) |
| `batch.py --runs 2001-2010` / `--watch` | fits runs, upserts `results/fits.csv`, redraws `results/trends.png` (K, λ/σ, f vs T by field) |
| `globalfit.py RUNS --share frac_s1` | joint fit with shared parameters, plus a χ² test of whether sharing is justified |
| `make_msr.py RUN` / `--compare fitted.msr` | the equivalent musrfit file, then a side-by-side comparison |
| `python -m pytest tests -q` | synthetic-data validation (~45 s) |

RUN is a run number (matched with `[data] pattern` in `[data] dir`) or a path to a .root file.

## Beamtime workflow

1. `python inspect_root.py <first RuCl3 file> --edges`: check the layout matches what this code expects
   (below), and choose t0 (`[detectors.t0]`).
2. At each field, `python fit_phases.py <reference run> --write`. Use a paramagnetic (high-T) run.
3. `python quicklook.py RUN` on a few runs; adjust the model and start values in `[model]`.
4. `python batch.py --watch` during the beamtime; later `globalfit.py` for shared parameters.

## What the files contain (found by inspection, KYbSe2 runs 1766–1785, same DAQ)

* TFolder MusrRoot (WriteMusrRoot v1.16). `histos/DecayAnaModule/hDecay001…009`, TH1F, 409 601 bins of
  24.414 ps (10 µs). `values()[i]` is bin i, musrfit's convention.
* hDecay001 = **MV veto** ("Special Type: Junk"), never used. hDecay002–009 = **F1–F8** positron counters.
* Header `RunHeader/RunInfo`: run, title, T ± err, B (the magnet **set point**), time resolution.
  `DetectorInfo/DetectorNNN`: name, histo number, t0, first/last good bin.
* Header t0 is identical in every run and sits 28–45 bins (0.7–1.1 ns) after the half-height of the edge.
  The KYbSe2 musrfit files used ~25 bins less. Background before t0 is flat, ~0.15 % of N0.

## Physics and statistics assumptions (details in the module docstrings)

* N_i(t) = N0_i e^(−t/τ) [1 + a_i(t)] + B_i, flat B_i from pre-t0 bins, N0 by Poisson ML with the
  oscillation averaged out. Errors use expected counts (no low-count bias).
* RRF: z = 2a·e^(−i(2πν_rrf t + φ_i)), packed over whole RRF periods (~1 ns). The packing transfer function
  is in the model. The counter-rotating image is suppressed by the packing and by the 8-counter ring:
  ≤ 0.1 % residual on noiseless synthetic data at 9 T with K = 3 %.
* Model: A Σ f_k G_k(t) cos(2πν_k t + φ + δφ_k), G = e^(−λt) or e^(−σ²t²/2), ν_k = ν_Ag(1 + K_k),
  **K fitted directly** (its error includes the ν_Ag correlation). One common φ (δφ_k fixed at 0 unless freed).
* K is relative to the Ag line: no correction for Ag's own shift (~+90 ppm), demagnetisation or Lorentz field.
* A includes the HAL timing-resolution loss, which depends on frequency: don't share A across fields.
* Detector phases contain 2πν × (t0 error), so they are stored per field and need the same t0 settings.
* χ² on Re and Im of the packed signal (≥ ~200 counts per point at 8 µs). Errors from Hesse, or Minos (`--minos`).
  Parameters that end on a bound are flagged AT LIMIT (their errors are meaningless).

## Cross-check of one run against musrfit

1. `python make_msr.py RUN` writes `results/RUN_crosscheck.msr`: single-histogram fit of F1–F8 with the
   same t0, fit window, background bins, lines, shapes and parameterisation (`field_Ag` in G, `K_*` in
   ppm through FUNCTIONS), started at our result, MAX_LIKELIHOOD.
2. From the folder with the .root file (or with it as a `<data_path>` in musrfit_startup.xml):
   `musrfit -c RUN_crosscheck.msr` (checks it loads; prints maxLH at our parameters), then
   `musrfit RUN_crosscheck.msr`, and `musrview RUN_crosscheck.msr` to look at it.
3. `python make_msr.py RUN --compare results/RUN_crosscheck.msr` prints both results with differences in σ.
   Same data, same model: expect |diff| ≲ 1σ. Larger means a different t0/window/background or phase
   problem, not statistics. If they disagree, try `--packing 2` or `--chi2`.
4. Independent of musrfit, the FFT shown by `musrview` (FOURIER block, REAL_AND_IMAG) should put the lines
   where the quicklook FFT does.
