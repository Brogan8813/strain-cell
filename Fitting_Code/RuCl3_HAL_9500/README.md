# HAL-9500 TF-µSR quick-look and batch analysis (α-RuCl3, 6–9 T, 0.02–20 K)

Plain scripts, the `hal9500/` package they share, and one config file, `config.toml`.
Requirements: Python ≥ 3.11 with numpy, scipy, matplotlib, uproot, iminuit (and pytest for the tests).

Every command below is typed into a PowerShell terminal **in this folder**. Replace `2001` etc. with
real run numbers. A run number is looked up with `[data] pattern` in `[data] dir` (both in
`config.toml`); a full path to a `.root` file also works.

## Data in this folder (December 2026)

| run | T | B0 (header) | config |
|---|---|---|---|
| 1830 | 0.09 K | 0.01 T | `config_wtf.toml` |
| 1831 | 0.5 K | 0.01 T | `config_wtf.toml` |
| 1832 | 1 K | 0.01 T | `config_wtf.toml` |
| 1833 | 0.16 K | 7 T | `config.toml` |
| 1834 | 0.16 K | 3 T | `config.toml` |
| 1835 | 0.16 K | 6 T | `config.toml` |
| 1836 | 0.15 K | 7.5 T | `config.toml` |
| 1837 / 1838 / 1839 / 1840 | 0.14–0.15 K | 8 / 8.5 / 9 / 9.5 T | `config.toml` |
| 1841 / 1842 / 1843 | 2 K | 8.5 / 9 / 9.5 T | `config.toml` |
| 1844 | 4 K | 9.5 T | `config.toml` |

Two configs, split by the header field (`[data] field_range_T`): `config.toml` for 1–20 T, `config_wtf.toml` for
weak TF (< 1 T). A run outside a config's range is refused with the name of the other config (`batch.py`
skips it), so the two never mix in one CSV. Weak-TF output goes to `results/wtf/` (`fits_wtf.csv`, quick looks,
trends). Both models start from fits of these runs (see the comments in the configs).

High-field model (Dec 2026): Ag + four Gaussian sample lines, with the Ag position held within ±300 ppm of
+690 ppm (`nu_ref = { value = "auto", window_ppm = 300 }`). Fits go to `results/fits_4g.csv`; `results/fits.csv`
holds the earlier Ag + 2 Gaussian fits. The reasons are in the `[model]` comments of `config.toml`.

Detector phases for 3, 6, 7, 7.5, 8, 8.5, 9 and 9.5 T are stored in `config.toml`, written by
`python phase_check.py --write` (weighted mean over the runs at each field). Each run fits its own common phase φ.
Self-calibrating each run with the old 2-Gaussian model had turned 1840 by −15° and 1844 by −9°. That made the
9.5 T spectra look different between 0.14, 2 and 4 K. Phased correctly they are the same within noise.
`phase_check.py` re-checks this after any change to the model or t0.

```powershell
python quicklook.py 1833
python quicklook.py 1830 --config config_wtf.toml
python analyse.py                                         # every run, both configs, overlay figures
python batch.py --runs 1830-1836                          # fits 1833-1836, skips the weak-TF runs
python batch.py --runs 1830-1836 --config config_wtf.toml # fits 1830-1832
```

## 0. Setup (once per terminal)

Go to the folder and activate the project's Python environment:

```powershell
cd C:\Users\TBrogan\strain-cell\Fitting_Code\RuCl3_HAL_9500
C:\Users\TBrogan\strain-cell\.strain\Scripts\Activate.ps1
```

Install the packages (only needed once; iminuit and pytest are already in `.strain`):

```powershell
python -m pip install numpy scipy matplotlib uproot iminuit pytest
```

Check everything works (synthetic-data tests, ~1 min, should end with `15 passed`):

```powershell
python -m pytest tests -q
```

## 1. Plan: before the beamtime

1. **Point the config at the data.** Open `config.toml` and set `[data] dir` to the folder the
   `.root` files will appear in, e.g. `dir = "D:/HAL9500/2027"`.
2. **Try the whole chain on the KYbSe2 data already here** (same instrument and DAQ). The first run
   self-calibrates its phases because none are stored yet. The default model (Ag + one Gaussian line)
   is meant for RuCl3, so this checks that the commands work, not the KYbSe2 physics:

   ```powershell
   python inspect_root.py 1768 --data-dir ..\KYbSe2_HAL_9500 --edges
   python quicklook.py 1768 --data-dir ..\KYbSe2_HAL_9500
   ```

3. **Decide the model.** Edit `[model]` in `config.toml`: one `[[model.component]]` block per line
   (Ag + the RuCl3 line(s)), with `shape = "exp"` or `"gauss"`. Use `"auto"` start values for a first
   look, then numbers once you know the lines.

## 2. Plan: start of the beamtime (first RuCl3 run)

1. **Check the file layout** matches what this code expects (structure printed, MV veto marked junk,
   8 counters F1–F8, header t0 vs rising edge):

   ```powershell
   python inspect_root.py 2001 --edges
   ```

   Compare several runs at once (one line each: T, B0, t0's, title):

   ```powershell
   python inspect_root.py 2001 2002 2003 2004
   ```

2. **Choose t0.** If you use t0 values other than the header ones, put them in `[detectors.t0]`
   (`F1 = 20042.0`, ...) **before** step 3. Phases depend on t0.

## 3. Plan: at each new field (6, 7, 8, 9 T ...)

1. **Take a reference run** at that field, ideally paramagnetic (high T, e.g. 20 K), where the lines
   are narrow and well separated.
2. **Fit and store the detector phases** for that field (writes `[phases."<field>"]` into `config.toml`):

   ```powershell
   python fit_phases.py 2010 --write
   ```

   Look at the printed table: phases with errors of about 1° or less, per-counter A_i similar, χ²/ndf ≈ 1.
   Runs at that field (within `match_tol_T`) then use these phases automatically. Without stored
   phases a run is SELF-CALIBRATED, which is slower, and the figure says so.

## 4. Plan: during the beamtime

1. **Quick look at a run** (one PNG in `results/quicklook_2011.png`, ~5–8 s):

   ```powershell
   python quicklook.py 2011
   ```

   or with the wrapper:

   ```powershell
   .\quicklook 2011
   ```

   Options: `--minos` (MINOS errors), `--rrf 1219.9` (RRF frequency in MHz), `--out my.png`.
   Check: χ²/ndf ≈ 1, no `AT LIMIT`, residuals flat, fit FFT on top of data FFT.
   If not, change `[model]` (shapes, number of lines, start values) and run it again.

2. **Leave the batch fitter watching the data folder.** It fits every new run once the file has stopped
   changing, adds or replaces its row in `results/fits.csv`, and redraws `results/trends.png`
   (K, λ/σ and fractions vs T, grouped by field). Stop it with Ctrl-C:

   ```powershell
   python batch.py --watch --interval 60
   ```

3. **Or fit a list of runs** (already-fitted runs are skipped unless `--refit`; `--no-png` is faster):

   ```powershell
   python batch.py --runs 2011-2020,2025
   python batch.py --runs 2011-2020 --refit
   ```

   After changing the model, write to a new CSV (the columns change) by changing `[data] csv`.

## 5. Plan: after the beamtime

1. **Refit everything** with the final model and phases:

   ```powershell
   python batch.py --runs 2001-2100 --refit
   ```

2. **Global fits**: share parameters that the sample and setup fix (e.g. fractions at one field, the
   Ag rate), and keep K and rates per run. The printed p-value says whether sharing is justified
   (p ≳ 0.05: fine):

   ```powershell
   python globalfit.py 2011-2020 --share frac_s1,lambda_Ag
   ```

   Output: `results/global_2011-2020.csv` and `.png`. Don't share `A` across fields: the timing
   resolution loss depends on frequency.

3. **Cross-check one run against musrfit** (section 7).

## 6. All commands

| command | does |
|---|---|
| `python inspect_root.py RUN [--edges]` | file structure and parsed header; several runs → one table |
| `python fit_phases.py RUN --write` | detector phases from a reference run, stored per field |
| `python analyse.py` | fit every run (each with its config) and overlay all fits: `figures/overlay_fields_*.png`, `overlay_wtf_*.png`, `overlay_time.png`, `rates.png` (base T vs B0, plus the static width of the whole line), `rates_T.png` (vs T per field), `gap.png` (spin-gap broadening: base-T line frozen, extra relaxation λ_x and shift/width scale s vs T, power-law vs activated fits); settings at the top of the file |
| `python two_peak.py` | every high-field run fitted with Ag + two Gaussians × one shared exp ('2c') and with the weak −0.1 % bump added ('3c'): splitting/mean shift, intensity ratio, Ag width vs field, K and B_hf vs B and T, λ_dyn and m_static/M bounds; `results/two_peak.csv`, `figures/two_peak.png` (3c), `two_peak_2c.png`, `two_peak_fits.png`, `T_sets.png` (9.5/9/8.5 T, all temperatures overlaid and as a waterfall). Bulk M along b: set `M_CSV` |
| `python phase_check.py [--write]` | calibrate every high-field run with the configured model: same-field consistency, phase vs frequency line (counter timing), per-run common offset; `figures/phases.png`; `--write` stores per-field phases |
| `python lineshape_checks.py` | base-T width and shape checks: Ag width vs field, Gaussian/exponential/stretched/J0 envelopes, skewness: `figures/checks_*.png`, `results/checks.csv` |
| `python quicklook.py RUN` | RRF asymmetry, FFT vs B − B0 with Ag marked, fit, residuals: one PNG |
| `python batch.py --runs 2001-2010` | fit a run list, CSV + trend plots |
| `python batch.py --watch` | fit new runs as they appear |
| `python globalfit.py RUNS --share NAMES` | joint fit with shared parameters + χ² test of sharing |
| `python make_msr.py RUN` | write the equivalent musrfit `.msr` |
| `python make_msr.py RUN --compare FILE.msr` | compare musrfit's result with ours |
| `python -m pytest tests -q` | synthetic-data validation |

All scripts take `--config other.toml` (default `config.toml`) and `--data-dir FOLDER` (overrides
`[data] dir`). `python SCRIPT.py --help` prints the details.

## 7. Cross-check of one run against musrfit

1. Write the `.msr` (single-histogram fit of F1–F8 with the same t0, fit window, background bins, lines
   and parameters as ours, starting at our result, MAX_LIKELIHOOD). It goes to `results/2011_crosscheck.msr`:

   ```powershell
   python make_msr.py 2011
   ```

2. Copy it to the folder with the `.root` file (or add that folder as a `<data_path>` in
   `musrfit_startup.xml`), and run musrfit there. First check it loads and prints maxLH at our
   parameters, then fit, then look:

   ```bash
   musrfit -c 2011_crosscheck.msr
   musrfit 2011_crosscheck.msr
   musrview 2011_crosscheck.msr
   ```

3. Compare (both results, differences in σ):

   ```powershell
   python make_msr.py 2011 --compare results\2011_crosscheck.msr
   ```

   Same data and same model, so expect |diff| ≲ 1σ. Larger means a different t0, window, background
   or phase, not statistics. If musrfit has trouble, regenerate with `--packing 2` or `--chi2`.
   Not yet tested against musrfit itself: if `musrfit -c` cannot find the data, check the RUN line
   (`RUN <file name without .root> PIE3 PSI MUSR-ROOT`).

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
  is in the model. At high field the packing suppresses the counter-rotating image (≤ 0.1 % residual on noiseless
  synthetic data at 9 T with K = 3 %). At low field (an RRF period longer than ten packs, e.g. 740 ns at 0.01 T)
  the pack is just `pack_ns` and nothing in the packing suppresses the image. The 8-counter ring only reduces it to
  |C| = |Σ w_i e^(−2iφ_i)| / Σ w_i ≈ 0.35, because the real HAL phases are not 45° apart. So the model includes the
  image (a mirror line at B − B0 ≈ −2 B0), with C(t) computed from the demodulation phases and weights
  (`model.image_unit`). It is included at every field, and is ~0 at high field.
* Model: A Σ f_k G_k(t) cos(2πν_k t + φ + δφ_k), G = e^(−λt) or e^(−σ²t²/2), ν_k = ν_Ag(1 + K_k),
  **K fitted directly** (its error includes the ν_Ag correlation). One common φ (δφ_k fixed at 0 unless freed).
* K is relative to the Ag line: no correction for Ag's own shift (~+90 ppm), demagnetisation or Lorentz field.
* A includes the HAL timing-resolution loss, which depends on frequency: don't share A across fields.
* Detector phases contain 2πν × (t0 error), so they are stored per field and need the same t0 settings.
* χ² on Re and Im of the packed signal (≥ ~200 counts per point at 8 µs). Errors from Hesse, or Minos (`--minos`).
  Parameters that end on a bound are flagged AT LIMIT (their errors are meaningless).
* The automatic K start (`K = "auto"`) places one line at a time: reliable for 1–2 lines, not for
  several broad overlapping ones. Use numeric starts once the lines are known.
