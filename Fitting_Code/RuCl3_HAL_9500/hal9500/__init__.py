"""Quick-look and batch analysis of HAL-9500 (PSI) TF-muSR data: MusrRoot -> RRF -> fit -> Knight shift.

Modules: io (reader), config, reduce (t0, background, asymmetry, RRF, detector combination), model (TF model),
fit (iminuit, single and global), fft, plots, synth (synthetic runs for the tests), pipeline, table (CSV).
"""
GAMMA_MU = 135.5388094   # muon gyromagnetic ratio / 2pi [MHz/T] (CODATA 2018). musrfit: 0.0135538817 MHz/G
TAU_MU = 2.1969811       # muon lifetime [us]
