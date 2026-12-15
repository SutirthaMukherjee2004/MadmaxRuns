# SQUARES on simulated DQLF spectra

Results of the SQUARES chain of this repository (arXiv:2612.02490) on spectra simulated
with the DQLF readout-chain simulation of rmaifredi-ui/RADES (`low-frequency/sim`,
preset `DQLFDefault()`: 5000 bins of 10 Hz around 300 MHz, N = 1000 averaged FFTs,
placeholder digitizer roll-off). Spectra exported with `ExportSpectraCSV.C`
(1200 bins trimmed per side -> 2600 bins, power normalised to the median) and analysed
with `scripts/validate_nulls.jl` (defaults: SG n = 4, m = 64, tau = 1e-7, K = all).

| File | Content |
|---|---|
| `results/null_validation.*` | 100 noise-only spectra (`ProduceNoiseSeries.C`): f(p<=0.05) = 0.03 +- 0.02, KS p = 0.63 |
| `results/axion_series.*` | 100 spectra, axion (g_gamma = -3, f_a = f0 - 500 Hz) in Spectrum_065 only: found with p = 3.4e-16, run starting at f_a |
| `results/sensitivity/` | detection efficiency vs g_gamma (`sensitivity_scan.sh`), 100 spectra per point, same noise seeds for every point |

Plots: `plot_null_validation.py`, `sensitivity_curve.py` (RADES, `low-frequency/scripts`).
The cavity volume and form factor of the simulation are placeholders: the couplings
are meaningful only relative to each other, not as a DQLF sensitivity.
