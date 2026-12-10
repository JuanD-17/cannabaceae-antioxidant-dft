# Provenance of the scripts

The calculations (steps 1 and 2) and the first analyses were run in a working folder whose scripts are kept here in
`01_prepare_inputs/`, `02_run_calculations/` and, adapted, in `03_descriptors/`. For the repository the scripts were
reorganized so that the whole analysis can be rerun from the deposited ORCA outputs. What changed with respect to the
working folder (no result changed: every table and figure regenerated here is identical to the one used in the manuscript):

| Script | Change |
|---|---|
| `03_descriptors/collect_descriptors.py` (was `04_collect_dft.py`) | default solvation constants set to the ones used (H⁺ −250.5, e⁻ −21.7 kcal/mol, no solvation term for the H atom); comments and the note written to `constantes_usadas.json` updated. The calculation is unchanged. |
| `03_descriptors/analyze_mechanisms.py` (was `07_analisis_mecanismos.py`) | none |
| `03_descriptors/exclude_transfer_anions.py` | the exclusion list and the logic are the ones of the working folder; paths became arguments and the control threshold is PA < 65 kcal/mol (the PA of those anions is that of a phenol with the constants used). |
| `03_descriptors/weighted_averages.py` | the composition (Tables S3 and S4) is read from `data/input/composition_*.csv` instead of being written in the script; paths became arguments. |
| `03_descriptors/validation_ch.py` | writes `validacion_CH.csv` from the C–H validation run and `referencias_CH.csv` (it was produced by hand before). |
| `04_statistics/tukey_abts_dpph.py` | paths only. |
| `05_figures_tables/*` | paths only (inputs from `results/figure_inputs/`, outputs to `results/main/` and `results/supplementary/`); `build_data_s1.py` builds Data S1 from the CSV tables (it was edited from a previous workbook before). |
| `03_descriptors/check_protocol.py`, `05_figures_tables/check_numbers.py` | new: checks of the protocol of each species and of the numbers quoted in the manuscript. |
| `01_prepare_inputs/*`, `02_run_calculations/*` | not changed (written for the original working folder; paths and machine-specific settings must be adapted to rerun them). |

In the deposited `orca.out` files, the "Working dir" header line holds the path of each job inside this repository and the "Host name" line reads `anonymized`. No other line of the outputs was changed.
