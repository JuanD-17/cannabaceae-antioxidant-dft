# cannabaceae-antioxidant-dft

Code, input data and calculated energies for the manuscript on DFT descriptors of the antioxidant capacity of
Cannabaceae metabolites (BDE, IP, PDE, PA and ETE for the HAT, SET-PT and SPLET mechanisms) and on the ABTS and
DPPH assays of *Cannabis sativa* and *Humulus lupulus* extracts.

Archived version (v1.0.0) on Zenodo: https://doi.org/10.5281/zenodo.25062726

[Manuscript citation and DOI to be added when published.]

## What can be reproduced, and how

The computational results, statistics, tables and figures of the manuscript can be regenerated **from the deposited
ORCA outputs and input data** with one command:

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements-analysis.txt      # the exact versions with which the results were verified (Python 3.13)
bash run_analysis.sh
```

Alternatively, `conda env create -f environment.yml` creates an environment that also has RDKit 2024.09 and
xtb 6.7.1 (for steps 1 and 2); its Python libraries are not pinned to the versions above.

The script takes about a minute and ends with `check_numbers.py`, which stops with an
error if any number quoted in the manuscript (counts, validation errors, Table 1 values, thermodynamic-cycle
constant, Tukey contrasts) is not reproduced.

Step 0 of the script first checks, for the 370 species used, that the ORCA input is r²SCAN-3c with SMD (ethanol),
that open-shell species use UKS, and that ORCA terminated normally. It produces, in `results/`:

(The figure images are not included in the repository; the script creates them.)

| Manuscript item | File |
|---|---|
| Figures 1 and 2 | `results/main/Figure_1_*dpi.tiff`, `Figure_2_*dpi.tiff` |
| Figure 3 (Tukey HSD heat map, ABTS and DPPH) | `results/main/Figure_3_*dpi.tiff` |
| Figures S1–S3 | `results/supplementary/Figure_S*_*dpi.tiff` |
| Tables S1, S2, S5 | `results/supplementary/tablas/Table_S*.csv` and `.md` |
| Table 1 (composition-weighted descriptors) | `results/weighted_averages/descriptores_ponderados_por_muestra.csv` |
| Data S1 | `results/supplementary/Data_S1.xlsx` (sheets Sites, Compounds, Notes) |
| ANOVA and Tukey results | `results/statistics/` |

Tables S3 and S4 (composition of the *C. sativa* samples) are input data: `data/input/composition_*.csv`.

## Workflow

| Step | Folder | What it does | Needs |
|---|---|---|---|
| 1 | `01_prepare_inputs/` | SMILES → 3D structures (RDKit ETKDGv3, MMFF94), neutral / radical / anion / radical-cation species, input files | RDKit, xtb |
| 2 | `02_run_calculations/` | xTB (GFN2, ALPB methanol) geometry optimization; ORCA r²SCAN-3c single points with SMD (ethanol), UKS for open-shell species | xtb 6.7.1, ORCA 6.1.1 |
| 3 | `03_descriptors/` | energies → BDE, IP, PDE, PA, ETE; descriptors by mechanism; exclusion of six anions; C–H validation; weighted averages | Python |
| 4 | `04_statistics/` | one-way ANOVA + Tukey HSD of the ABTS and DPPH readings (four extracts, each assay and dilution) | Python |
| 5 | `05_figures_tables/` | figures, tables, Data S1, `check_numbers.py` | Python |

Steps 1 and 2 were run once, and their outputs are deposited (`data/orca_jobs/`): for every species the geometry
(`mol.xyz`, `x.xtbopt.xyz`), the ORCA input (`orca.inp`) and the ORCA output (`orca.out`). Rerunning them is not
needed to reproduce the results; the scripts are included so that the inputs can be regenerated and the
calculations repeated (ORCA 6.1.1 and xtb 6.7.1 are not redistributed). The scripts of steps 1 and 2 were written for
the original working folder: their paths and the OpenMPI/ORCA locations in `correr_orca.sh` are specific to that
machine and must be adapted.

## Calculation folders (`data/orca_jobs/`)

The final results use these folders, in this order (a later folder replaces an earlier one only for the species or
compounds it re-calculates, see `run_analysis.sh` and `03_descriptors/check_protocol.py`):

| Folder | Content |
|---|---|
| `dft_jobs` | first set of species of the compounds |
| `dft_jobs_etanol130` | 130 species first calculated with methanol, repeated with SMD (ethanol); they replace the same species of `dft_jobs` |
| `dft_jobs_recalc`, `dft_jobs_recalc2` | six compounds recalculated after correcting their structure (CBDA, THCA, β-caryophyllene and its oxide; THC and THCV); they replace every species of those compounds |
| `dft_jobs_ch` | additional allylic and benzylic C–H radicals (67) |
| `dft_jobs_cbda` | the phenolic CBDA radical, repeated with the O–C distance constrained (2.62 Å, no bond) |
| `dft_jobs_valch` | C–H validation set (propene, toluene, 1,4-cyclohexadiene) and the H atom |

Each folder has an `indice_jobs.csv` listing its species. The 370 species used are the 367 structures of the 36
compounds with abstractable sites, the H atom, and the neutral and radical-cation forms of eucalyptol (which has no
O–H or C–H site of the types studied and therefore no descriptor). `data/input/corrected_structures/` holds the structure
lists used for the recalculated compounds.

## Method summary (see the manuscript for details)

- Energies: r²SCAN-3c, SMD (ethanol), electronic energies without zero-point or thermal corrections of the
  molecules; geometries optimized with GFN2-xTB/ALPB (methanol).
- BDE = E(A•) + E(H•) − E(AH), with E(H•) calculated like the other species and no extra solvation term.
- H(H⁺) = 5/2 RT − 250.5 kcal/mol and H(e⁻) = 5/2 RT − 21.7 kcal/mol (ethanol); these constants shift IP, PDE, PA and
  ETE equally for all compounds (so PA + ETE = BDE + 42.54 kcal/mol for every site).
- 36 compounds, 181 O–H/C–H sites, 114 anions (108 sites with PA and ETE after excluding six anions in which the
  O–H proton moved to the carbanion), 367 structures.

## Data notes

- `data/input/metabolitos.csv`: the 36 compounds and eucalyptol (identifier, name, class, SMILES).
- `data/input/referencias_OH.csv`, `referencias_CH.csv`: reference BDEs and their sources.
- `data/input/composition_*.csv`: composition of the *C. sativa* samples (CANN-01 to CANN-03) and of the
  *H. lupulus* cone sample (LUP-01, only in the terpene file) as delivered by the laboratory. Empty cell = below the
  method detection limit.
- `data/input/abts_dpph_replicates.csv`: ABTS and DPPH readings per replicate (72 rows).
- Column and identifier names in the CSV files and the messages printed by some scripts are in Spanish, as in the
  original working folder (for example `rad_CH_alilico_3` = allylic C–H radical at atom 3).

## License and citation

- Code (folders `01_` to `05_` and `run_analysis.sh`): MIT License (see `LICENSE`).
- Data and calculation files (`data/`) and result tables (`results/`): CC BY 4.0 (see `LICENSE-DATA`).

If you use this repository, please cite the manuscript (citation to be added when published).
