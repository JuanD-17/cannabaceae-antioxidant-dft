#!/usr/bin/env bash
# run_analysis.sh - Reproduces every number, table and figure of the manuscript from the deposited ORCA outputs.
#
# It does NOT run ORCA or xtb (see 02_run_calculations/ for that): it starts from the energies already in
# data/orca_jobs/*/**/orca.out and ends in results/ (figures, tables, Data S1).
#
#   conda env create -f environment.yml && conda activate cannabaceae-antioxidant-dft
#   bash run_analysis.sh
#
# Takes about a minute. Step 0 checks the ORCA inputs and outputs of the 370 species used. Each step prints what it does; the last step (check_numbers.py) stops with an error if a
# number quoted in the manuscript is not reproduced.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${PYTHON:-python}"
R="$ROOT/results"
mkdir -p "$R/intermediate" "$R/figure_inputs"

echo "== 0. Protocol check of the species used (r2SCAN-3c, SMD ethanol, UKS, normal termination)"
"$PY" "$ROOT/03_descriptors/check_protocol.py"

echo "== 1. Energies -> descriptors (BDE, IP, PDE, PA, ETE), 181 sites"
( cd "$ROOT/data/orca_jobs" && "$PY" "$ROOT/03_descriptors/collect_descriptors.py" --motor orca \
    --jobs dft_jobs dft_jobs_etanol130 dft_jobs_recalc dft_jobs_recalc2 dft_jobs_ch dft_jobs_cbda \
    --sustituir dft_jobs_recalc dft_jobs_recalc2 --conservar dft_jobs_ch dft_jobs_cbda \
    --metabolitos "$ROOT/data/input/metabolitos.csv" --out "$R/intermediate/descriptors" > "$R/intermediate/collect_descriptors.log" )

echo "== 2. Descriptors by mechanism (HAT, SPLET, SET-PT)"
"$PY" "$ROOT/03_descriptors/analyze_mechanisms.py" --sitios "$R/intermediate/descriptors/descriptores_por_sitio.csv" \
    --out "$R/intermediate/descriptors" --metabolitos "$ROOT/data/input/metabolitos.csv" > /dev/null

echo "== 3. Exclusion of the six anions with proton transfer (108 sites with PA and ETE)"
"$PY" "$ROOT/03_descriptors/exclude_transfer_anions.py" --sitios "$R/intermediate/descriptors/descriptores_por_sitio.csv" \
    --moleculas "$R/intermediate/descriptors/mecanismos_por_molecula.csv" --out "$R/figure_inputs"

echo "== 4. C-H validation (propene, toluene, 1,4-cyclohexadiene)"
( cd "$ROOT/data/orca_jobs" && "$PY" "$ROOT/03_descriptors/collect_descriptors.py" --motor orca --jobs dft_jobs_valch \
    --metabolitos "$ROOT/data/input/metabolitos.csv" --out "$R/intermediate/validation_ch" > "$R/intermediate/collect_validation_ch.log" )
"$PY" "$ROOT/03_descriptors/validation_ch.py" --sitios "$R/intermediate/validation_ch/descriptores_por_sitio.csv" \
    --referencias "$ROOT/data/input/referencias_CH.csv" --out "$R/figure_inputs"

echo "== 5. Composition-weighted averages (Table 1)"
"$PY" "$ROOT/03_descriptors/weighted_averages.py" --moleculas "$R/figure_inputs/mecanismos_por_molecula.csv" \
    --composicion "$ROOT/data/input" --out "$R/weighted_averages" > "$R/weighted_averages.log"

echo "== 6. Statistics: one-way ANOVA + Tukey HSD of ABTS and DPPH (four extracts)"
"$PY" "$ROOT/04_statistics/tukey_abts_dpph.py"

echo "== 7. Inputs of the figures and tables"
cp "$R/intermediate/descriptors/control_validacion.csv" "$R/figure_inputs/control_validacion.csv"
cp "$ROOT/data/input/referencias_OH.csv" "$ROOT/data/input/referencias_CH.csv" "$R/figure_inputs/"
cp "$ROOT/data/input/abts_dpph_replicates.csv" "$R/figure_inputs/datos_abts_dpph.csv"

echo "== 8. Figures 1-3, Figures S1-S3, Tables S1, S2, S5, Data S1"
cd "$ROOT/05_figures_tables"
for s in figure_1_workflow figure_2_pa_ete_map figure_3_abts_dpph_heatmap figure_s1_bde_validation figure_s2_bde_ranking \
         figure_s3_descriptors_by_class table_s1_bde_validation table_s2_site_type_summary data_s1_compounds \
         table_s5_antioxidant_assays; do
  echo "   $s.py"; "$PY" "$s.py" > /dev/null
done
"$PY" build_data_s1.py --sites "$R/supplementary/datos/Data_S1_all_sites.csv" \
    --compounds "$R/supplementary/datos/Data_S1_compounds.csv" --out "$R/supplementary/Data_S1.xlsx"

echo "== 9. Check of the numbers quoted in the manuscript"
"$PY" check_numbers.py
echo "Done. Results in $R"
