"""
build_data_s1.py - Builds Data S1 (Data_S1.xlsx) from the two CSV tables written by table_s2_site_type_summary.py
(sheet Sites, 181 sites) and data_s1_compounds.py (sheet Compounds, 36 compounds), plus the sheet Notes.

Usage:
    python build_data_s1.py --sites <Data_S1_all_sites.csv> --compounds <Data_S1_compounds.csv> --out <Data_S1.xlsx>
"""
import argparse
import csv
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill

NOTES = {
    "A1": "Notes",
    "A3": "Supporting data for the manuscript: descriptors calculated for 36 compounds (10 cannabinoids, 12 terpenoids, 8 reference antioxidants, and 6 validation phenols). All energies are in kcal/mol. An empty cell indicates that the value is not available or does not apply. IP, PDE, PA, and ETE include fixed solvation enthalpies of the proton (−250.5 kcal/mol) and the electron (−21.7 kcal/mol), taken from published IEF-PCM B3LYP/aug-cc-pVQZ values for ethanol (see Computational Methods in the manuscript); these constants are the same for all compounds, so they change the absolute values of these four descriptors but not the differences between compounds.",
    "A8": "Sheet \"Sites\": descriptors of the 181 O–H and C–H sites. BDE, bond dissociation enthalpy; IP, ionization potential; PDE, proton dissociation enthalpy; PA, proton affinity; ETE, electron transfer enthalpy. The IP is a property of the molecule and is repeated for each of its sites. Atom, index of the O or C atom in the RDKit structure generated from the SMILES. PA and ETE are available only for the 108 sites with a calculated anion; for six allylic C–H sites of cannabinoids they were excluded because a proton moved from an O–H to the carbanion during the optimization of the anion (see column Note).",
    "A13": "Sheet \"Compounds\": descriptors of the weakest bond and of the donor O–H of each compound. The weakest bond is the bond with the lowest BDE. The lowest O–H BDE is the lowest BDE among the phenolic and enolic O–H. The donor O–H is the phenolic or enolic O–H with the lowest PA, and the PA and ETE given are those of this site. The lowest PA is the minimum among all sites of the molecule. An empty cell indicates that the compound has no phenolic or enolic O–H."
}

WIDTHS_SITES = [17.7, 20.0, 13.5, 6.0, 13.3, 11.3, 13.2, 11.8, 12.7, 80.7]
WIDTHS_COMP = [17.7, 20.0, 14.0, 27.0, 23.3, 11.3, 23.0, 23.8, 26.7]
HEAD_FILL = PatternFill("solid", fgColor="D9D9D9")


def leer(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.reader(f))


def hoja(ws, tabla, text_cols, widths):
    """Writes a table: text columns as text, the rest as numbers (0.00); empty cells stay empty."""
    for r, fila in enumerate(tabla, start=1):
        for c, v in enumerate(fila, start=1):
            cell = ws.cell(row=r, column=c)
            if r == 1:
                cell.value = v
                cell.font = Font(bold=True)
                cell.fill = HEAD_FILL
                cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            elif v == "":
                continue
            elif (c - 1) in text_cols:
                cell.value = v
            else:
                cell.value = float(v) if "." in v else int(v)
                if "." in v:
                    cell.number_format = "0.00"
    ws.row_dimensions[1].height = 34
    for i, w in enumerate(widths, start=1):
        ws.column_dimensions[chr(64 + i)].width = w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", required=True)
    ap.add_argument("--compounds", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sites, comp = leer(a.sites), leer(a.compounds)
    assert len(sites) == 182 and len(comp) == 37, (len(sites), len(comp))

    wb = Workbook()
    ws = wb.active
    ws.title = "Sites"
    hoja(ws, sites, {0, 1, 2, 9}, WIDTHS_SITES)
    ws = wb.create_sheet("Compounds")
    hoja(ws, comp, {0, 1, 2}, WIDTHS_COMP)
    ws = wb.create_sheet("Notes")
    ws["A1"] = NOTES["A1"]
    ws["A1"].font = Font(bold=True)
    for top, bottom, key in ((3, 6, "A3"), (8, 11, "A8"), (13, 16, "A13")):
        ws.merge_cells(start_row=top, start_column=1, end_row=bottom, end_column=11)
        ws.cell(row=top, column=1).value = NOTES[key]
        ws.cell(row=top, column=1).alignment = Alignment(wrap_text=True, vertical="top")
    for c in range(1, 12):
        ws.column_dimensions[chr(64 + c)].width = 14
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    wb.save(a.out)
    print(f"Written {a.out}: Sites {len(sites) - 1} rows, Compounds {len(comp) - 1} rows")


if __name__ == "__main__":
    main()
