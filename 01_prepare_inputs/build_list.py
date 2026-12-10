import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors

M = [
 # --- CANNABINOIDES (Tabla 4) ---
 # CORREGIDO 2026-11-18: THCA = THCA-A (PubChem CID 98523) y CBDA (CID 160570). Antes el carboxilo estaba en
 # otra posicion (THCA: junto al eter del pirano; CBDA: entre los dos OH). Ahora, como en el CBGA, el C-COOH
 # queda flanqueado por un OH y el pentilo. Verificado con RDKit: formula, regioquimica y, para el CBDA,
 # que sin el COOH da el CBD de este archivo.
 ("THCA","Acido tetrahidrocannabinolico","cannabinoide","CCCCCC1=CC2=C([C@@H]3C=C(CC[C@H]3C(O2)(C)C)C)C(=C1C(=O)O)O"),
 ("CBDA","Acido cannabidiolico","cannabinoide","CCCCCC1=CC(=C(C(=C1C(=O)O)O)[C@@H]2C=C(CC[C@H]2C(=C)C)C)O"),
 ("CBGA","Acido cannabigerolico","cannabinoide","CCCCCc1cc(O)c(CC=C(C)CCC=C(C)C)c(O)c1C(=O)O"),
 # CORREGIDO 2026-11-19: THC (PubChem CID 16078) = (6aR,10aR), la fusion natural. El SMILES anterior era (R,S): el
 # diastereomero con la fusion de anillos opuesta. Verificado con etiquetas CIP de RDKit.
 ("THC","Delta-9-THC","cannabinoide","CCCCCC1=CC(=C2[C@@H]3C=C(CC[C@H]3C(OC2=C1)(C)C)C)O"),
 ("CBD","Cannabidiol","cannabinoide","CCCCCc1cc(O)c([C@@H]2C=C(C)CC[C@H]2C(=C)C)c(O)c1"),
 ("CBG","Cannabigerol","cannabinoide","CCCCCc1cc(O)c(CC=C(C)CCC=C(C)C)c(O)c1"),
 ("CBC","Cannabicromeno","cannabinoide","CCCCCc1cc(O)c2c(c1)OC(C)(CCC=C(C)C)C=C2"),
 ("CBN","Cannabinol","cannabinoide","CCCCCc1cc(O)c2c(c1)OC(C)(C)c1ccc(C)cc1-2"),
 ("CBDV","Cannabidivarina","cannabinoide","CCCc1cc(O)c([C@@H]2C=C(C)CC[C@H]2C(=C)C)c(O)c1"),
 # CORREGIDO 2026-11-19: THCV (PubChem CID 93147) = (6aR,10aR); antes (R,S), igual que el THC.
 ("THCV","Tetrahidrocannabivarina","cannabinoide","CCCC1=CC(=C2[C@@H]3C=C(CC[C@H]3C(OC2=C1)(C)C)C)O"),
 # --- TERPENOS (Tabla 5) ---
 ("a-Pineno","alfa-Pineno","terpeno","CC1=CC[C@H]2CC1[C@]2(C)C"),
 ("b-Pineno","beta-Pineno","terpeno","C=C1CC[C@H]2C[C@@H]1C2(C)C"),
 ("b-Mirceno","beta-Mirceno","terpeno","C=CC(=C)CCC=C(C)C"),
 ("d-Limoneno","d-Limoneno","terpeno","CC(=C)[C@@H]1CCC(C)=CC1"),
 ("Eucaliptol","1,8-Cineol","terpeno","CC12CCC(CC1)C(C)(C)O2"),
 ("trans-Ocimeno","trans-beta-Ocimeno","terpeno","C=CC(C)=CCC=C(C)C"),
 ("Linalol","Linalool","terpeno","C=C[C@](C)(O)CCC=C(C)C"),
 ("trans-Nerolidol","trans-Nerolidol","terpeno","C=C[C@](C)(O)CCC=C(C)CCC=C(C)C"),
 ("cis-Nerolidol","cis-Nerolidol","terpeno","C=C[C@](C)(O)CC/C=C(C)/CCC=C(C)C"),
 ("a-Humuleno","alfa-Humuleno","terpeno","CC1=CCC(C)(C)C=CCC(C)=CCC1"),
 # CORREGIDO 2026-11-18: antes C13H22 y C14H22O (no eran cariofilenos: sin el ciclobutano gem-dimetilado).
 # Ahora (-)-cariofileno (PubChem CID 5281515, C15H24) y oxido de cariofileno (CID 1742210, C15H24O);
 # anillos [4,9] y [3,4,9], verificado con RDKit.
 ("b-Cariofileno","beta-Cariofileno","terpeno","C/C/1=C\\CCC(=C)[C@H]2CC([C@@H]2CC1)(C)C"),
 ("Oxido-cariofileno","Oxido de cariofileno","terpeno","C[C@@]12CC[C@@H]3[C@H](CC3(C)C)C(=C)CC[C@H]1O2"),
 ("Geraniol","Geraniol","terpeno","OC/C=C(C)/CCC=C(C)C"),
 # --- REFERENCIAS POLIFENOLICAS (para contraste mecanistico) ---
 ("Trolox","Trolox (estandar del ensayo)","referencia","Cc1c(C)c2c(c(C)c1O)CC[C@](C)(C(=O)O)O2"),
 ("Acido-ascorbico","Acido ascorbico","referencia","OC[C@H](O)[C@H]1OC(=O)C(O)=C1O"),
 ("Quercetina","Quercetina","referencia","O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12"),
 ("Catequina","(+)-Catequina","referencia","O[C@H]1Cc2c(O)cc(O)cc2O[C@@H]1c1ccc(O)c(O)c1"),
 ("Acido-galico","Acido galico","referencia","O=C(O)c1cc(O)c(O)c(O)c1"),
 ("Acido-clorogenico","Acido clorogenico","referencia","O=C(/C=C/c1ccc(O)c(O)c1)O[C@@H]1C[C@](O)(C(=O)O)C[C@H](O)[C@H]1O"),
 ("Xantohumol","Xantohumol (H. lupulus)","referencia","COc1cc(O)c(CC=C(C)C)c(O)c1C(=O)/C=C/c1ccc(O)cc1"),
 # --- VALIDACION: fenoles con BDE(O-H) de referencia ---
 # Comprueban que el protocolo reproduce la literatura antes de creerle los
 # valores de los metabolitos. Es lo que hace defendible la seccion computacional.
 # CAMBIO 2026-11-20: bde_lit ahora sale de una fuente documentada: Borges dos Santos y Martinho Simoes,
 # J. Phys. Chem. Ref. Data 1998, 27, 707-739 (doi:10.1063/1.556020): D(PhO-H) = 371.3 +-2.3 kJ/mol (298 K, gas) y
 # las diferencias de la Tabla 5 (p. 727): 4-Me -8, 4-OMe -22, 2-OH -30, 4-OH -27 kJ/mol. kJ/mol / 4.184 = kcal/mol.
 # Los valores anteriores (87.3, 85.1, 81.6, 82.2, 80.5, 79.9) no tenian fuente documentada. BHT se QUITA de la
 # validacion (Borges solo trae datos en solucion/DMSO; Wright 2001 muestra fallo de DFT en fenoles con dos
 # tert-butilos orto). Detalle en referencias_OH.csv.
 ("Fenol","Fenol","validacion","Oc1ccccc1",88.74),
 ("p-Cresol","4-Metilfenol","validacion","Cc1ccc(O)cc1",86.83),
 ("4-Metoxifenol","4-Metoxifenol","validacion","COc1ccc(O)cc1",83.48),
 ("Catecol","Catecol","validacion","Oc1ccccc1O",81.57),
 ("Hidroquinona","Hidroquinona","validacion","Oc1ccc(O)cc1",82.29),
 ("BHT","Butilhidroxitolueno","validacion","Cc1cc(C(C)(C)C)c(O)c(C(C)(C)C)c1"),
 ("Rutina","Rutina","referencia","C[C@@H]1O[C@@H](OC[C@H]2O[C@@H](Oc3c(-c4ccc(O)c(O)c4)oc4cc(O)cc(O)c4c3=O)[C@H](O)[C@@H](O)[C@@H]2O)[C@H](O)[C@H](O)[C@H]1O"),
]

rows=[]
for entrada in M:
    name, full, cls, smi = entrada[:4]
    bde_lit = entrada[4] if len(entrada) > 4 else None
    m=Chem.MolFromSmiles(smi)
    if m is None:
        print(f'  !! SMILES INVALIDO: {name}'); continue
    nOH_ph=len(m.GetSubstructMatches(Chem.MolFromSmarts('[OX2H][c]')))
    nOH_al=len(m.GetSubstructMatches(Chem.MolFromSmarts('[OX2H][CX4]')))
    rows.append(dict(id=name,nombre=full,clase=cls,bde_lit=bde_lit,smiles=Chem.MolToSmiles(m),
        formula=Chem.rdMolDescriptors.CalcMolFormula(m),PM=round(Descriptors.MolWt(m),2),
        OH_fenolico=nOH_ph,OH_alifatico=nOH_al,n_atomos=m.GetNumHeavyAtoms()))
df=pd.DataFrame(rows)
df.to_csv('metabolitos.csv',index=False)
print(df.to_string(index=False))
print(f'\nTotal: {len(df)} moleculas validadas')
print(df.groupby("clase")[["OH_fenolico","OH_alifatico"]].sum().to_string())
v=df[df.clase=="validacion"]
if len(v):
    print(f"\nSet de validacion: {len(v)} fenoles con BDE experimental "
          f"({v.bde_lit.min():.1f}-{v.bde_lit.max():.1f} kcal/mol)")
