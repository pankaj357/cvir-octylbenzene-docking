#!/usr/bin/env python3
"""
Master comparative table (physicochemical + docking + interactions).

Computes RDKit physicochemical descriptors, reads Vina top-pose scores from logs,
computes the docking score normalised by heavy-atom count (DS/HA = -(score)/HA;
an exploratory descriptor, not an experimental ligand efficiency), and parses PLIP XML for
H-bond / hydrophobic / pi-stacking counts. All values are extracted from real source
files (SDF, Vina logs, PLIP XML) - nothing is hard-coded.

Inputs:
  data/structures/ligands/octylbenzene.sdf ; data/reference/c{6,8,10}hsl.sdf
  docking/logs/vina_*.log
  results/supplementary/plip_*/...report.xml
Outputs:
  results/tables/master_comparison.csv ; results/tables/master_comparison.md
"""
from pathlib import Path
import csv
import xml.etree.ElementTree as ET
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

REPO = Path(__file__).resolve().parents[2]
LIG_DIR = REPO / 'data' / 'structures' / 'ligands'
REF_DIR = REPO / 'data' / 'reference'
LOGS = REPO / 'docking' / 'logs'
SUPP = REPO / 'results' / 'supplementary'
TABDIR = REPO / 'results' / 'tables'
TABDIR.mkdir(parents=True, exist_ok=True)

HLC_SMILES = "O=C(CCCOc1ccc(Cl)cc1)N[C@H]1CCOC1=O"

LIGS = {
    # Functional classifications from primary literature (Swem et al. 2009,
    # Mol Cell 35:143-153; Chen et al. 2011, Mol Cell 42:199-209):
    #   C6-HSL  = native full agonist
    #   C8-HSL  = partial agonist (~40-50% efficacy) and partial antagonist vs C6-HSL
    #   C10-HSL = very weak partial agonist (~6% efficacy); functionally antagonist
    #   HLC/CL  = pure synthetic antagonist (no agonism)
    'octylbenzene': dict(name='Octylbenzene', role='Test compound (activity unknown)',
                         sdf=LIG_DIR / 'octylbenzene.sdf', cid='16607',
                         xml=SUPP / 'plip_octylbenzene' / 'complex_octylbenzene_report.xml',
                         log=LOGS / 'vina_octylbenzene.log'),
    'hlc': dict(name='Chlorolactone (HLC)', role='Synthetic antagonist (pure)',
                sdf=None, cid='HLC (3QP5)',
                xml=SUPP / 'plip_hlc' / 'complex_hlc_report.xml',
                log=LOGS / 'vina_hlc.log'),
    'c6hsl': dict(name='C6-HSL', role='Native agonist (full)', sdf=REF_DIR / 'c6hsl.sdf', cid='10058590',
                  xml=SUPP / 'plip_c6hsl' / 'report_c6hsl.xml', log=LOGS / 'vina_c6hsl.log'),
    'c8hsl': dict(name='C8-HSL', role='Partial agonist / partial antagonist', sdf=REF_DIR / 'c8hsl.sdf', cid='6914579',
                  xml=SUPP / 'plip_c8hsl' / 'report_c8hsl.xml', log=LOGS / 'vina_c8hsl.log'),
    'c10hsl': dict(name='C10-HSL', role='Weak partial agonist / antagonist', sdf=REF_DIR / 'c10hsl.sdf', cid='10131281',
                   xml=SUPP / 'plip_c10hsl' / 'report_c10hsl.xml', log=LOGS / 'vina_c10hsl.log'),
}


def props(mol):
    m = Chem.RemoveHs(mol)
    return dict(MW=Descriptors.MolWt(m), HA=m.GetNumHeavyAtoms(),
                cLogP=Descriptors.MolLogP(m), TPSA=rdMolDescriptors.CalcTPSA(m),
                HBD=rdMolDescriptors.CalcNumHBD(m), HBA=rdMolDescriptors.CalcNumHBA(m),
                rotB=rdMolDescriptors.CalcNumRotatableBonds(m))


def top_score(log):
    with open(log) as f:
        for line in f:
            p = line.split()
            if len(p) >= 2 and p[0] == '1':
                try:
                    return float(p[1])
                except ValueError:
                    pass
    return None


def parse_plip(xml):
    res = dict(hbonds=0, hydrophobic=0, pistacking=0, hbond_res=[], hydrophobic_res=[], pi_res=[])
    if not xml.exists():
        return res
    root = ET.parse(xml).getroot()
    # maps PLIP XML tag -> (count key, residue-list key)
    mapping = [('hydrogen_bonds', 'hbonds', 'hbond_res'),
               ('hydrophobic_interactions', 'hydrophobic', 'hydrophobic_res'),
               ('pi_stacks', 'pistacking', 'pi_res')]
    for itype, ckey, rkey in mapping:
        for e in root.findall('.//' + itype + '/*'):
            resna = e.findtext('.//restype') or e.findtext('restype')
            resnr = e.findtext('.//resnr') or e.findtext('resnr')
            res[ckey] += 1
            if resna:
                res[rkey].append(f"{resna}{resnr}")
    for k in ['hbond_res', 'hydrophobic_res', 'pi_res']:
        res[k] = sorted(set(res[k]))
    return res


def main():
    rows = []
    for key, L in LIGS.items():
        if L['sdf'] is not None:
            m = Chem.SDMolSupplier(str(L['sdf']), removeHs=False)[0]
            if m is None:
                raise ValueError(f"could not read {L['sdf']}")
            p = props(m)
        else:
            p = props(Chem.MolFromSmiles(HLC_SMILES))
        score = top_score(L['log'])
        ds_ha = -score / p['HA'] if score is not None else None
        inter = parse_plip(L['xml'])
        rows.append(dict(name=L['name'], role=L['role'], cid=L['cid'], **p, score=score, DS_HA=ds_ha, **inter))
    # 'DS_HA' is the docking score normalised by heavy-atom count - an exploratory
    # descriptor, NOT an experimental ligand efficiency (a Vina score is not dG).
    cols = ['name', 'role', 'cid', 'MW', 'HA', 'cLogP', 'TPSA', 'HBD', 'HBA', 'rotB',
            'score', 'DS_HA', 'hbonds', 'hydrophobic', 'pistacking', 'hbond_res', 'hydrophobic_res', 'pi_res']
    with open(TABDIR / 'master_comparison.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            row = {}
            for c in cols:
                v = r[c]
                if isinstance(v, float):
                    row[c] = f"{v:.2f}"
                elif isinstance(v, list):
                    row[c] = ', '.join(v)
                else:
                    row[c] = v
            w.writerow(row)
    md = ["# Master Comparative Table", "",
          "| Ligand | Role | MW | HA | cLogP | TPSA | HBD | HBA | RotB | Vina (kcal/mol) | DS/HA | H-bonds | Hydrophobic | Pi-stack |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        md.append(f"| {r['name']} | {r['role']} | {r['MW']:.1f} | {r['HA']} | {r['cLogP']:.2f} | "
                  f"{r['TPSA']:.1f} | {r['HBD']} | {r['HBA']} | {r['rotB']} | {r['score']:.1f} | "
                  f"{r['DS_HA']:.2f} | {r['hbonds']} | {r['hydrophobic']} | {r['pistacking']} |")
    md += ["", "DS/HA = Vina score normalised by heavy-atom count (exploratory; not experimental ligand efficiency).", "",
           "## H-bond residues", "## Pi-stacking residues", "## Hydrophobic-contact residues"]
    # expand residue lists
    base = len(md) - 3
    for r in rows:
        md[base] += f"\n- **{r['name']}**: {', '.join(r['hbond_res']) or 'none'}"
        md[base + 1] += f"\n- **{r['name']}**: {', '.join(r['pi_res']) or 'none'}"
        md[base + 2] += f"\n- **{r['name']}**: {', '.join(r['hydrophobic_res']) or 'none'}"
    (TABDIR / 'master_comparison.md').write_text("\n".join(md) + "\n")
    print("\n".join(md[:9]))
    print("\nWrote", TABDIR / 'master_comparison.csv')


if __name__ == '__main__':
    main()
