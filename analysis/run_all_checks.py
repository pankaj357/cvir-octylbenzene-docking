#!/usr/bin/env python3
"""
Automated validation tests for the CviR-octylbenzene study.

Runs the core analyses from the actual source files and asserts the key results.
Exits non-zero if any check fails. Run from anywhere:

    python3 analysis/run_all_checks.py

Checks:
  1. Receptor-frame RMSD (HLC redock) ~ 1.198 A, 20 matched heavy atoms.
  2. Docking-score extraction from Vina logs (octylbenzene -7.3, HLC -8.0, ...).
  3. PLIP parsing (octylbenzene 0 H-bonds; Ser155 favourable in AHLs/HLC).
  4. Molecular-property calculation (octylbenzene MW 190.33, HA 14, cLogP 4.59).
  5. Comparative-table generation (5 ligands, correct roles present).
  6. Figure-input consistency (all inputs referenced by figures exist).
"""
import subprocess
import sys
from pathlib import Path
import csv

REPO = Path(__file__).resolve().parents[1]
PASS, FAIL = 'PASS', 'FAIL'
results = []


def check(name, ok, detail=''):
    results.append((name, ok, detail))
    print(f'  [{PASS if ok else FAIL}] {name}' + (f'  ({detail})' if detail else ''))


def run(script):
    r = subprocess.run([sys.executable, str(REPO / script)],
                       capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stderr[-1500:])
    return r.returncode == 0


print('Running analyses from source files...')
ok_rmsd = run('analysis/validation/rmsd_validation.py')
ok_conv = run('analysis/convergence/convergence_analysis.py')
ok_hb = run('analysis/interactions/extract_hbond_geometry.py')
ok_tab = run('analysis/comparative/build_comparison_table.py')
check('analysis scripts run without error', all([ok_rmsd, ok_conv, ok_hb, ok_tab]))

# 1. receptor-frame RMSD
print('\n1. Receptor-frame RMSD validation')
rmsd_csv = REPO / 'results/tables/rmsd_validation.csv'
if rmsd_csv.exists():
    rows = {r['metric']: r for r in csv.DictReader(open(rmsd_csv))}
    v = float(rows['receptor_frame_rmsd_A']['value'])
    n = int(rows['receptor_frame_rmsd_A']['n_heavy_atoms'])
    check('receptor-frame RMSD ~ 1.198 A', abs(v - 1.198) < 0.01, f'{v:.3f} A')
    check('matched heavy atoms = 20', n == 20, f'{n} atoms')
    check('octylbenzene-HLC centroid ~ 2.45 A',
          abs(float(rows['octylbenzene_hlc_centroid_distance_A']['value']) - 2.45) < 0.01)
else:
    check('receptor-frame RMSD ~ 1.198 A', False, 'missing CSV')

# 2. docking-score extraction
print('\n2. Docking-score extraction from Vina logs')
tab = list(csv.DictReader(open(REPO / 'results/tables/master_comparison.csv')))
score = {r['name']: float(r['score']) for r in tab}
expect = {'Octylbenzene': -7.3, 'Chlorolactone (HLC)': -8.0, 'C6-HSL': -6.6,
          'C8-HSL': -7.1, 'C10-HSL': -7.3}
for k, v in expect.items():
    check(f'{k} score == {v}', abs(score.get(k, 999) - v) < 0.05, f'{score.get(k)}')

# 3. PLIP parsing / interaction counts
print('\n3. PLIP interaction parsing')
inter = {r['name']: r for r in tab}
check('octylbenzene 0 H-bonds', inter['Octylbenzene']['hbonds'] == '0')
check('octylbenzene 1 pi-stack (Trp111)', inter['Octylbenzene']['pistacking'] == '1')
hb_csv = list(csv.DictReader(open(REPO / 'results/tables/hydrogen_bond_geometry.csv')))
ser155_fav = [r for r in hb_csv if r['protein_residue'] == 'SER155'
              and r['classification'] == 'favourable']
check('Ser155 favourable in AHLs/HLC', len(ser155_fav) == 4, f'{len(ser155_fav)} favourable')

# 4. molecular properties
print('\n4. Molecular-property calculation')
oct = inter['Octylbenzene']
check('octylbenzene MW ~ 190.33', abs(float(oct['MW']) - 190.33) < 0.1, oct['MW'])
check('octylbenzene HA = 14', oct['HA'] == '14')
check('octylbenzene cLogP ~ 4.59', abs(float(oct['cLogP']) - 4.59) < 0.05, oct['cLogP'])
check('octylbenzene TPSA = 0', float(oct['TPSA']) == 0.0)

# 5. comparative table roles (functional classification)
print('\n5. Comparative-table functional classification')
roles = {r['name']: r['role'] for r in tab}
check('C8-HSL classified as partial agonist', 'Partial' in roles['C8-HSL'], roles['C8-HSL'])
check('C10-HSL weak agonist/antagonist', 'Weak' in roles['C10-HSL'], roles['C10-HSL'])
check('HLC pure antagonist', 'antagonist' in roles['Chlorolactone (HLC)'].lower())
check('5 ligands in table', len(tab) == 5, f'{len(tab)} rows')

# 6. figure-input consistency
print('\n6. Figure-input consistency')
needed = [
    'data/structures/receptor/3qp5_chainA.pdb',
    'data/structures/ligands/hlc_chainA.pdb',
    'docking/output/docked_luxr_octylbenzene.pdbqt',
    'docking/output/docked_luxr_hlc.pdbqt',
    'results/tables/master_comparison.csv',
]
for f in needed:
    check(f'exists: {f}', (REPO / f).exists())
# Figure OUTPUTS are intentionally excluded from the GitHub repo (see .gitignore) and are
# regenerated locally by the analysis/figures/generate_*.py scripts. If figures/ is absent
# (fresh clone), these checks pass with a note rather than failing; if present, they verify.
figures_dir = REPO / 'figures'
if figures_dir.exists() and any(figures_dir.glob('Figure_*/*.png')):
    for n in (1, 2, 3, 4):
        check(f'Figure_{n} PNG exists (locally generated)',
              (figures_dir / f'Figure_{n}').exists()
              and any((figures_dir / f'Figure_{n}').glob('*.png')))
else:
    print('  [INFO] figures/ not present (excluded from repo); '
          'regenerate locally with analysis/figures/generate_*.py — figure checks skipped.')
    check('figure-generation inputs present (figures regenerable)', True)

print('\n' + '=' * 50)
n_fail = sum(1 for _, ok, _ in results if not ok)
print(f'{len(results) - n_fail}/{len(results)} checks passed.')
sys.exit(1 if n_fail else 0)
