#!/usr/bin/env python3
"""
Extract full hydrogen-bond geometry from PLIP XML reports for every ligand and
classify each contact by geometry (favourable / moderate / weak-marginal).

This deliberately goes beyond raw PLIP counts: a PLIP-detected contact is NOT
automatically a strong hydrogen bond. Classification uses donor-acceptor distance
and donor angle:
  favourable      : D-A <= 3.5 A and angle >= 120 deg
  moderate        : D-A <= 3.9 A and angle >= 100 deg
  weak/marginal   : otherwise (long distance and/or unfavourable angle)

Output: results/tables/hydrogen_bond_geometry.csv
"""
from pathlib import Path
import csv
import xml.etree.ElementTree as ET

REPO = Path(__file__).resolve().parents[2]
SUPP = REPO / 'results' / 'supplementary'
TAB = REPO / 'results' / 'tables'
TAB.mkdir(parents=True, exist_ok=True)

LIG_XML = {
    'Octylbenzene': SUPP / 'plip_octylbenzene' / 'complex_octylbenzene_report.xml',
    'HLC': SUPP / 'plip_hlc' / 'complex_hlc_report.xml',
    'C6-HSL': SUPP / 'plip_c6hsl' / 'report_c6hsl.xml',
    'C8-HSL': SUPP / 'plip_c8hsl' / 'report_c8hsl.xml',
    'C10-HSL': SUPP / 'plip_c10hsl' / 'report_c10hsl.xml',
}


def classify(dist_da, angle):
    if dist_da <= 3.5 and angle >= 120:
        return 'favourable'
    if dist_da <= 3.9 and angle >= 100:
        return 'moderate'
    return 'weak/marginal'


def main():
    rows = []
    for lig, xml in LIG_XML.items():
        if not xml.exists():
            continue
        root = ET.parse(xml).getroot()
        for hb in root.findall('.//hydrogen_bonds/hydrogen_bond'):
            resnr = hb.findtext('resnr')
            restype = hb.findtext('restype')
            sidechain = hb.findtext('sidechain')
            dist_ha = float(hb.findtext('dist_h-a'))
            dist_da = float(hb.findtext('dist_d-a'))
            angle = float(hb.findtext('don_angle'))
            protisdon = hb.findtext('protisdon') == 'True'
            donortype = hb.findtext('donortype')
            acceptortype = hb.findtext('acceptortype')
            # atom roles
            protein_atom = donortype if protisdon else acceptortype
            ligand_atom = acceptortype if protisdon else donortype
            donor = 'protein' if protisdon else 'ligand'
            acceptor = 'ligand' if protisdon else 'protein'
            rows.append({
                'ligand': lig, 'protein_residue': f'{restype}{resnr}',
                'sidechain': sidechain, 'protein_atom': protein_atom,
                'ligand_atom': ligand_atom, 'donor': donor, 'acceptor': acceptor,
                'donor_acceptor_distance_A': f'{dist_da:.2f}',
                'H_acceptor_distance_A': f'{dist_ha:.2f}',
                'donor_angle_deg': f'{angle:.1f}',
                'classification': classify(dist_da, angle),
            })
    cols = ['ligand', 'protein_residue', 'sidechain', 'protein_atom', 'ligand_atom',
            'donor', 'acceptor', 'donor_acceptor_distance_A', 'H_acceptor_distance_A',
            'donor_angle_deg', 'classification']
    out = TAB / 'hydrogen_bond_geometry.csv'
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print(f'Wrote {out} ({len(rows)} hydrogen-bond contacts)')
    # summary per ligand
    from collections import Counter
    for lig in LIG_XML:
        c = Counter(r['classification'] for r in rows if r['ligand'] == lig)
        res = sorted(set(r['protein_residue'] for r in rows if r['ligand'] == lig))
        print(f'  {lig:12s} residues={res} classes={dict(c)}')


if __name__ == '__main__':
    main()
