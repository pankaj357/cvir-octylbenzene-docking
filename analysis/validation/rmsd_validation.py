#!/usr/bin/env python3
"""
Docking-validation RMSD for the CviR-octylbenzene study.

Computes a *symmetry-corrected, receptor-frame* heavy-atom RMSD between the
crystallographic chlorolactone (HLC) and the redocked HLC top pose.

Methodology (corrected): the crystallographic HLC and the Vina redocked pose are
expressed in the SAME receptor coordinate frame (both are defined against 3QP5
chain A, which was held rigid and never moved). They therefore must NOT be
independently superimposed. The RMSD is computed directly in the common receptor
frame, minimised over the molecule's graph-automorphism group (the
para-chlorophenyl ring flip). If the receptor frames ever differed, the receptors
would be aligned first and the ligand RMSD then computed in that common frame.

Atom mapping: crystal/docked atoms are matched by PDB atom name to a SMILES
template (HLC_ROLE), giving a name->template-atom correspondence; the
automorphism group of the template supplies the symmetry-equivalent mappings.

Octylbenzene and HLC are different chemotypes, so a direct heavy-atom RMSD between
them is not meaningful; only the heavy-atom centroid separation is reported.

Inputs (repo-relative):
  data/structures/ligands/hlc_chainA.pdb        crystallographic HLC (chain A)
  docking/output/docked_luxr_hlc.pdbqt          redocked HLC (top pose)
  docking/output/docked_luxr_octylbenzene.pdbqt octylbenzene (top pose)
Output:
  results/supplementary/rmsd_validation.txt

Software: RDKit + NumPy. No absolute paths; run from anywhere.
"""
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

REPO = Path(__file__).resolve().parents[2]
LIG_DIR = REPO / 'data' / 'structures' / 'ligands'
DOCK_OUT = REPO / 'docking' / 'output'
SUPP = REPO / 'results' / 'supplementary'
SUPP.mkdir(parents=True, exist_ok=True)

HLC_SMILES = "O=C(CCCOc1ccc(Cl)cc1)N[C@H]1CCOC1=O"

# PDB atom-name -> structural role (used to locate atoms in the SMILES template).
HLC_ROLE = {
    'O1': 'lactone_carbonyl_O', 'C1': 'lactone_carbonyl_C', 'O2': 'lactone_ring_O',
    'C2': 'lactone_ch2_a', 'C3': 'lactone_ch2_b', 'C4': 'chiral_ring_ch',
    'N1': 'amide_N', 'C5': 'amide_carbonyl_C', 'O4': 'amide_carbonyl_O',
    'C6': 'chain_ch2_1', 'C7': 'chain_ch2_2', 'C8': 'chain_ch2_3',
    'O3': 'phenoxy_O', 'C9': 'phenyl_ipso', 'C10': 'phenyl_ortho_a',
    'C11': 'phenyl_meta_a', 'C12': 'phenyl_ipso_cl', 'C13': 'phenyl_meta_b',
    'C14': 'phenyl_ortho_b', 'CL1': 'chlorine',
}


def parse_coords(path, names=None, model=1):
    """Return {atom_name: (x,y,z)} for one model (default model 1 = top pose)."""
    coords, cur = {}, 1
    with open(path) as f:
        for line in f:
            if line.startswith('MODEL'):
                try:
                    cur = int(line.split()[-1])
                except (IndexError, ValueError):
                    cur = 1
                continue
            if line.startswith('ENDMDL'):
                continue
            if line.startswith(('ATOM', 'HETATM')) and cur == model:
                name = line[12:16].strip()
                if names is not None and name not in names:
                    continue
                coords[name] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    return coords


def build_template():
    ref = Chem.AddHs(Chem.MolFromSmiles(HLC_SMILES))
    idx = {}
    amide_n = [a.GetIdx() for a in ref.GetAtoms() if a.GetSymbol() == 'N'][0]
    idx['amide_N'] = amide_n
    nbrs = [n.GetIdx() for n in ref.GetAtomWithIdx(amide_n).GetNeighbors()]
    carbonyl_c = [i for i in nbrs if any(b.GetBondType() == Chem.BondType.DOUBLE
                                        for b in ref.GetAtomWithIdx(i).GetBonds())][0]
    chiral_c = [i for i in nbrs if i != carbonyl_c][0]
    idx['amide_carbonyl_C'] = carbonyl_c
    idx['chiral_ring_ch'] = chiral_c
    idx['amide_carbonyl_O'] = [n.GetIdx() for n in ref.GetAtomWithIdx(carbonyl_c).GetNeighbors()
                               if ref.GetAtomWithIdx(n.GetIdx()).GetSymbol() == 'O' and
                               ref.GetBondBetweenAtoms(carbonyl_c, n.GetIdx()).GetBondType() == Chem.BondType.DOUBLE][0]
    chain, cur, prev = [], carbonyl_c, None
    for _ in range(4):
        nxt = [n.GetIdx() for n in ref.GetAtomWithIdx(cur).GetNeighbors()
               if n.GetIdx() != prev and ref.GetAtomWithIdx(n.GetIdx()).GetSymbol() in ('C', 'O')
               and ref.GetBondBetweenAtoms(cur, n.GetIdx()).GetBondType() == Chem.BondType.SINGLE
               and n.GetIdx() != carbonyl_c]
        if not nxt:
            break
        nxt = nxt[0]
        chain.append(nxt); prev, cur = cur, nxt
    for r, i in zip(['chain_ch2_1', 'chain_ch2_2', 'chain_ch2_3', 'phenoxy_O'], chain[:4]):
        idx[r] = i
    phenoxy_o = idx['phenoxy_O']
    phenyl = [a.GetIdx() for a in ref.GetAtoms() if a.GetSymbol() == 'C' and a.GetIsAromatic()]
    ipso = [n.GetIdx() for n in ref.GetAtomWithIdx(phenoxy_o).GetNeighbors() if n.GetIdx() in phenyl][0]
    cl = [a.GetIdx() for a in ref.GetAtoms() if a.GetSymbol() == 'Cl'][0]
    idx['phenyl_ipso'] = ipso
    idx['phenyl_ipso_cl'] = [n.GetIdx() for n in ref.GetAtomWithIdx(cl).GetNeighbors()][0]
    ring, cur, prev = [ipso], ipso, phenoxy_o
    while len(ring) < 6:
        nxt = [n.GetIdx() for n in ref.GetAtomWithIdx(cur).GetNeighbors()
               if ref.GetAtomWithIdx(n.GetIdx()).GetIsAromatic() and n.GetIdx() != prev]
        if not nxt:
            break
        nxt = nxt[0]; ring.append(nxt); prev, cur = cur, nxt
    if len(ring) == 6:
        for r, i in zip(['phenyl_ortho_a', 'phenyl_meta_a', 'phenyl_ipso_cl',
                         'phenyl_meta_b', 'phenyl_ortho_b'], ring[1:6]):
            idx[r] = i
    ch_nbrs = [n.GetIdx() for n in ref.GetAtomWithIdx(chiral_c).GetNeighbors() if n.GetIdx() != amide_n]
    ring_carbonyl = [i for i in ch_nbrs if any(b.GetBondType() == Chem.BondType.DOUBLE
                                               for b in ref.GetAtomWithIdx(i).GetBonds())][0]
    idx['lactone_carbonyl_C'] = ring_carbonyl
    idx['lactone_carbonyl_O'] = [n.GetIdx() for n in ref.GetAtomWithIdx(ring_carbonyl).GetNeighbors()
                                 if ref.GetAtomWithIdx(n.GetIdx()).GetSymbol() == 'O' and
                                 ref.GetBondBetweenAtoms(ring_carbonyl, n.GetIdx()).GetBondType() == Chem.BondType.DOUBLE][0]
    idx['lactone_ring_O'] = [i for i in [n.GetIdx() for n in ref.GetAtomWithIdx(ring_carbonyl).GetNeighbors()]
                             if ref.GetAtomWithIdx(i).GetSymbol() == 'O' and i != idx['lactone_carbonyl_O']][0]
    ch2s = [i for i in ch_nbrs if i != ring_carbonyl]
    idx['lactone_ch2_b'] = ch2s[0]
    idx['lactone_ch2_a'] = [n.GetIdx() for n in ref.GetAtomWithIdx(ch2s[0]).GetNeighbors()
                            if ref.GetAtomWithIdx(n.GetIdx()).GetSymbol() == 'C' and n.GetIdx() != chiral_c][0]
    idx['chlorine'] = cl
    name_to_idx = {}
    for name, role in HLC_ROLE.items():
        if role not in idx:
            raise ValueError(f"role {role} unresolved")
        name_to_idx[name] = idx[role]
    return ref, name_to_idx


def set_coords(mol, name_to_idx, coords):
    heavy = [a for a in mol.GetAtoms() if a.GetSymbol() != 'H']
    h2n = {a.GetIdx(): i for i, a in enumerate(heavy)}
    conf = Chem.Conformer(len(heavy))
    for name, i in name_to_idx.items():
        if name not in coords:
            raise ValueError(f"atom {name} missing")
        conf.SetAtomPosition(h2n[i], coords[name])
    rw = Chem.RWMol()
    for a in heavy:
        rw.AddAtom(Chem.Atom(a.GetSymbol()))
    for b in mol.GetBonds():
        a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if a1 in h2n and a2 in h2n:
            rw.AddBond(h2n[a1], h2n[a2], b.GetBondType())
    m = rw.GetMol()
    m.AddConformer(conf, assignId=True)
    return m


def kabsch(P, Q):
    Pc = P - P.mean(0); Qc = Q - Q.mean(0)
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    D = np.diag([1, 1, np.sign(np.linalg.det(U @ Vt))])
    return Pc @ (U @ D @ Vt), Qc


def sym_rmsd(ref_mol, prb_mol, align=False):
    """Symmetry-aware heavy-atom RMSD.
    align=False (default, correct here): receptor-frame RMSD - no superposition,
        both coordinate sets already share the receptor frame.
    align=True: legacy independently-aligned RMSD (reported for reference only).
    Returns (min RMSD over automorphisms, number of automorphisms)."""
    R = ref_mol.GetConformer().GetPositions()
    P = prb_mol.GetConformer().GetPositions()
    autos = ref_mol.GetSubstructMatches(ref_mol, uniquify=False)
    best = None
    for perm in autos:
        if align:
            Pa, Qa = kabsch(P, R[list(perm)])
        else:
            Pa, Qa = P, R[list(perm)]
        r = float(np.sqrt(((Pa - Qa) ** 2).sum(1).mean()))
        best = r if best is None else min(best, r)
    return best, len(autos)


def main():
    ref, n2i = build_template()
    xtal = parse_coords(LIG_DIR / 'hlc_chainA.pdb', set(n2i))
    docked = parse_coords(DOCK_OUT / 'docked_luxr_hlc.pdbqt', set(n2i))
    n_matched = len(set(xtal) & set(docked))
    ref_mol = set_coords(ref, n2i, xtal)
    prb_mol = set_coords(ref, n2i, docked)
    rmsd_sym, n_auto = sym_rmsd(ref_mol, prb_mol, align=False)   # receptor-frame (correct)
    rmsd_aligned, _ = sym_rmsd(ref_mol, prb_mol, align=True)       # reference only
    Pa, Qa = kabsch(prb_mol.GetConformer().GetPositions(), ref_mol.GetConformer().GetPositions())
    rmsd_naive = float(np.sqrt(((Pa - Qa) ** 2).sum(1).mean()))

    oct_docked = parse_coords(DOCK_OUT / 'docked_luxr_octylbenzene.pdbqt')
    com_oct = np.array(list(oct_docked.values())).mean(0)
    com_hlc = np.array(list(xtal.values())).mean(0)
    com_dist = float(np.linalg.norm(com_oct - com_hlc))

    lines = [
        "REDOKING / POSE VALIDATION (receptor-frame methodology)",
        "=" * 60, "",
        "Receptor: 3QP5 chain A (rigid, identical reference frame); receptor not moved.",
        "Atom mapping: PDB atom name -> SMILES template (HLC_ROLE); RMSD minimised",
        "over the template graph-automorphism group (para-chlorophenyl ring flip).", "",
        f"HLC template heavy atoms: {ref_mol.GetNumAtoms()}",
        f"Matched heavy atoms (crystal vs redocked): {n_matched}",
        f"Graph automorphisms considered: {n_auto}",
        f"Receptor-frame redock HLC RMSD (symmetry-aware, no superposition): {rmsd_sym:.3f} Å",
        f"   [reference] independently-aligned RMSD (NOT used): {rmsd_aligned:.3f} Å",
        "",
        "Interpretation: receptor-frame RMSD <= ~2.0 Å indicates the docking",
        "reproduced the crystallographic binding mode in the correct position.",
        "",
        "Octylbenzene vs crystallographic HLC:",
        "  direct heavy-atom RMSD not meaningful (different chemotypes).",
        f"  heavy-atom centroid distance: {com_dist:.3f} Å",
    ]
    (SUPP / 'rmsd_validation.txt').write_text("\n".join(lines) + "\n")
    # machine-readable table
    import csv
    TAB = REPO / 'results' / 'tables'
    TAB.mkdir(parents=True, exist_ok=True)
    with open(TAB / 'rmsd_validation.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['metric', 'value', 'n_heavy_atoms', 'n_automorphisms', 'method'])
        w.writerow(['receptor_frame_rmsd_A', f'{rmsd_sym:.3f}', n_matched, n_auto,
                    'symmetry-aware, no superposition (shared receptor frame)'])
        w.writerow(['aligned_rmsd_A_reference_only', f'{rmsd_aligned:.3f}', n_matched, n_auto,
                    'independent ligand superposition - NOT the validation metric'])
        w.writerow(['octylbenzene_hlc_centroid_distance_A', f'{com_dist:.3f}', 'n/a', 'n/a',
                    'heavy-atom centroid (different chemotypes)'])
    print("\n".join(lines))


if __name__ == '__main__':
    main()
