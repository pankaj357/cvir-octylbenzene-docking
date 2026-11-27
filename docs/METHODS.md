# Methods

Detailed, reproducible methodology. Exact commands and versions are in
`REPRODUCIBILITY.md`. Residues are numbered by PDB 3QP5 chain A.

## 1. Receptor

Crystal structure of the LuxR-family regulator CviR from *Chromobacterium violaceum*
(PDB **3QP5**, 3.25 Å resolution), bound to the antagonist chlorolactone (HLC) [Chen et
al., 2011, *Mol Cell* 42:199–209]. Biological-assembly analysis shows a dimer; because
the AHL-binding pocket lies within a single ligand-binding domain, **chain A** was used
as a representative monomer (an established simplification that neglects the
cross-subunit DNA-binding arrangement). We emphasise that 3QP5 is an
**antagonist-bound (closed) conformation**; an agonist-bound CviR LBD structure
(PDB 3QP1, bound to C6-HSL) exists but was not mixed in, to preserve a single common
receptor frame for all ligands. Results therefore describe predicted ligand
**accommodation** within an antagonist-bound conformation, not agonist/antagonist
recognition. Waters and non-protein atoms were removed; polar hydrogens and Gasteiger charges were assigned at pH 7.4 with Open Babel
3.2.1 (`data/structures/receptor/luxr_receptor.pdbqt`).

## 2. Ligands

- **Octylbenzene** (PubChem CID 16607; C14H22; MW 190.33 g/mol; SMILES
  `CCCCCCCCc1ccccc1`) — the test compound.
- **C6-HSL** (CID 10058590) — native **full agonist**.
- **C8-HSL** (CID 6914579) — **partial agonist / partial antagonist**.
- **C10-HSL** (CID 10131281) — **weak partial agonist / antagonist**.
- **Chlorolactone (HLC)** — **pure synthetic antagonist**; coordinates taken from 3QP5
  chain A.

Functional classifications follow the primary CviR activity series (Swem et al. 2009,
Mol Cell 35:143-153; Chen et al. 2011, Mol Cell 42:199-209).

Ligand SDFs were downloaded from PubChem (3D) and converted to PDBQT with Gasteiger
charges using Open Babel. Identities and stereochemistry were verified against PubChem.

## 3. Docking

AutoDock Vina **v1.1.2**. Cubic grid 20 × 20 × 20 Å centred on the co-crystallised HLC
of chain A (centre X = 32.338, Y = 15.720, Z = −2.894 Å). Exhaustiveness 32, 20 output
poses, energy range 4 kcal/mol; rigid receptor. **Identical** grid and search parameters
were used for every ligand. Octylbenzene was additionally run with three random seeds
(12345, 67890, 11111).

## 4. Docking validation

- **Redocking (receptor-frame RMSD).** HLC was redocked. Because the receptor is rigid
  and identical to the crystallographic reference, the crystal and redocked ligands share
  the same receptor frame and were **not** independently superimposed. The heavy-atom
  RMSD was computed directly in that frame, minimised over the graph-automorphism group
  of HLC (the para-chlorophenyl ring flip); atoms were matched by name to a SMILES
  topology template (20 heavy atoms).
- **Convergence.** Spread of top-pose scores and symmetry-aware, receptor-frame RMSD of
  the top poses across the three octylbenzene seed runs.

## 5. Interaction analysis

PLIP **v3.0.1** on receptor + top-pose complexes. Hydrogen bonds, hydrophobic contacts
and π-stacking were recorded, and the full hydrogen-bond geometry (donor/acceptor,
donor-acceptor distance, H-acceptor distance, donor angle) was extracted from the PLIP
XML and classified favourable (<=3.5 A, >=120 deg) / moderate (<=3.9 A, >=100 deg) /
weak-marginal. A redock RMSD for the reference AHLs is not applicable (3QP5 contains
only HLC).

## 6. Molecular properties and docking-score normalisation

RDKit: molecular weight, heavy-atom count, cLogP, topological polar surface area,
H-bond donor/acceptor counts, rotatable bonds. DS/HA = -(Vina score)/(heavy-atom
count) is an exploratory descriptor, **not** an experimental ligand efficiency. The
five-ligand score-size relationship is exploratory (n=5, size and hydrophobicity
confounded); no fitted relationship or statistical claim is made.

## 7. Figures

Figures 1–2: PyMOL 3.1.0 (ray-traced, 300 dpi). Figure 3: RDKit + Matplotlib 2D
interaction summary. Figure 4: Matplotlib comparative chart (data read from the master
comparison table).

## 8. Software versions

| Tool | Version |
|---|---|
| AutoDock Vina | 1.1.2 |
| Open Babel | 3.2.1 |
| RDKit | 2026.03.1 |
| PLIP | 3.0.1 |
| PyMOL (open-source) | 3.1.0 |
| Python | 3.11 |
