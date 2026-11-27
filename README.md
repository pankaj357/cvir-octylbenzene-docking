# CviR–Octylbenzene Molecular Docking Study

A reproducible, validation-oriented **computational docking** workflow that investigates
whether the hydrophobic compound **octylbenzene** can be *accommodated* in the
ligand-binding pocket of the LuxR-family quorum-sensing regulator **CviR** (PDB 3QP5),
compared against a panel of native and synthetic AHL ligands.

> **Scope / scientific honesty.** This is a computational molecular-docking study. The
> results are **structural predictions** of ligand accommodation, **not** experimental
> proof of binding, affinity, or biological activity. **No molecular-dynamics simulations
> and no wet-lab experiments were performed** in this work; both are identified as future
> work. Docking scores describe predicted pocket occupancy, not function.

---

## 1. Project objective

Quorum sensing (QS) in Gram-negative bacteria is mediated by LuxR-family transcriptional
regulators that bind N-acyl-homoserine lactone (AHL) signals. CviR (from *Chromobacterium
violaceum*) is a well-characterised model receptor. This project asks a deliberately
narrow structural question: can a purely hydrophobic, non-AHL molecule (octylbenzene) be
accommodated in the CviR AHL-binding pocket, and how does its predicted interaction
profile compare with that of established AHL ligands?

The ligand panel spans the experimentally defined CviR efficacy series: the native full
agonist **C6-HSL**, the partial agonist **C8-HSL**, the weak agonist/antagonist
**C10-HSL**, and the pure synthetic antagonist **chlorolactone (HLC)**, plus the test
compound **octylbenzene**.

## 2. Computational workflow

1. **Prepare** the receptor (3QP5 chain A) and ligands (octylbenzene, HLC, C6/C8/C10-HSL).
2. **Dock** all compounds with AutoDock Vina into a grid centred on the co-crystallised
   HLC, using identical parameters for every ligand.
3. **Validate** the protocol by redocking HLC (receptor-frame, symmetry-aware heavy-atom
   RMSD) and by multi-seed convergence analysis for octylbenzene.
4. **Profile** protein–ligand interactions with PLIP, extracting full hydrogen-bond
   geometry (not just counts).
5. **Compare** physicochemical descriptors, docking scores, docking-score-per-heavy-atom
   (DS/HA) and interaction types across the panel.
6. **Generate** figures (excluded from this repository; see below).

## 3. Software and tools

| Tool | Version | Purpose |
|---|---|---|
| AutoDock Vina | 1.1.2 | molecular docking |
| Open Babel | 3.2.1 | structure preparation / conversion |
| RDKit | 2026.03.1 | descriptors, DS/HA normalisation |
| PLIP | 3.0.1 | interaction profiling |
| PyMOL (open-source) | 3.1.0 | 3D figures (generated locally) |
| Python | 3.11 | analysis |
| Matplotlib | (env) | 2D figures (generated locally) |

## 4. Repository structure

```
LuxR_Octylbenzene/
├── README.md                 this file
├── LICENSE                   MIT license
├── CITATION.cff              citation metadata
├── .gitignore
├── environment.yml           conda environment
├── requirements.txt          pip requirements
├── data/
│   ├── structures/
│   │   ├── receptor/         3qp5.pdb, 3qp5_chainA.pdb, luxr_receptor.pdbqt
│   │   └── ligands/          octylbenzene.sdf/.pdbqt, hlc_chainA.pdb, hlc_control.pdbqt
│   └── reference/            c6hsl / c8hsl / c10hsl .sdf/.pdbqt
├── docking/
│   ├── configurations/       Vina config files (all ligands + seeds)
│   ├── output/               raw Vina poses (.pdbqt)
│   └── logs/                 Vina logs (retained for reproducibility)
├── analysis/
│   ├── validation/           validate redock RMSD
│   ├── convergence/          multi-seed convergence
│   ├── interactions/         hydrogen-bond geometry extraction
│   ├── comparative/          build the ligand comparison table
│   ├── figures/              generate_*.py figure scripts (output is git-ignored)
│   └── run_all_checks.py     automated validation tests
├── results/
│   ├── tables/               comparison / RMSD / convergence / H-bond CSVs
│   ├── structures/           receptor+ligand complexes for PLIP
│   └── supplementary/        PLIP reports, validation & convergence summaries
└── docs/
    ├── METHODS.md
    ├── REPRODUCIBILITY.md
    └── DATA_AVAILABILITY.md
```

Figures (`figures/`), the manuscript, and the submission package are **not** part of this
repository (see `.gitignore`); they are generated/preserved locally.

## 5. Installation

```bash
conda env create -f environment.yml
conda activate luxr_revision
```

AutoDock Vina must be **v1.1.2** for exact reproduction. If your `vina` is a different
version, install the official 1.1.2 binary (see `docs/REPRODUCIBILITY.md`).

## 6. Reproduce the workflow

All scripts resolve paths relative to the repository root; run them from anywhere.

**Docking** (from the repo root, with Vina 1.1.2 on your `PATH`):
```bash
vina --config docking/configurations/config_octylbenzene.txt
# ... and the other configs in docking/configurations/
```

**Analysis** (regenerates every table/validation from the raw docking outputs):
```bash
python3 analysis/validation/rmsd_validation.py          # redock RMSD
python3 analysis/convergence/convergence_analysis.py     # convergence
python3 analysis/interactions/extract_hbond_geometry.py   # H-bond geometry
python3 analysis/comparative/build_comparison_table.py    # master comparison table
```

**Figures** (written to `figures/`, which is git-ignored):
```bash
pymol -c analysis/figures/generate_binding_pocket_figure.py
pymol -c analysis/figures/generate_ligand_superposition_figure.py
python3 analysis/figures/generate_interaction_schematic_figure.py
python3 analysis/figures/generate_comparative_analysis_figure.py
```

## 7. Run the automated tests

```bash
python3 analysis/run_all_checks.py
```
This re-derives the key results from the raw files and asserts them (redock RMSD, docking
scores, interaction counts, molecular properties, table generation, input consistency).
All checks pass on the current data.

## 8. Inputs and outputs

**Key inputs:** `data/structures/receptor/*` (PDB 3QP5), `data/structures/ligands/*`
(octylbenzene, HLC), `data/reference/*` (C6/C8/C10-HSL), `docking/configurations/*`.

**Key outputs:** `docking/output/*.pdbqt` (poses), `docking/logs/*.log` (Vina logs),
`results/tables/*.csv` (comparison, RMSD, convergence, H-bond geometry),
`results/supplementary/plip_*/` (PLIP reports), `results/supplementary/*.txt`
(validation/convergence summaries).

## 9. Limitations

- Computational-only: no molecular dynamics, free-energy rescoring, or experimental data.
- Rigid, monomeric receptor in an antagonist-bound conformation (PDB 3QP5); induced fit
  and the agonist-bound state are not modelled.
- A single empirical scoring function is used; scores are biased toward larger, more
  hydrophobic ligands, and DS/HA inherits that bias.
- The five-ligand panel is small and congeneric; score–size trends are exploratory only.
- Octylbenzene is highly lipophilic with no polar functionality, so any apparent affinity
  may reflect non-specific hydrophobic partitioning.

**Conclusion (unchanged):** the data support predicted *accommodation* of octylbenzene in
the CviR pocket via non-specific hydrophobic interactions; they do **not** establish
binding affinity or QS agonism/antagonism.

## 10. Data availability & citation

See `docs/DATA_AVAILABILITY.md` and `CITATION.cff`. Source structures: RCSB PDB 3QP5;
PubChem CIDs 16607 (octylbenzene), 10058590 (C6-HSL), 6914579 (C8-HSL), 10131281 (C10-HSL).

Released under the MIT License (see `LICENSE`).
