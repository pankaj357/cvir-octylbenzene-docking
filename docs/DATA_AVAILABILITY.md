# Data Availability

All data required to reproduce the reported results are contained within this
repository. No proprietary or access-restricted data are used.

## External sources

| Data | Source | Location in repo |
|---|---|---|
| CviR crystal structure (3QP5, 3.25 Å) | RCSB Protein Data Bank | `data/structures/receptor/3qp5.pdb`, `3qp5_chainA.pdb` |
| Octylbenzene (CID 16607) | PubChem | `data/structures/ligands/octylbenzene.sdf` |
| C6-HSL (CID 10058590) | PubChem | `data/reference/c6hsl.sdf` |
| C8-HSL (CID 6914579) | PubChem | `data/reference/c8hsl.sdf` |
| C10-HSL (CID 10131281) | PubChem | `data/reference/c10hsl.sdf` |
| Chlorolactone (HLC) coordinates | 3QP5 chain A | `data/structures/ligands/hlc_chainA.pdb` |

## Generated data (included)

- Prepared receptor and ligand PDBQT files (`data/…`).
- AutoDock Vina configurations (`docking/configurations/`).
- Raw docking poses (`docking/output/`) and logs (`docking/logs/`).
- Receptor–ligand complexes (`results/structures/`).
- PLIP interaction reports (`results/supplementary/plip_*/`).
- Docking-validation and convergence summaries (`results/supplementary/`).
- Master comparison table (`results/tables/master_comparison.csv`).
- Publication figures (`figures/Figure_1…4/`).

## Reuse

The data and code are released under the MIT License (see `LICENSE`). If you use this
work, please cite the repository (`CITATION.cff`) and the underlying tools (AutoDock
Vina, PLIP, RDKit, Open Babel, PyMOL).
