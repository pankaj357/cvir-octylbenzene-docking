# Reproducibility

Exact commands, software versions, inputs and expected outputs. Run analysis from the
repository root (`LuxR_Octylbenzene/`). Scripts resolve all paths relative to the
repository root (no absolute local paths).

## 1. Environment

```bash
conda env create -f environment.yml
conda activate luxr_revision
```

> **Vina version.** All reported docking used **AutoDock Vina 1.1.2**. If the conda
> `vina` package installs 1.2.x, use the official 1.1.2 binary for strict reproduction
> (top-pose scores are identical across 1.1.2/1.2.7, but 1.1.2 was used throughout).

## 2. Inputs

| File | Source |
|---|---|
| `data/structures/receptor/3qp5.pdb` | RCSB PDB 3QP5 |
| `data/structures/ligands/octylbenzene.sdf` | PubChem CID 16607 |
| `data/structures/ligands/hlc_chainA.pdb` | 3QP5 chain A (HLC) |
| `data/reference/c6hsl.sdf` | PubChem CID 10058590 |
| `data/reference/c8hsl.sdf` | PubChem CID 6914579 |
| `data/reference/c10hsl.sdf` | PubChem CID 10131281 |

## 3. Receptor/ligand preparation

```bash
obabel data/structures/receptor/3qp5_chainA.pdb -O data/structures/receptor/luxr_receptor.pdbqt -p 7.4 --partialcharge gasteiger -xr
for lig in octylbenzene; do
  obabel data/structures/ligands/${lig}.sdf -O data/structures/ligands/${lig}.pdbqt -p 7.4 --partialcharge gasteiger
done
for lig in c6hsl c8hsl c10hsl; do
  obabel data/reference/${lig}.sdf -O data/reference/${lig}.pdbqt -p 7.4 --partialcharge gasteiger
done
obabel data/structures/ligands/hlc_chainA.pdb -O data/structures/ligands/hlc_control.pdbqt -p 7.4 --partialcharge gasteiger
```

## 4. Docking (from repo root)

```bash
for c in config_octylbenzene config_hlc config_c6hsl config_c8hsl config_c10hsl \
         config_octyl_seed12345 config_octyl_seed67890 config_octyl_seed11111; do
  /path/to/vina --config docking/configurations/${c}.txt
done
```

Expected top-pose scores (kcal/mol): octylbenzene −7.3; HLC −8.0; C6-HSL −6.6;
C8-HSL −7.1; C10-HSL −7.3. Octylbenzene seed scores −7.2/−7.3/−7.3.

## 5. Analysis scripts

```bash
python3 analysis/validation/rmsd_validation.py        # -> results/supplementary/rmsd_validation.txt + results/tables/rmsd_validation.csv
python3 analysis/convergence/convergence_analysis.py  # -> results/supplementary/convergence_analysis.txt + results/tables/docking_convergence.csv
python3 analysis/interactions/extract_hbond_geometry.py # -> results/tables/hydrogen_bond_geometry.csv
python3 analysis/comparative/build_comparison_table.py  # -> results/tables/master_comparison.{csv,md}
python3 analysis/run_all_checks.py                    # -> runs all of the above + asserts key results (29 checks)
```

Expected: redock HLC **receptor-frame, symmetry-aware RMSD 1.198 Å** (20 heavy atoms,
computed WITHOUT independent ligand superposition — both ligands share the 3QP5 chain A
receptor frame); octylbenzene↔HLC heavy-atom centroid distance **2.45 Å**; octylbenzene
top-pose score mean **−7.28 ± 0.04** kcal/mol; receptor-frame top-pose RMSD vs main
0.062/1.102/1.544 Å. Functional classes: C6-HSL full agonist; C8-HSL partial
agonist/partial antagonist; C10-HSL weak agonist/antagonist; HLC pure antagonist.

## 6. Interaction analysis (PLIP)

```bash
# complexes are provided in results/structures/ ; to regenerate a report:
plip -f results/structures/complex_<lig>.pdb -t -x -o results/supplementary/plip_<lig> --name report_<lig>
```

Expected: octylbenzene **0 H-bonds**, 13 hydrophobic contacts, π-stack Trp111. The AHLs
and HLC each make 3–4 polar contacts, but their geometry is **not uniformly strong**
(see `results/tables/hydrogen_bond_geometry.csv`): **Ser155** is the only consistently
favourable H-bond; **Tyr80** is moderate for C6-, C8- and C10-HSL and weak/marginal for
HLC; **Asp97** is variable. These residues should not be interpreted as a uniformly
strong or conserved network.

## 7. Figures

```bash
pymol -c analysis/figures/generate_binding_pocket_figure.py            # Figure 1
pymol -c analysis/figures/generate_ligand_superposition_figure.py      # Figure 2
python3 analysis/figures/generate_interaction_schematic_figure.py      # Figure 3
python3 analysis/figures/generate_comparative_analysis_figure.py       # Figure 4 (reads the master table)

# NOTE: figures are written to figures/Figure_N/ and are intentionally EXCLUDED from the
# GitHub repository (see .gitignore). Regenerate them locally with the commands above.
```

## 8. Manuscript

```bash
cd manuscript
pandoc manuscript.md -o manuscript.docx --resource-path=. --standalone --dpi=300
```

## 9. Honest reproducibility notes

- **No MD simulations, MM/GBSA, or experimental data are included or claimed.** These
  are identified as future work in the manuscript.
- Reference-ligand docking was standardised to **Vina 1.1.2**; the PLIP interaction
  counts in the manuscript reflect the 1.1.2 poses (C6/C8/C10-HSL hydrophobic contact
  counts are 6/9/12 respectively).
- All raw data and outputs are present in the repository; nothing required to
  regenerate the manuscript was removed.
