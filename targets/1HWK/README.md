# 1HWK Target Notes

This target directory contains a refactored docking setup for PDB `1HWK`, the catalytic portion of human HMG-CoA reductase co-crystallized with atorvastatin.

Canonical target-local inputs:

- `inputs/receptor/1HWK.pdb`: original downloaded structure
- `inputs/receptor/1HWK_AB_protein_only.pdb`: docking-focused receptor fragment extracted from chains A and B
- `inputs/receptor/1HWK_AB_protein_only.pdbqt`: receptor prepared for AutoDock Vina
- `inputs/receptor/1HWK_AB_protein_only_prolif.pdb`: receptor fragment prepared for ProLIF
- `inputs/ligands/atorvastatin_B1.pdb`: crystallographic reference ligand extracted from chain B
- `inputs/ligands/atorvastatin_B1.pdbqt`: ligand prepared for AutoDock Vina
- `inputs/ligands/atorvastatin_B1_prolif.sdf`: reference ligand prepared for ProLIF

Target-local preparation bundle:

- `inputs/receptor/viz/prepare_target_protein_for_docking.cxc`
- `inputs/receptor/viz/draw_protein_for_docking.cxc`
- `inputs/receptor/viz/prepare_ligand_protein_for_docking.cxc`
- `scripts/prepare_receptor.sh`
- `scripts/prepare_ligand.sh`
- `scripts/prepare_structure_inputs.sh`
- `scripts/prepare_prolif_inputs.sh`
- `scripts/analyze_reference_ligand_prolif.sh`

Generated preparation outputs are saved inside this target directory:

- prepared receptor and ligand files overwrite the canonical paths under `inputs/`
- docking-focused figure is written to `artifacts/structure_preparation/figures/1HWK_AB_protein_only_focus.png`
- logs from the preparation bundle are written to `artifacts/structure_preparation/logs/`

Current scope:

- redocking and batch docking are enabled
- ProLIF preparation for the receptor fragment and the crystallographic atorvastatin reference ligand is enabled
