from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rdkit import Chem


@dataclass(frozen=True)
class GridBox:
    center_x: float
    center_y: float
    center_z: float
    size_x: float
    size_y: float
    size_z: float

    def to_vina_config(self, exhaustiveness: int, num_modes: int, cpu: int, energy_range: int = 3, receptor_pdbqt: Path | None = None) -> str:
        lines = []
        if receptor_pdbqt is not None:
            lines.append(f"receptor = {receptor_pdbqt}")
        lines.extend(
            [
                f"center_x = {self.center_x:.6f}",
                f"center_y = {self.center_y:.6f}",
                f"center_z = {self.center_z:.6f}",
                f"size_x = {self.size_x:.3f}",
                f"size_y = {self.size_y:.3f}",
                f"size_z = {self.size_z:.3f}",
                f"exhaustiveness = {int(exhaustiveness)}",
                f"num_modes = {int(num_modes)}",
                f"energy_range = {int(energy_range)}",
                f"cpu = {int(cpu)}",
            ]
        )
        return "\n".join(lines) + "\n"


def _coords_from_pdb(ligand_pdb: Path) -> tuple[np.ndarray, Chem.Mol]:
    # removeHs=True: strip any explicit Hs from PDB and suppress implicit Hs.
    # Crystal-structure PDBs have no Hs; without this flag RDKit attaches implicit H
    # positions to the conformer, shifting the all_atoms centroid vs heavy_atoms.
    mol = Chem.MolFromPDBFile(str(ligand_pdb), removeHs=True)
    if mol is None:
        raise ValueError(f"Cannot load ligand PDB: {ligand_pdb}")
    conf = mol.GetConformer()
    coords = np.array([[*conf.GetAtomPosition(i)] for i in range(mol.GetNumAtoms())], dtype=float)
    return coords, mol


def compute_gridboxes_from_ligand(
    ligand_pdb: Path,
    centers: list[str],
    fixed_size_xyz: tuple[float, float, float] | None,
    padding_angstrom: float = 10.0,
) -> dict[str, GridBox]:
    coords, mol = _coords_from_pdb(ligand_pdb)

    min_coords = coords.min(axis=0)
    max_coords = coords.max(axis=0)
    bbox_center = (min_coords + max_coords) / 2.0
    bbox_size = max_coords - min_coords

    if fixed_size_xyz is not None:
        size_x, size_y, size_z = fixed_size_xyz
    else:
        size_x, size_y, size_z = (bbox_size + float(padding_angstrom)).tolist()

    centers_map: dict[str, np.ndarray | None] = {
        "all_atoms": coords.mean(axis=0),
        "bbox": bbox_center,
    }

    heavy_idx = [idx for idx, atom in enumerate(mol.GetAtoms()) if atom.GetAtomicNum() > 1]
    oxygen_idx = [idx for idx, atom in enumerate(mol.GetAtoms()) if atom.GetAtomicNum() == 8]
    nitrogen_idx = [idx for idx, atom in enumerate(mol.GetAtoms()) if atom.GetAtomicNum() == 7]
    no_idx = [idx for idx, atom in enumerate(mol.GetAtoms()) if atom.GetAtomicNum() in (7, 8)]

    centers_map["heavy_atoms"] = coords[heavy_idx].mean(axis=0) if heavy_idx else None
    centers_map["oxygen"] = coords[oxygen_idx].mean(axis=0) if oxygen_idx else None
    centers_map["nitrogen"] = coords[nitrogen_idx].mean(axis=0) if nitrogen_idx else None
    centers_map["N_O"] = coords[no_idx].mean(axis=0) if no_idx else None

    output: dict[str, GridBox] = {}
    for name in centers:
        center = centers_map.get(name)
        if center is None:
            continue
        output[name] = GridBox(
            center_x=float(center[0]),
            center_y=float(center[1]),
            center_z=float(center[2]),
            size_x=float(size_x),
            size_y=float(size_y),
            size_z=float(size_z),
        )

    if not output:
        raise ValueError("No valid grid boxes were produced")
    return output
