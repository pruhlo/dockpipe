from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml


@dataclass(frozen=True)
class TargetConfig:
    config_path: Path
    root_dir: Path
    target_id: str
    description: str
    receptor_original_pdb: Path
    receptor_prepared_pdb: Path
    receptor_prepared_pdbqt: Path
    receptor_prolif_pdb: Path | None
    reference_ligand_pdb: Path
    reference_ligand_smiles: str | None
    prolif_ligand_smiles: str | None
    default_compounds_csv: Path
    gridbox_centers: list[str]
    gridbox_fixed_size_xyz: tuple[float, float, float] | None
    gridbox_padding_angstrom: float
    vina_exhaustiveness: int
    vina_num_modes: int
    vina_cpu: int
    vina_energy_range: int
    prepare_keep_chains: list[str]
    prepare_keep_het_resnames: list[str]
    prepare_keep_waters: bool
    prepare_altloc: str
    validate_redocking_enabled: bool

    def resolve(self, relative_path: str | Path) -> Path:
        path = relative_path if isinstance(relative_path, Path) else Path(relative_path)
        return path if path.is_absolute() else self.root_dir / path

    @property
    def artifacts_dir(self) -> Path:
        return self.root_dir / "artifacts"

    def step_dir(self, step_name: str) -> Path:
        return self.artifacts_dir / step_name

    @property
    def has_prolif(self) -> bool:
        return self.receptor_prolif_pdb is not None


def _load_yaml(path: Path) -> dict[str, Any]:
    payload = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"YAML root must be a mapping: {path}")
    return payload


def _resolve(root_dir: Path, value: str | Path) -> Path:
    path = value if isinstance(value, Path) else Path(value)
    return path if path.is_absolute() else root_dir / path


def _resolve_optional(root_dir: Path, value: str | Path | None) -> Path | None:
    if value in (None, ""):
        return None
    return _resolve(root_dir, value)


def load_target_config(path: Path) -> TargetConfig:
    config_path = path.resolve()
    root_dir = config_path.parent
    raw = _load_yaml(config_path)
    files = raw["files"]
    gridbox = raw.get("gridbox", {}) or {}
    vina = raw.get("vina", {}) or {}
    prepare = raw.get("prepare", {}) or {}

    fixed = gridbox.get("fixed_size_xyz")
    fixed_size = None
    if fixed is not None:
        if not isinstance(fixed, (list, tuple)) or len(fixed) != 3:
            raise ValueError("gridbox.fixed_size_xyz must contain three numeric values or null")
        fixed_size = (float(fixed[0]), float(fixed[1]), float(fixed[2]))

    return TargetConfig(
        config_path=config_path,
        root_dir=root_dir,
        target_id=str(raw["target_id"]),
        description=str(raw.get("description", "")).strip(),
        receptor_original_pdb=_resolve(root_dir, files["receptor_original_pdb"]),
        receptor_prepared_pdb=_resolve(root_dir, files["receptor_prepared_pdb"]),
        receptor_prepared_pdbqt=_resolve(root_dir, files["receptor_prepared_pdbqt"]),
        receptor_prolif_pdb=_resolve_optional(root_dir, files.get("receptor_prolif_pdb")),
        reference_ligand_pdb=_resolve(root_dir, files["reference_ligand_pdb"]),
        reference_ligand_smiles=(str(files["reference_ligand_smiles"]).strip() if files.get("reference_ligand_smiles") not in (None, "") else None),
        prolif_ligand_smiles=(
            str(files.get("prolif_ligand_smiles")).strip()
            if files.get("prolif_ligand_smiles") not in (None, "")
            else (
                str(files["reference_ligand_smiles"]).strip()
                if files.get("reference_ligand_smiles") not in (None, "")
                else None
            )
        ),
        default_compounds_csv=_resolve(root_dir, files["default_compounds_csv"]),
        gridbox_centers=list(gridbox.get("centers", ["all_atoms"])),
        gridbox_fixed_size_xyz=fixed_size,
        gridbox_padding_angstrom=float(gridbox.get("padding_angstrom", 10.0)),
        vina_exhaustiveness=int(vina.get("exhaustiveness", 8)),
        vina_num_modes=int(vina.get("num_modes", 20)),
        vina_cpu=int(vina.get("cpu", 4)),
        vina_energy_range=int(vina.get("energy_range", 3)),
        prepare_keep_chains=[str(value) for value in prepare.get("keep_chains", [])],
        prepare_keep_het_resnames=[str(value).upper() for value in prepare.get("keep_het_resnames", [])],
        prepare_keep_waters=bool(prepare.get("keep_waters", False)),
        prepare_altloc=str(prepare.get("altloc", "A"))[:1] or "A",
        validate_redocking_enabled=bool(raw.get("validate_redocking", True)),
    )
