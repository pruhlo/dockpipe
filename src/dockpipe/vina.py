from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from .io import ensure_dir, require_file, run_command


@dataclass(frozen=True)
class VinaResult:
    out_pdbqt: Path
    log_file: Path
    best_affinity_kcal_mol: float | None
    best_line: str | None
    pose_affinities_kcal_mol: list[float]
    return_code: int


def parse_vina_best_affinity(log_path: Path) -> tuple[float | None, str | None]:
    if not log_path.exists():
        return None, None
    for line in log_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        match = re.match(r"^\s*1\s+(-?\d+(?:\.\d+)?)\s+", line)
        if match:
            return float(match.group(1)), line.strip()
    return None, None


def parse_vina_pose_affinities(pdbqt_path: Path) -> list[float]:
    if not pdbqt_path.exists():
        return []
    affinities: list[float] = []
    pattern = re.compile(r"^REMARK VINA RESULT:\s+(-?\d+(?:\.\d+)?)\s+")
    for line in pdbqt_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        match = pattern.match(line)
        if match:
            affinities.append(float(match.group(1)))
    return affinities


def dock_one(
    vina_bin: Path,
    receptor_pdbqt: Path,
    ligand_pdbqt: Path,
    config_txt: Path,
    out_pdbqt: Path,
    log_file: Path,
    exhaustiveness: int,
    num_modes: int,
    cpu: int,
    energy_range: int = 3,
    seed: int | None = None,
) -> VinaResult:
    require_file(vina_bin, "vina binary")
    require_file(receptor_pdbqt, "receptor PDBQT")
    require_file(ligand_pdbqt, "ligand PDBQT")
    require_file(config_txt, "Vina gridbox configuration")
    ensure_dir(out_pdbqt.parent)
    ensure_dir(log_file.parent)

    cmd = [
        str(vina_bin),
        "--receptor",
        str(receptor_pdbqt),
        "--ligand",
        str(ligand_pdbqt),
        "--config",
        str(config_txt),
        "--out",
        str(out_pdbqt),
        "--exhaustiveness",
        str(int(exhaustiveness)),
        "--num_modes",
        str(int(num_modes)),
        "--energy_range",
        str(int(energy_range)),
        "--cpu",
        str(int(cpu)),
    ]
    if seed is not None:
        cmd.extend(["--seed", str(int(seed))])
    completed = run_command(cmd, log_path=log_file)
    affinity, best_line = parse_vina_best_affinity(log_file)
    pose_affinities = parse_vina_pose_affinities(out_pdbqt)
    return VinaResult(
        out_pdbqt=out_pdbqt,
        log_file=log_file,
        best_affinity_kcal_mol=affinity,
        best_line=best_line,
        pose_affinities_kcal_mol=pose_affinities,
        return_code=completed.returncode,
    )
