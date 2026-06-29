from __future__ import annotations

import shutil
from dataclasses import dataclass
from pathlib import Path

from .io import require_file, run_command


@dataclass(frozen=True)
class ExternalTools:
    vina: Path
    mk_prepare_ligand: str
    mk_export: str


def discover_external_tools(vina_bin: Path | None = None) -> ExternalTools:
    package_root = Path(__file__).resolve().parents[2]
    vina_candidates = []
    if vina_bin is not None:
        vina_candidates.append(vina_bin)
    cwd_candidate = Path.cwd() / "vina_1.2.7" / "vina"
    refactor_candidate = package_root / "vina_1.2.7" / "vina"
    vina_candidates.extend([cwd_candidate, refactor_candidate])

    resolved_vina = None
    for candidate in vina_candidates:
        candidate = candidate.resolve() if candidate.exists() else candidate
        if candidate.exists():
            resolved_vina = candidate
            break
    if resolved_vina is None:
        vina_from_path = shutil.which("vina")
        if vina_from_path:
            resolved_vina = Path(vina_from_path)
    if resolved_vina is None:
        raise FileNotFoundError("AutoDock Vina binary was not found")

    mk_prepare = shutil.which("mk_prepare_ligand.py")
    mk_export = shutil.which("mk_export.py")
    if not mk_prepare:
        raise FileNotFoundError("Meeko executable mk_prepare_ligand.py was not found")
    if not mk_export:
        raise FileNotFoundError("Meeko executable mk_export.py was not found")
    return ExternalTools(vina=resolved_vina, mk_prepare_ligand=mk_prepare, mk_export=mk_export)


def prepare_ligand_pdbqt(mk_prepare_ligand: str, input_sdf: Path, output_pdbqt: Path, log_path: Path) -> None:
    require_file(input_sdf, "ligand SDF")
    completed = run_command(
        [mk_prepare_ligand, "-i", str(input_sdf), "-o", str(output_pdbqt)],
        log_path=log_path,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"mk_prepare_ligand.py failed for {input_sdf}. "
            f"See log: {log_path}"
        )
    require_file(output_pdbqt, "prepared ligand PDBQT")


def export_pdbqt_to_sdf(mk_export: str, input_pdbqt: Path, output_sdf: Path, log_path: Path) -> None:
    require_file(input_pdbqt, "docked PDBQT")
    completed = run_command(
        [mk_export, str(input_pdbqt), "-s", str(output_sdf)],
        log_path=log_path,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"mk_export.py failed for {input_pdbqt}. "
            f"See log: {log_path}"
        )
    require_file(output_sdf, "exported SDF")
