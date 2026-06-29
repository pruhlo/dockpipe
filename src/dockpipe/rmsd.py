from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolAlign


@dataclass(frozen=True)
class PoseRmsdResult:
    pose_rank: int
    rmsd_angstrom: float | None
    reason: str | None
    affinity_kcal_mol: float | None = None


@dataclass(frozen=True)
class RedockingRmsdSummary:
    best_rmsd_angstrom: float | None
    best_pose_rank: int | None
    pose_results: list[PoseRmsdResult]
    reason: str | None
    available_pose_count: int
    evaluated_pose_count: int


def load_mol_any(path: Path, remove_hs: bool = False) -> Chem.Mol | None:
    suffix = path.suffix.lower()
    if suffix == ".pdb":
        return Chem.MolFromPDBFile(str(path), removeHs=remove_hs)
    if suffix in {".sdf", ".mol"}:
        supplier = Chem.SDMolSupplier(str(path), removeHs=remove_hs)
        for mol in supplier:
            if mol is not None:
                return mol
    return None


def load_sdf_poses(path: Path, remove_hs: bool = False) -> list[Chem.Mol]:
    supplier = Chem.SDMolSupplier(str(path), removeHs=remove_hs)
    return [mol for mol in supplier if mol is not None]


def write_sdf_pose(input_sdf: Path, output_sdf: Path, pose_rank: int = 1, remove_hs: bool = False) -> Path:
    if pose_rank < 1:
        raise ValueError("pose_rank must be >= 1")

    poses = load_sdf_poses(input_sdf, remove_hs=remove_hs)
    if len(poses) < pose_rank:
        raise ValueError(f"SDF contains only {len(poses)} poses, cannot extract pose {pose_rank}: {input_sdf}")

    output_sdf.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(output_sdf))
    writer.write(poses[pose_rank - 1])
    writer.close()
    return output_sdf


def _to_heavy_atom_mol(mol: Chem.Mol | None) -> Chem.Mol | None:
    if mol is None:
        return None
    return Chem.RemoveHs(mol)


def heavy_atom_rmsd(docked: Chem.Mol | None, reference: Chem.Mol | None) -> PoseRmsdResult:
    if docked is None or reference is None:
        return PoseRmsdResult(pose_rank=0, rmsd_angstrom=None, reason="RDKit failed to read one or both ligands")

    docked_heavy = _to_heavy_atom_mol(docked)
    reference_heavy = _to_heavy_atom_mol(reference)
    if docked_heavy is None or reference_heavy is None:
        return PoseRmsdResult(pose_rank=0, rmsd_angstrom=None, reason="Failed to build heavy-atom ligand representations")
    if docked_heavy.GetNumAtoms() != reference_heavy.GetNumAtoms():
        return PoseRmsdResult(
            pose_rank=0,
            rmsd_angstrom=None,
            reason="Heavy-atom count mismatch between docked and reference ligands",
        )

    try:
        rmsd = float(rdMolAlign.GetBestRMS(docked_heavy, reference_heavy))
    except Exception as exc:
        return PoseRmsdResult(pose_rank=0, rmsd_angstrom=None, reason=f"GetBestRMS failed: {exc}")
    return PoseRmsdResult(pose_rank=0, rmsd_angstrom=rmsd, reason=None)


def evaluate_redocking_poses(
    docked_sdf: Path,
    reference_path: Path,
    *,
    top_n_poses: int | None = 1,
    pose_affinities_kcal_mol: list[float] | None = None,
) -> RedockingRmsdSummary:
    reference = load_mol_any(reference_path, remove_hs=False)
    if reference is None:
        return RedockingRmsdSummary(
            best_rmsd_angstrom=None,
            best_pose_rank=None,
            pose_results=[],
            reason=f"RDKit failed to read reference ligand: {reference_path}",
            available_pose_count=0,
            evaluated_pose_count=0,
        )

    poses = load_sdf_poses(docked_sdf, remove_hs=False)
    available_pose_count = len(poses)
    if not poses:
        return RedockingRmsdSummary(
            best_rmsd_angstrom=None,
            best_pose_rank=None,
            pose_results=[],
            reason=f"No docked poses found in {docked_sdf}",
            available_pose_count=0,
            evaluated_pose_count=0,
        )

    if top_n_poses is None:
        pose_limit = available_pose_count
    else:
        if top_n_poses < 1:
            raise ValueError("top_n_poses must be >= 1 or None")
        pose_limit = min(int(top_n_poses), available_pose_count)

    pose_results: list[PoseRmsdResult] = []
    for index, pose in enumerate(poses[:pose_limit], start=1):
        result = heavy_atom_rmsd(pose, reference)
        affinity = None
        if pose_affinities_kcal_mol is not None and index <= len(pose_affinities_kcal_mol):
            affinity = pose_affinities_kcal_mol[index - 1]
        pose_results.append(
            PoseRmsdResult(
                pose_rank=index,
                rmsd_angstrom=result.rmsd_angstrom,
                reason=result.reason,
                affinity_kcal_mol=affinity,
            )
        )

    valid_results = [result for result in pose_results if result.rmsd_angstrom is not None]
    if not valid_results:
        return RedockingRmsdSummary(
            best_rmsd_angstrom=None,
            best_pose_rank=None,
            pose_results=pose_results,
            reason="Heavy-atom RMSD could not be computed for any evaluated pose",
            available_pose_count=available_pose_count,
            evaluated_pose_count=pose_limit,
        )

    best_result = min(valid_results, key=lambda result: float(result.rmsd_angstrom))
    return RedockingRmsdSummary(
        best_rmsd_angstrom=best_result.rmsd_angstrom,
        best_pose_rank=best_result.pose_rank,
        pose_results=pose_results,
        reason=None,
        available_pose_count=available_pose_count,
        evaluated_pose_count=pose_limit,
    )
