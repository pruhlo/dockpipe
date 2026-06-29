from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

from .external import discover_external_tools, export_pdbqt_to_sdf, prepare_ligand_pdbqt
from .gridbox import compute_gridboxes_from_ligand
from .ids import safe_name, smiles_to_id
from .io import ensure_dir, read_smiles_csv, require_file, write_json, write_text
from .ligands import (
    normalize_smiles_for_docking,
    pdb_to_sdf,
    pdb_to_sdf_with_template,
    sdf_to_sdf,
    sdf_to_2d_template_sdf,
    sdf_to_sdf_with_template,
    smiles_to_3d_sdf,
)
from .prepare import add_hydrogens_rdkit, clean_pdb_text, clean_pdbqt_altlocs, has_explicit_hydrogens, summarize_protein_pdb
from .prolif_tools import compute_prolif
from .rmsd import evaluate_redocking_poses, write_sdf_pose
from .target import TargetConfig
from .vina import dock_one

LOGGER = logging.getLogger(__name__)


def prepare_and_check_receptor(target: TargetConfig, force_regenerate: bool = False) -> dict[str, object]:
    if target.receptor_prolif_pdb is None:
        raise ValueError(f"Target {target.target_id} does not define receptor_prolif_pdb; ProLIF preparation is disabled")

    step_dir = ensure_dir(target.step_dir("prepare_and_check_receptor"))
    cleaned_pdb = step_dir / "receptor.cleaned_for_prolif.pdb"
    report_path = step_dir / "prepare_report.json"

    source_pdb = require_file(target.receptor_prepared_pdb, "prepared receptor PDB")
    pdbqt_path = require_file(target.receptor_prepared_pdbqt, "prepared receptor PDBQT")
    altloc_fixes = clean_pdbqt_altlocs(pdbqt_path, altloc_keep=target.prepare_altloc or "A")
    if altloc_fixes:
        logging.info("Cleaned %d alternate-location lines from %s", altloc_fixes, pdbqt_path)
    raw_text = source_pdb.read_text(encoding="utf-8", errors="ignore")
    cleaned_text = clean_pdb_text(
        raw_text,
        keep_chains=target.prepare_keep_chains,
        keep_het_resnames=target.prepare_keep_het_resnames,
        keep_waters=target.prepare_keep_waters,
        altloc_keep=target.prepare_altloc,
    )
    write_text(cleaned_pdb, cleaned_text)

    if force_regenerate or not target.receptor_prolif_pdb.exists():
        ok, message = add_hydrogens_rdkit(cleaned_pdb, target.receptor_prolif_pdb)
        if not ok:
            raise RuntimeError(message)

    receptor_summary = summarize_protein_pdb(require_file(target.receptor_prolif_pdb, "ProLIF receptor PDB"))
    report = {
        "target_id": target.target_id,
        "source_pdb": str(source_pdb),
        "cleaned_pdb": str(cleaned_pdb),
        "receptor_pdbqt": str(target.receptor_prepared_pdbqt),
        "prolif_pdb": str(target.receptor_prolif_pdb),
        "prolif_has_explicit_hydrogens": has_explicit_hydrogens(target.receptor_prolif_pdb),
        "summary": receptor_summary,
    }
    write_json(report_path, report)
    return report


def reference_ligand_prolif_sdf_path(target: TargetConfig) -> Path:
    return target.reference_ligand_pdb.with_name(f"{target.reference_ligand_pdb.stem}_prolif.sdf")


def reference_ligand_prolif_display_sdf_path(target: TargetConfig) -> Path:
    return target.reference_ligand_pdb.with_name(f"{target.reference_ligand_pdb.stem}_prolif_display.sdf")


def prepare_reference_ligand_for_prolif(target: TargetConfig) -> dict[str, object]:
    step_dir = ensure_dir(target.step_dir("reference_ligand_prolif"))
    ligand_pdb = require_file(target.reference_ligand_pdb, "reference ligand PDB")
    output_sdf = reference_ligand_prolif_sdf_path(target)
    prepared_sdf = pdb_to_sdf(ligand_pdb, output_sdf, name=f"{target.target_id}_reference_ligand")

    display_sdf: Path | None = None
    display_preparation_mode = "same_as_analysis"
    if target.prolif_ligand_smiles:
        display_sdf = reference_ligand_prolif_display_sdf_path(target)
        sdf_to_2d_template_sdf(
            prepared_sdf,
            display_sdf,
            target.prolif_ligand_smiles,
            name=f"{target.target_id}_reference_ligand",
        )
        display_preparation_mode = "analysis_sdf_plus_smiles_template"

    report = {
        "status": "ok",
        "target_id": target.target_id,
        "reference_ligand_pdb": str(ligand_pdb),
        "reference_ligand_prolif_sdf": str(prepared_sdf),
        "preparation_mode": "pdb_only",
        "reference_ligand_prolif_display_sdf": str(display_sdf) if display_sdf is not None else None,
        "display_preparation_mode": display_preparation_mode,
    }
    write_json(step_dir / "prepare_reference_ligand_report.json", report)
    return report


def analyze_reference_ligand_prolif(target: TargetConfig) -> dict[str, object]:
    if target.receptor_prolif_pdb is None:
        raise ValueError(f"Target {target.target_id} does not define receptor_prolif_pdb; ProLIF analysis is disabled")

    step_dir = ensure_dir(target.step_dir("reference_ligand_prolif"))
    receptor_pdb = require_file(target.receptor_prolif_pdb, "ProLIF receptor PDB")
    ligand_sdf = require_file(reference_ligand_prolif_sdf_path(target), "reference ligand ProLIF SDF")
    display_sdf = reference_ligand_prolif_display_sdf_path(target)
    network_ligand_sdf = display_sdf if display_sdf.exists() else ligand_sdf

    out_prefix = step_dir / "interaction_networks" / "reference_ligand"
    prolif = compute_prolif(receptor_pdb, ligand_sdf, out_prefix=out_prefix, network_ligand_sdf=network_ligand_sdf)
    interaction_table = step_dir / "tables" / "reference_ligand.csv"
    interaction_table_long = step_dir / "tables" / "reference_ligand_long.csv"
    ensure_dir(interaction_table.parent)
    prolif.dataframe.to_csv(interaction_table)
    prolif.interaction_records.to_csv(interaction_table_long, index=False)

    report = {
        "status": "ok",
        "target_id": target.target_id,
        "receptor_prolif_pdb": str(receptor_pdb),
        "reference_ligand_prolif_sdf": str(ligand_sdf),
        "reference_ligand_network_sdf": str(network_ligand_sdf),
        "interaction_table_csv": str(interaction_table),
        "interaction_table_long_csv": str(interaction_table_long),
        "interaction_network_html": str(prolif.network_path) if prolif.network_path is not None else None,
        "interaction_count": len(prolif.interactions),
        "interaction_record_count": int(len(prolif.interaction_records)),
        "interactions": prolif.interactions,
    }
    write_json(step_dir / "reference_ligand_prolif_report.json", report)
    return report


def gridbox(target: TargetConfig) -> dict[str, object]:
    step_dir = ensure_dir(target.step_dir("gridbox"))
    boxes = compute_gridboxes_from_ligand(
        target.reference_ligand_pdb,
        centers=target.gridbox_centers,
        fixed_size_xyz=target.gridbox_fixed_size_xyz,
        padding_angstrom=target.gridbox_padding_angstrom,
    )

    records: list[dict[str, object]] = []
    for center_name, grid in boxes.items():
        config_path = step_dir / f"config_{center_name}.txt"
        write_text(
            config_path,
            grid.to_vina_config(
                exhaustiveness=target.vina_exhaustiveness,
                num_modes=target.vina_num_modes,
                cpu=target.vina_cpu,
                energy_range=target.vina_energy_range,
                receptor_pdbqt=target.receptor_prepared_pdbqt,
            ),
        )
        records.append(
            {
                "center_name": center_name,
                "config_path": str(config_path),
                "center_x": grid.center_x,
                "center_y": grid.center_y,
                "center_z": grid.center_z,
                "size_x": grid.size_x,
                "size_y": grid.size_y,
                "size_z": grid.size_z,
            }
        )

    report = {"target_id": target.target_id, "gridboxes": records}
    write_json(step_dir / "gridbox_summary.json", report)
    return report


def validate_redocking_inputs(target: TargetConfig, center_name: str) -> dict[str, object]:
    supported_centers = set(target.gridbox_centers)
    if center_name not in supported_centers:
        raise ValueError(
            f"Unsupported gridbox center '{center_name}'. "
            f"Supported values from target.yaml: {sorted(supported_centers)}"
        )

    config_path = target.step_dir("gridbox") / f"config_{center_name}.txt"
    require_file(target.receptor_prepared_pdbqt, "prepared receptor PDBQT")
    require_file(target.reference_ligand_pdb, "reference ligand PDB")
    require_file(config_path, "gridbox config")

    tools = discover_external_tools()
    return {
        "status": "ok",
        "target_id": target.target_id,
        "center_name": center_name,
        "gridbox_config": str(config_path),
        "receptor_pdbqt": str(target.receptor_prepared_pdbqt),
        "reference_ligand_pdb": str(target.reference_ligand_pdb),
        "vina_bin": str(tools.vina),
        "mk_prepare_ligand": tools.mk_prepare_ligand,
        "mk_export": tools.mk_export,
    }


def preflight_validate_target(
    target: TargetConfig,
    *,
    center_name: str = "all_atoms",
    smiles_csv: Path | None = None,
    require_gridbox: bool = False,
    require_compounds: bool = False,
    require_batch_outputs: bool = False,
) -> dict[str, object]:
    if center_name not in set(target.gridbox_centers):
        raise ValueError(
            f"Unsupported gridbox center '{center_name}'. "
            f"Supported values from target.yaml: {sorted(set(target.gridbox_centers))}"
        )

    tools = discover_external_tools()
    checks: list[dict[str, object]] = []

    def record(label: str, path: Path | str, exists: bool) -> None:
        checks.append({"label": label, "path": str(path), "exists": bool(exists)})

    record("target_yaml", target.config_path, target.config_path.exists())
    record("receptor_original_pdb", target.receptor_original_pdb, target.receptor_original_pdb.exists())
    record("receptor_prepared_pdb", target.receptor_prepared_pdb, target.receptor_prepared_pdb.exists())
    record("receptor_prepared_pdbqt", target.receptor_prepared_pdbqt, target.receptor_prepared_pdbqt.exists())
    if target.receptor_prolif_pdb is not None:
        record("receptor_prolif_pdb", target.receptor_prolif_pdb, target.receptor_prolif_pdb.exists())
    record("reference_ligand_pdb", target.reference_ligand_pdb, target.reference_ligand_pdb.exists())

    if require_gridbox:
        gridbox_config = target.step_dir("gridbox") / f"config_{center_name}.txt"
        require_file(gridbox_config, "gridbox config")
        record("gridbox_config", gridbox_config, True)

    compounds_path = smiles_csv or target.default_compounds_csv
    if require_compounds:
        require_file(compounds_path, "compound set CSV")
        compounds = read_smiles_csv(compounds_path)
        if not compounds:
            raise ValueError(f"No compounds found in {compounds_path}")
        record("compound_set_csv", compounds_path, True)
        checks.append({"label": "compound_count", "path": str(compounds_path), "exists": True, "count": len(compounds)})

    if require_batch_outputs:
        docking_summary = target.step_dir("batch_docking_pipeline") / f"docking_summary_{center_name}.csv"
        require_file(docking_summary, "batch docking summary")
        record("batch_docking_summary", docking_summary, True)

    return {
        "status": "ok",
        "target_id": target.target_id,
        "center_name": center_name,
        "checks": checks,
        "tools": {
            "vina_bin": str(tools.vina),
            "mk_prepare_ligand": tools.mk_prepare_ligand,
            "mk_export": tools.mk_export,
        },
        "requirements": {
            "require_gridbox": require_gridbox,
            "require_compounds": require_compounds,
            "require_batch_outputs": require_batch_outputs,
        },
    }


def save_preflight_report(target: TargetConfig, report: dict[str, object], label: str) -> Path:
    preflight_dir = ensure_dir(target.step_dir("preflight"))
    report_path = preflight_dir / f"preflight_{label}.json"
    write_json(report_path, report)
    return report_path


def validate_redocking(
    target: TargetConfig,
    center_name: str = "all_atoms",
    *,
    rmsd_threshold_angstrom: float = 2.0,
    top_n_poses: int = 1,
    vina_seed: int = 42,
) -> dict[str, object]:
    step_dir = ensure_dir(target.step_dir("validate_redocking"))
    if rmsd_threshold_angstrom <= 0:
        raise ValueError("rmsd_threshold_angstrom must be > 0")
    if top_n_poses < 1:
        raise ValueError("top_n_poses must be >= 1")

    preflight = validate_redocking_inputs(target, center_name)
    tools = discover_external_tools()
    config_path = Path(preflight["gridbox_config"])

    reference_sdf = pdb_to_sdf(target.reference_ligand_pdb, step_dir / "reference_ligand.sdf", name="reference_ligand")
    reference_pdbqt = step_dir / "reference_ligand.pdbqt"
    prepare_ligand_pdbqt(tools.mk_prepare_ligand, reference_sdf, reference_pdbqt, step_dir / "logs" / "prepare_reference_ligand.log")

    vina_result = dock_one(
        vina_bin=tools.vina,
        receptor_pdbqt=target.receptor_prepared_pdbqt,
        ligand_pdbqt=reference_pdbqt,
        config_txt=config_path,
        out_pdbqt=step_dir / f"redocked_{center_name}.pdbqt",
        log_file=step_dir / "logs" / f"vina_redocking_{center_name}.log",
        exhaustiveness=target.vina_exhaustiveness,
        num_modes=target.vina_num_modes,
        cpu=target.vina_cpu,
        energy_range=target.vina_energy_range,
        seed=vina_seed,
    )
    if vina_result.return_code != 0:
        raise RuntimeError(f"Vina redocking failed for {target.target_id} ({center_name})")

    docked_sdf = step_dir / f"redocked_{center_name}.sdf"
    export_pdbqt_to_sdf(tools.mk_export, vina_result.out_pdbqt, docked_sdf, step_dir / "logs" / f"export_redocked_{center_name}.log")
    redocked_pose1_sdf = write_sdf_pose(docked_sdf, step_dir / "redocked_pose1.sdf", pose_rank=1)
    rmsd_summary = evaluate_redocking_poses(
        docked_sdf,
        reference_sdf,
        top_n_poses=top_n_poses,
        pose_affinities_kcal_mol=vina_result.pose_affinities_kcal_mol,
    )
    passed = (
        rmsd_summary.best_rmsd_angstrom is not None
        and rmsd_summary.best_rmsd_angstrom <= float(rmsd_threshold_angstrom)
    )

    report = {
        "status": "ok",
        "target_id": target.target_id,
        "center_name": center_name,
        "validation_status": "passed" if passed else "failed",
        "passed": bool(passed),
        "rmsd_threshold_angstrom": float(rmsd_threshold_angstrom),
        "top_n_poses_requested": int(top_n_poses),
        "available_pose_count": int(rmsd_summary.available_pose_count),
        "evaluated_pose_count": int(rmsd_summary.evaluated_pose_count),
        "vina_seed": int(vina_seed),
        "gridbox_config": str(config_path),
        "reference_sdf": str(reference_sdf),
        "reference_pdbqt": str(reference_pdbqt),
        "redocked_pdbqt": str(vina_result.out_pdbqt),
        "redocked_sdf": str(docked_sdf),
        "redocked_pose1_sdf": str(redocked_pose1_sdf),
        "best_affinity_kcal_mol": vina_result.best_affinity_kcal_mol,
        "best_vina_line": vina_result.best_line,
        "rmsd_angstrom": rmsd_summary.best_rmsd_angstrom,
        "best_heavy_atom_rmsd_angstrom": rmsd_summary.best_rmsd_angstrom,
        "best_pose_rank": rmsd_summary.best_pose_rank,
        "rmsd_note": rmsd_summary.reason,
        "pose_rmsd_results": [
            {
                "pose_rank": result.pose_rank,
                "affinity_kcal_mol": result.affinity_kcal_mol,
                "heavy_atom_rmsd_angstrom": result.rmsd_angstrom,
                "note": result.reason,
            }
            for result in rmsd_summary.pose_results
        ],
        "preflight": preflight,
    }
    write_json(step_dir / f"redocking_report_{center_name}.json", report)
    return report


def select_best_gridbox(
    target: TargetConfig,
    rmsd_threshold_angstrom: float = 2.0,
    top_n_poses: int = 3,
    vina_seed: int = 42,
) -> dict[str, object]:
    """Try every configured gridbox center via redocking, return the one with lowest RMSD.

    If ``validate_redocking_enabled`` is False (native-lipid reference ligand),
    the first center is returned immediately without running Vina.

    Ranking:
      1. Centers that pass the RMSD threshold, sorted by RMSD ascending.
      2. Centers that fail the threshold, sorted by RMSD ascending.
      3. Centers where Vina errored (treated as RMSD = infinity).
    """
    step_dir = ensure_dir(target.step_dir("select_best_gridbox"))

    if not target.validate_redocking_enabled:
        default_center = target.gridbox_centers[0]
        report: dict[str, object] = {
            "status": "skipped",
            "target_id": target.target_id,
            "selected_center": default_center,
            "selected_rmsd_angstrom": None,
            "selected_passed": False,
            "reason": "validate_redocking disabled — reference ligand is not drug-like; defaulting to first center",
            "ranked_centers": [{"center_name": c, "rmsd_angstrom": None, "passed": False, "status": "skipped"} for c in target.gridbox_centers],
            "all_results": [],
        }
        write_json(step_dir / "select_best_gridbox_report.json", report)
        return report

    all_results: list[dict[str, object]] = []
    for center_name in target.gridbox_centers:
        LOGGER.info("select_best_gridbox: trying center '%s' for %s", center_name, target.target_id)
        try:
            result = validate_redocking(
                target,
                center_name=center_name,
                rmsd_threshold_angstrom=rmsd_threshold_angstrom,
                top_n_poses=top_n_poses,
                vina_seed=vina_seed,
            )
            all_results.append(result)
        except Exception as exc:
            LOGGER.warning("select_best_gridbox: center '%s' failed: %s", center_name, exc)
            all_results.append({
                "status": "error",
                "center_name": center_name,
                "error": str(exc),
                "best_heavy_atom_rmsd_angstrom": None,
                "passed": False,
            })

    def _sort_key(r: dict[str, object]) -> tuple[int, float]:
        rmsd = r.get("best_heavy_atom_rmsd_angstrom")
        passed = bool(r.get("passed", False))
        rmsd_val = float(rmsd) if rmsd is not None else 9999.0
        return (0 if passed else 1, rmsd_val)

    ranked = sorted(all_results, key=_sort_key)
    selected = ranked[0]

    report = {
        "status": "ok",
        "target_id": target.target_id,
        "selected_center": selected.get("center_name"),
        "selected_rmsd_angstrom": selected.get("best_heavy_atom_rmsd_angstrom"),
        "selected_passed": bool(selected.get("passed", False)),
        "rmsd_threshold_angstrom": float(rmsd_threshold_angstrom),
        "ranked_centers": [
            {
                "center_name": r.get("center_name"),
                "rmsd_angstrom": r.get("best_heavy_atom_rmsd_angstrom"),
                "passed": bool(r.get("passed", False)),
                "status": r.get("status", "ok"),
            }
            for r in ranked
        ],
        "all_results": all_results,
    }
    write_json(step_dir / "select_best_gridbox_report.json", report)
    return report


def batch_docking_pipeline(target: TargetConfig, smiles_csv: Path | None = None, center_name: str = "all_atoms") -> dict[str, object]:
    step_dir = ensure_dir(target.step_dir("batch_docking_pipeline"))
    tools = discover_external_tools()
    config_path = target.step_dir("gridbox") / f"config_{center_name}.txt"
    require_file(config_path, "gridbox config")

    # Strip alternate-location indicators from the receptor PDBQT before docking.
    # MGLTools/AutoDockTools sometimes leaves alt-loc characters (A/B/1/2) in
    # column 17 of the PDBQT, which causes AutoDock Vina to abort with a
    # "Coordinate is not valid" parsing error.
    pdbqt_path = require_file(target.receptor_prepared_pdbqt, "prepared receptor PDBQT")
    altloc_fixes = clean_pdbqt_altlocs(pdbqt_path, altloc_keep=target.prepare_altloc or "A")
    if altloc_fixes:
        logging.info("Cleaned %d alternate-location lines from receptor PDBQT before docking", altloc_fixes)

    compounds_csv = require_file(smiles_csv or target.default_compounds_csv, "compound set CSV")
    compounds = read_smiles_csv(compounds_csv)
    if not compounds:
        raise ValueError(f"No compounds found in {compounds_csv}")

    rows: list[dict[str, object]] = []
    for index, row in enumerate(compounds, start=1):
        ligand_name = safe_name(row["name"] or smiles_to_id(row["smiles"]))
        ligand_dir = ensure_dir(step_dir / "ligands" / ligand_name)
        try:
            normalized_smiles, fragments_stripped = normalize_smiles_for_docking(row["smiles"])
        except ValueError as exc:
            rows.append(
                {
                    "row_index": index,
                    "ligand_name": ligand_name,
                    "smiles": row["smiles"],
                    "normalized_smiles": None,
                    "fragments_stripped": False,
                    "status": "invalid_smiles",
                    "center_name": center_name,
                    "error": str(exc),
                }
            )
            continue

        try:
            ligand_sdf = smiles_to_3d_sdf(normalized_smiles, ligand_dir / "input.sdf", name=ligand_name).sdf_path
        except Exception as exc:
            rows.append(
                {
                    "row_index": index,
                    "ligand_name": ligand_name,
                    "smiles": row["smiles"],
                    "normalized_smiles": normalized_smiles,
                    "fragments_stripped": bool(fragments_stripped),
                    "status": "build_3d_failed",
                    "center_name": center_name,
                    "input_sdf": str(ligand_dir / "input.sdf"),
                    "error": str(exc),
                }
            )
            continue

        ligand_pdbqt = ligand_dir / "input.pdbqt"
        try:
            prepare_ligand_pdbqt(tools.mk_prepare_ligand, ligand_sdf, ligand_pdbqt, ligand_dir / "prepare_ligand.log")
        except RuntimeError as exc:
            rows.append(
                {
                    "row_index": index,
                    "ligand_name": ligand_name,
                    "smiles": row["smiles"],
                    "normalized_smiles": normalized_smiles,
                    "fragments_stripped": bool(fragments_stripped),
                    "status": "prepare_ligand_failed",
                    "center_name": center_name,
                    "prepare_ligand_log": str(ligand_dir / "prepare_ligand.log"),
                    "error": str(exc),
                }
            )
            continue

        vina_result = dock_one(
            vina_bin=tools.vina,
            receptor_pdbqt=target.receptor_prepared_pdbqt,
            ligand_pdbqt=ligand_pdbqt,
            config_txt=config_path,
            out_pdbqt=ligand_dir / f"docked_{center_name}.pdbqt",
            log_file=ligand_dir / f"vina_{center_name}.log",
            exhaustiveness=target.vina_exhaustiveness,
            num_modes=target.vina_num_modes,
            cpu=target.vina_cpu,
            energy_range=target.vina_energy_range,
        )
        if vina_result.return_code != 0:
            rows.append(
                {
                    "row_index": index,
                    "ligand_name": ligand_name,
                    "smiles": row["smiles"],
                    "normalized_smiles": normalized_smiles,
                    "fragments_stripped": bool(fragments_stripped),
                    "status": "vina_failed",
                    "center_name": center_name,
                }
            )
            continue

        pose_sdf = ligand_dir / f"docked_{center_name}.sdf"
        export_pdbqt_to_sdf(tools.mk_export, vina_result.out_pdbqt, pose_sdf, ligand_dir / f"export_{center_name}.log")
        rows.append(
            {
                "row_index": index,
                "ligand_name": ligand_name,
                "smiles": row["smiles"],
                "normalized_smiles": normalized_smiles,
                "fragments_stripped": bool(fragments_stripped),
                "center_name": center_name,
                "input_sdf": str(ligand_sdf),
                "input_pdbqt": str(ligand_pdbqt),
                "docked_pdbqt": str(vina_result.out_pdbqt),
                "best_pose_sdf": str(pose_sdf),
                "best_affinity_kcal_mol": vina_result.best_affinity_kcal_mol,
                "status": "ok",
            }
        )

    summary_df = pd.DataFrame(rows)
    summary_csv = step_dir / f"docking_summary_{center_name}.csv"
    summary_df.to_csv(summary_csv, index=False)
    report = {
        "target_id": target.target_id,
        "center_name": center_name,
        "input_compounds_csv": str(compounds_csv),
        "summary_csv": str(summary_csv),
        "successful_ligands": int((summary_df.get("status") == "ok").sum()) if not summary_df.empty else 0,
        "failed_ligands": int((summary_df.get("status") != "ok").sum()) if not summary_df.empty else 0,
        "total_ligands": len(summary_df),
    }
    write_json(step_dir / f"batch_report_{center_name}.json", report)
    return report


def prolif_analysis(target: TargetConfig, center_name: str = "all_atoms") -> dict[str, object]:
    if target.receptor_prolif_pdb is None:
        raise ValueError(f"Target {target.target_id} does not define receptor_prolif_pdb; ProLIF analysis is disabled")

    step_dir = ensure_dir(target.step_dir("prolif_analysis"))
    docking_summary = target.step_dir("batch_docking_pipeline") / f"docking_summary_{center_name}.csv"
    require_file(docking_summary, "batch docking summary")
    summary_df = pd.read_csv(docking_summary)
    successful = summary_df.loc[summary_df["status"] == "ok"].copy()
    if successful.empty:
        raise ValueError("No successful docking poses were found for ProLIF analysis")

    results: list[dict[str, object]] = []
    for _, row in successful.iterrows():
        pose_sdf = Path(row["best_pose_sdf"])
        ligand_name = str(row["ligand_name"])
        ligand_step_dir = ensure_dir(step_dir / "ligands" / ligand_name)
        prolif_pose_sdf = ligand_step_dir / "prolif_pose.sdf"
        standardized_pose_sdf = sdf_to_sdf(pose_sdf, prolif_pose_sdf, name=ligand_name)
        prolif_preparation_mode = "sdf_like_reference_pdb_only"

        out_prefix = step_dir / "interaction_networks" / ligand_name
        prolif = compute_prolif(
            target.receptor_prolif_pdb,
            standardized_pose_sdf,
            out_prefix=out_prefix,
            network_ligand_sdf=standardized_pose_sdf,
            network_use_coordinates=True,
            network_kekulize=False,
            network_molsize=42,
            network_carbon=0.0,
            network_raw_html=True,
        )
        interaction_table = step_dir / "tables" / f"{ligand_name}.csv"
        ensure_dir(interaction_table.parent)
        prolif.dataframe.to_csv(interaction_table, index=True)
        results.append(
            {
                "ligand_name": ligand_name,
                "smiles": row["smiles"],
                "normalized_smiles": row.get("normalized_smiles", ""),
                "best_affinity_kcal_mol": row.get("best_affinity_kcal_mol"),
                "best_pose_sdf": str(pose_sdf),
                "prolif_pose_sdf": str(standardized_pose_sdf),
                "prolif_display_sdf": str(standardized_pose_sdf),
                "prolif_preparation_mode": prolif_preparation_mode,
                "interaction_count": len(prolif.interactions),
                "interactions": "; ".join(prolif.interactions),
                "interaction_table": str(interaction_table),
                "network_path": str(prolif.network_path) if prolif.network_path else "",
            }
        )

    result_df = pd.DataFrame(results).sort_values(by=["best_affinity_kcal_mol", "ligand_name"], ascending=[True, True])
    result_csv = step_dir / f"prolif_summary_{center_name}.csv"
    result_df.to_csv(result_csv, index=False)
    report = {
        "target_id": target.target_id,
        "center_name": center_name,
        "input_summary_csv": str(docking_summary),
        "output_summary_csv": str(result_csv),
        "ligand_count": len(result_df),
    }
    write_json(step_dir / f"prolif_report_{center_name}.json", report)
    return report
