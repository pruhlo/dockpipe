#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

from _common import bootstrap_imports, build_parser, configure_logging, emit_error, format_exception_details

bootstrap_imports()

from dockpipe.target import load_target_config
from dockpipe.workflows import (
    batch_docking_pipeline,
    gridbox,
    prepare_and_check_receptor,
    preflight_validate_target,
    prolif_analysis,
    save_preflight_report,
    validate_redocking,
)


def main() -> int:
    configure_logging()
    parser = build_parser("Run the full target pipeline in order")
    parser.add_argument("--smiles-csv", type=Path, default=None, help="Override the target default compound set CSV")
    parser.add_argument("--center", default="all_atoms", help="Gridbox center name to use for redocking and batch docking")
    parser.add_argument("--rmsd-threshold", type=float, default=2.0, help="Heavy-atom RMSD threshold in angstroms for redocking validation")
    parser.add_argument("--top-n-poses", type=int, default=1, help="Evaluate the best heavy-atom RMSD across the top N redocked poses")
    parser.add_argument("--vina-seed", type=int, default=42, help="Fixed AutoDock Vina seed for reproducible redocking")
    args = parser.parse_args()
    step_name = "load_target_config"
    try:
        target = load_target_config(args.target)

        report = {}
        step_name = "preflight_initial"
        preflight_initial = preflight_validate_target(target, center_name=args.center)
        preflight_initial["report_path"] = str(save_preflight_report(target, preflight_initial, f"{args.center}_initial"))
        report[step_name] = preflight_initial

        step_name = "prepare_and_check_receptor"
        report[step_name] = prepare_and_check_receptor(target)

        step_name = "gridbox"
        report[step_name] = gridbox(target)

        step_name = "preflight_before_redocking"
        preflight_redocking = preflight_validate_target(target, center_name=args.center, require_gridbox=True)
        preflight_redocking["report_path"] = str(save_preflight_report(target, preflight_redocking, f"{args.center}_before_redocking"))
        report[step_name] = preflight_redocking

        step_name = "validate_redocking"
        report[step_name] = validate_redocking(
            target,
            center_name=args.center,
            rmsd_threshold_angstrom=args.rmsd_threshold,
            top_n_poses=args.top_n_poses,
            vina_seed=args.vina_seed,
        )

        step_name = "preflight_before_batch_docking"
        preflight_batch = preflight_validate_target(
            target,
            center_name=args.center,
            smiles_csv=args.smiles_csv,
            require_gridbox=True,
            require_compounds=True,
        )
        preflight_batch["report_path"] = str(
            save_preflight_report(target, preflight_batch, f"{args.center}_before_batch_docking")
        )
        report[step_name] = preflight_batch

        step_name = "batch_docking_pipeline"
        report[step_name] = batch_docking_pipeline(target, smiles_csv=args.smiles_csv, center_name=args.center)

        step_name = "preflight_before_prolif"
        preflight_prolif = preflight_validate_target(
            target,
            center_name=args.center,
            require_batch_outputs=True,
        )
        preflight_prolif["report_path"] = str(save_preflight_report(target, preflight_prolif, f"{args.center}_before_prolif"))
        report[step_name] = preflight_prolif

        step_name = "prolif_analysis"
        report[step_name] = prolif_analysis(target, center_name=args.center)
    except FileNotFoundError as exc:
        emit_error(
            str(exc),
            as_json=args.json,
            error_type="FileNotFoundError",
            details={"step": step_name, **format_exception_details(exc)},
        )
        return 2
    except ValueError as exc:
        emit_error(
            str(exc),
            as_json=args.json,
            error_type="ValueError",
            details={"step": step_name, **format_exception_details(exc)},
        )
        return 2
    except RuntimeError as exc:
        emit_error(
            str(exc),
            as_json=args.json,
            error_type="RuntimeError",
            details={"step": step_name, **format_exception_details(exc)},
        )
        return 3
    except Exception as exc:
        emit_error(
            "Unexpected full-pipeline failure",
            as_json=args.json,
            error_type=type(exc).__name__,
            details={"step": step_name, **format_exception_details(exc)},
        )
        return 1

    if args.json:
        print(json.dumps(report, indent=2, ensure_ascii=False))
    else:
        for step_name, result in report.items():
            print(f"[{step_name}]")
            for key, value in result.items():
                print(f"  {key}: {value}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
