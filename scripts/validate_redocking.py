#!/usr/bin/env python3
from __future__ import annotations

from _common import bootstrap_imports, build_parser, configure_logging, emit_error, emit_result, format_exception_details

bootstrap_imports()

from dockpipe.target import load_target_config
from dockpipe.workflows import validate_redocking


def main() -> int:
    configure_logging()
    parser = build_parser("Run redocking validation for a target")
    parser.add_argument("--center", default="all_atoms", help="Gridbox center name to use")
    parser.add_argument("--rmsd-threshold", type=float, default=2.0, help="Heavy-atom RMSD threshold in angstroms")
    parser.add_argument("--top-n-poses", type=int, default=1, help="Evaluate the best heavy-atom RMSD across the top N docked poses")
    parser.add_argument("--vina-seed", type=int, default=42, help="Fixed AutoDock Vina seed for reproducible redocking")
    args = parser.parse_args()
    try:
        target = load_target_config(args.target)
        if not target.validate_redocking_enabled:
            result = {
                "status": "skipped",
                "target_id": target.target_id,
                "reason": "validate_redocking is disabled in target.yaml (reference ligand is not a drug-like molecule)",
            }
            emit_result(result, as_json=args.json)
            return 0
        result = validate_redocking(
            target,
            center_name=args.center,
            rmsd_threshold_angstrom=args.rmsd_threshold,
            top_n_poses=args.top_n_poses,
            vina_seed=args.vina_seed,
        )
    except FileNotFoundError as exc:
        emit_error(
            str(exc),
            as_json=args.json,
            error_type="FileNotFoundError",
            details=format_exception_details(exc),
        )
        return 2
    except ValueError as exc:
        emit_error(
            str(exc),
            as_json=args.json,
            error_type="ValueError",
            details=format_exception_details(exc),
        )
        return 2
    except RuntimeError as exc:
        emit_error(
            str(exc),
            as_json=args.json,
            error_type="RuntimeError",
            details=format_exception_details(exc),
        )
        return 3
    except Exception as exc:
        emit_error(
            "Unexpected redocking validation failure",
            as_json=args.json,
            error_type=type(exc).__name__,
            details=format_exception_details(exc),
        )
        return 1

    emit_result(result, as_json=args.json)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
