#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path

from _common import bootstrap_imports, build_parser, configure_logging, emit_error, emit_result, format_exception_details

bootstrap_imports()

from dockpipe.target import load_target_config
from dockpipe.workflows import preflight_validate_target, save_preflight_report


def main() -> int:
    configure_logging()
    parser = build_parser("Run a lightweight preflight validation for a target before docking or analysis")
    parser.add_argument("--center", default="all_atoms", help="Gridbox center name to validate")
    parser.add_argument("--smiles-csv", type=Path, default=None, help="Override the target default compound set CSV")
    parser.add_argument("--require-gridbox", action="store_true", help="Require a generated gridbox config for the selected center")
    parser.add_argument("--require-compounds", action="store_true", help="Require a valid non-empty SMILES CSV")
    parser.add_argument("--require-batch-outputs", action="store_true", help="Require batch docking summary output for the selected center")
    args = parser.parse_args()

    try:
        target = load_target_config(args.target)
        result = preflight_validate_target(
            target,
            center_name=args.center,
            smiles_csv=args.smiles_csv,
            require_gridbox=args.require_gridbox,
            require_compounds=args.require_compounds,
            require_batch_outputs=args.require_batch_outputs,
        )
        label_parts = [args.center]
        if args.require_gridbox:
            label_parts.append("gridbox")
        if args.require_compounds:
            label_parts.append("compounds")
        if args.require_batch_outputs:
            label_parts.append("batch")
        report_path = save_preflight_report(target, result, "_".join(label_parts) or "basic")
        result["report_path"] = str(report_path)
    except FileNotFoundError as exc:
        emit_error(str(exc), as_json=args.json, error_type="FileNotFoundError", details=format_exception_details(exc))
        return 2
    except ValueError as exc:
        emit_error(str(exc), as_json=args.json, error_type="ValueError", details=format_exception_details(exc))
        return 2
    except RuntimeError as exc:
        emit_error(str(exc), as_json=args.json, error_type="RuntimeError", details=format_exception_details(exc))
        return 3
    except Exception as exc:
        emit_error(
            "Unexpected preflight validation failure",
            as_json=args.json,
            error_type=type(exc).__name__,
            details=format_exception_details(exc),
        )
        return 1

    emit_result(result, as_json=args.json)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
