#!/usr/bin/env python3
from __future__ import annotations

from _common import bootstrap_imports, build_parser, configure_logging, emit_error, emit_result, format_exception_details

bootstrap_imports()

from dockpipe.target import load_target_config
from dockpipe.workflows import prepare_reference_ligand_for_prolif


def main() -> int:
    configure_logging()
    parser = build_parser("Prepare the crystallographic reference ligand for ProLIF analysis")
    args = parser.parse_args()
    try:
        target = load_target_config(args.target)
        result = prepare_reference_ligand_for_prolif(target)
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
            "Unexpected reference ligand preparation failure",
            as_json=args.json,
            error_type=type(exc).__name__,
            details=format_exception_details(exc),
        )
        return 1

    emit_result(result, as_json=args.json)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
