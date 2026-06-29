#!/usr/bin/env python3
from __future__ import annotations

from _common import bootstrap_imports, build_parser, configure_logging, emit_error, emit_result, format_exception_details

bootstrap_imports()

from dockpipe.target import load_target_config
from dockpipe.workflows import prolif_analysis


def main() -> int:
    configure_logging()
    parser = build_parser("Run ProLIF interaction analysis on batch docking results")
    parser.add_argument("--center", default="all_atoms", help="Gridbox center name to use")
    args = parser.parse_args()
    try:
        target = load_target_config(args.target)
        result = prolif_analysis(target, center_name=args.center)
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
            "Unexpected ProLIF analysis failure",
            as_json=args.json,
            error_type=type(exc).__name__,
            details=format_exception_details(exc),
        )
        return 1

    emit_result(result, as_json=args.json)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
