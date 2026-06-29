#!/usr/bin/env python3
"""Select the best AutoDock Vina grid box center by running redocking validation
on every configured center and picking the one with the lowest heavy-atom RMSD.

Exit codes:
  0 — success (including skipped for native-lipid targets)
  2 — file / value error
  1 — unexpected failure
"""
from __future__ import annotations

from _common import bootstrap_imports, build_parser, configure_logging, emit_error, emit_result, format_exception_details

bootstrap_imports()

from dockpipe.target import load_target_config
from dockpipe.workflows import select_best_gridbox


def main() -> int:
    configure_logging()
    parser = build_parser("Select the best grid box center by redocking RMSD")
    parser.add_argument(
        "--rmsd-threshold",
        type=float,
        default=2.0,
        help="Heavy-atom RMSD threshold in Angstroms (default: 2.0)",
    )
    parser.add_argument(
        "--top-n-poses",
        type=int,
        default=3,
        help="Evaluate best RMSD across the top N docked poses (default: 3)",
    )
    parser.add_argument(
        "--vina-seed",
        type=int,
        default=42,
        help="Fixed AutoDock Vina seed for reproducibility (default: 42)",
    )
    args = parser.parse_args()

    try:
        target = load_target_config(args.target)
        result = select_best_gridbox(
            target,
            rmsd_threshold_angstrom=args.rmsd_threshold,
            top_n_poses=args.top_n_poses,
            vina_seed=args.vina_seed,
        )
    except FileNotFoundError as exc:
        emit_error(str(exc), as_json=args.json, error_type="FileNotFoundError", details=format_exception_details(exc))
        return 2
    except ValueError as exc:
        emit_error(str(exc), as_json=args.json, error_type="ValueError", details=format_exception_details(exc))
        return 2
    except Exception as exc:
        emit_error(str(exc), as_json=args.json, error_type=type(exc).__name__, details=format_exception_details(exc))
        return 1

    emit_result(result, as_json=args.json)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
