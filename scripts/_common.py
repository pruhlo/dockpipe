from __future__ import annotations

import argparse
import json
import logging
import sys
import traceback
from pathlib import Path


def configure_logging() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")


def find_refactor_root() -> Path:
    return Path(__file__).resolve().parents[1]


def bootstrap_imports() -> Path:
    root = find_refactor_root()
    src = root / "src"
    if str(src) not in sys.path:
        sys.path.insert(0, str(src))
    return root


def build_parser(description: str) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--target", type=Path, required=True, help="Path to targets/<target_id>/target.yaml")
    parser.add_argument("--json", action="store_true", help="Print the result as JSON")
    return parser


def emit_result(result: dict[str, object], as_json: bool) -> None:
    if as_json:
        print(json.dumps(result, indent=2, ensure_ascii=False))
    else:
        for key, value in result.items():
            print(f"{key}: {value}")


def emit_error(
    message: str,
    *,
    as_json: bool,
    error_type: str = "RuntimeError",
    details: dict[str, object] | None = None,
) -> None:
    payload: dict[str, object] = {
        "status": "error",
        "error_type": error_type,
        "message": message,
    }
    if details:
        payload["details"] = details

    if as_json:
        print(json.dumps(payload, indent=2, ensure_ascii=False))
    else:
        print(f"{error_type}: {message}", file=sys.stderr)
        if details:
            for key, value in details.items():
                print(f"{key}: {value}", file=sys.stderr)


def format_exception_details(exc: Exception) -> dict[str, object]:
    return {
        "exception": repr(exc),
        "traceback": traceback.format_exc(),
    }
