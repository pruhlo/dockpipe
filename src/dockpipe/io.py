from __future__ import annotations

import csv
import json
import logging
import subprocess
from pathlib import Path
from typing import Any

LOGGER = logging.getLogger(__name__)


def ensure_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def write_json(path: Path, data: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def read_smiles_csv(path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            smiles = (row.get("smiles") or "").strip()
            if not smiles:
                continue
            rows.append(
                {
                    "name": (row.get("name") or "").strip(),
                    "smiles": smiles,
                }
            )
    return rows


def run_command(cmd: list[str], log_path: Path | None = None, cwd: Path | None = None) -> subprocess.CompletedProcess[str]:
    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
    LOGGER.info("Running command: %s", " ".join(cmd))
    completed = subprocess.run(
        cmd,
        cwd=str(cwd) if cwd is not None else None,
        capture_output=True,
        text=True,
        check=False,
    )
    if log_path is not None:
        payload = [
            "$ " + " ".join(cmd),
            "",
            completed.stdout.rstrip(),
            completed.stderr.rstrip(),
        ]
        log_path.write_text("\n".join(chunk for chunk in payload if chunk), encoding="utf-8")
    return completed


def require_file(path: Path, label: str) -> Path:
    if not path.exists():
        raise FileNotFoundError(f"Missing {label}: {path}")
    return path
