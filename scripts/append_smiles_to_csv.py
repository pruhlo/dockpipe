"""
Append SMILES from a plain-text file to an existing name,smiles CSV.

Usage:
    python scripts/append_smiles_to_csv.py <csv> <txt> <prefix>

Example:
    python scripts/append_smiles_to_csv.py \
        targets/7UJ4/compound_sets/menin_inhibitors.csv \
        SMILES.txt \
        CP_

Rules:
  - Lines in the TXT file that are empty or start with '#' are skipped.
  - Names are built as <prefix><n>, where <n> starts at 1 and increments per
    non-skipped line in the TXT file.
  - Duplicate SMILES (already present in the CSV) are skipped with a warning.
  - The CSV is created (with a header) if it does not yet exist.
"""

import argparse
import csv
import sys
from pathlib import Path


def load_csv(path: Path) -> tuple[list[dict], set[str]]:
    """Return (rows, set-of-existing-smiles). Creates file with header if missing."""
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("name,smiles\n")
        return [], set()

    with path.open(newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames != ["name", "smiles"]:
            sys.exit(
                f"ERROR: {path} must have exactly the columns 'name,smiles' "
                f"(found: {reader.fieldnames})"
            )
        rows = list(reader)

    existing_smiles = {r["smiles"].strip() for r in rows if r["smiles"].strip()}
    return rows, existing_smiles


def read_smiles_txt(path: Path) -> list[str]:
    """Return non-empty, non-comment SMILES lines in order."""
    if not path.exists():
        sys.exit(f"ERROR: TXT file not found: {path}")

    smiles = []
    for line in path.read_text().splitlines():
        stripped = line.strip()
        if stripped and not stripped.startswith("#"):
            smiles.append(stripped)
    return smiles


def append_to_csv(path: Path, new_rows: list[dict]) -> None:
    with path.open("a", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["name", "smiles"])
        writer.writerows(new_rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Append SMILES from a TXT file to a name,smiles CSV."
    )
    parser.add_argument("csv", type=Path, help="Target CSV file (name,smiles)")
    parser.add_argument("txt", type=Path, help="Plain-text file with one SMILES per line")
    parser.add_argument("prefix", help="Name prefix, e.g. CP_")
    args = parser.parse_args()

    _, existing_smiles = load_csv(args.csv)
    smiles_list = read_smiles_txt(args.txt)

    if not smiles_list:
        print("No SMILES found in the TXT file. Nothing to do.")
        return

    new_rows: list[dict] = []
    skipped = 0

    for n, smi in enumerate(smiles_list, start=1):
        if smi in existing_smiles:
            print(f"  SKIP (duplicate): {smi}")
            skipped += 1
            continue
        name = f"{args.prefix}{n}"
        new_rows.append({"name": name, "smiles": smi})
        existing_smiles.add(smi)

    if new_rows:
        append_to_csv(args.csv, new_rows)
        print(f"Appended {len(new_rows)} record(s) to {args.csv}")
    else:
        print("All SMILES already present in the CSV. Nothing appended.")

    if skipped:
        print(f"Skipped {skipped} duplicate(s).")


if __name__ == "__main__":
    main()
