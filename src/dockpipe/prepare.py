from __future__ import annotations

from pathlib import Path


def clean_pdb_text(
    text: str,
    keep_chains: list[str] | None = None,
    keep_het_resnames: list[str] | None = None,
    keep_waters: bool = False,
    altloc_keep: str = "A",
) -> str:
    keep_chains = keep_chains or []
    keep_het_resnames = [res.upper() for res in (keep_het_resnames or [])]
    output: list[str] = []

    for line in text.splitlines():
        if not line:
            continue
        record = line[0:6].strip()
        if record in {"HEADER", "TITLE", "REMARK", "COMPND", "SOURCE", "KEYWDS", "EXPDTA"}:
            output.append(line)
            continue
        if record not in {"ATOM", "HETATM", "TER", "END", "ENDMDL", "MODEL"}:
            continue
        if record in {"TER", "END", "ENDMDL", "MODEL"}:
            output.append(line)
            continue

        chain = (line[21].strip() if len(line) > 21 else "")
        if keep_chains and chain not in keep_chains:
            continue

        altloc = line[16] if len(line) > 16 else " "
        if altloc not in {" ", "", altloc_keep}:
            continue

        if record == "HETATM":
            resname = line[17:20].strip().upper() if len(line) >= 20 else ""
            if resname in {"HOH", "WAT"} and not keep_waters:
                continue
            if resname not in keep_het_resnames:
                continue

        output.append(line)

    if output and not any(line.startswith("END") for line in output[-3:]):
        output.append("END")
    return "\n".join(output) + "\n"


def clean_pdbqt_altlocs(path: Path, altloc_keep: str = "A") -> int:
    """Strip alternate location indicators from a PDBQT file in-place.

    AutoDock Vina cannot parse PDBQT files that contain alternate location
    indicators in column 17 (0-indexed: 16).  MGLTools/AutoDockTools sometimes
    produces two kinds of malformed alt-loc lines:

    1. Standard alt-loc at position 16 (e.g. 'A', 'B').
    2. Shifted alt-loc at position 17 (e.g. '1') — occurs for hydrogen atoms
       whose 4-character atom name has no leading space, shifting every
       subsequent column by one and making Vina fail with "Coordinate is not
       valid".

    This function removes all alt-loc lines except the primary conformer
    (``altloc_keep``), and clears the alt-loc character in kept lines.

    Returns the number of lines that were modified or removed.
    """
    text = path.read_text(encoding="utf-8", errors="ignore")
    out_lines: list[str] = []
    changes = 0
    for line in text.splitlines(keepends=True):
        if line.startswith(("ATOM", "HETATM")) and len(line) > 17:
            altloc16 = line[16]
            altloc17 = line[17] if len(line) > 17 else " "

            # Case 1: standard alt-loc at column 16
            if altloc16 not in (" ", ""):
                if altloc16 != altloc_keep:
                    changes += 1
                    continue  # drop non-primary alt-loc
                line = line[:16] + " " + line[17:]  # clear the indicator
                changes += 1

            # Case 2: shifted alt-loc at column 17 (digit → malformed hydrogen line)
            # Residue names are always 3 letters; a digit at position 17 indicates
            # the alt-loc leaked one column to the right, making coordinates unreadable.
            elif altloc17.isdigit():
                changes += 1
                continue  # drop — no way to recover correct column alignment

        out_lines.append(line)
    path.write_text("".join(out_lines), encoding="utf-8")
    return changes


def add_hydrogens_rdkit(input_pdb: Path, output_pdb: Path) -> tuple[bool, str]:
    try:
        from rdkit import Chem
    except Exception as exc:
        return False, f"RDKit import failed: {exc}"

    mol = None
    try:
        mol = Chem.MolFromPDBFile(str(input_pdb), removeHs=False, sanitize=True, proximityBonding=True)
    except Exception:
        mol = None
    if mol is None:
        mol = Chem.MolFromPDBFile(str(input_pdb), removeHs=False, sanitize=False, proximityBonding=True)
    if mol is None:
        return False, "RDKit cannot read the cleaned receptor PDB"

    try:
        mol_h = Chem.AddHs(mol, addCoords=True)
        output_pdb.parent.mkdir(parents=True, exist_ok=True)
        Chem.MolToPDBFile(mol_h, str(output_pdb))
    except Exception as exc:
        return False, f"RDKit hydrogen addition failed: {exc}"
    return True, "OK"


def has_explicit_hydrogens(pdb_path: Path) -> bool:
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        element = (line[76:78].strip() if len(line) >= 78 else "").upper()
        if not element:
            element = line[12:16].strip()[:1].upper()
        if element == "H":
            return True
    return False


def summarize_protein_pdb(pdb_path: Path) -> dict[str, object]:
    atoms = 0
    hetatm = 0
    chains: set[str] = set()
    residues: set[int] = set()

    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("ATOM"):
            atoms += 1
            chains.add(line[21].strip() or "_")
            try:
                residues.add(int(line[22:26]))
            except ValueError:
                pass
        elif line.startswith("HETATM"):
            hetatm += 1

    return {
        "path": str(pdb_path),
        "atom_lines": atoms,
        "hetatm_lines": hetatm,
        "chains": sorted(chains),
        "residue_count": len(residues),
        "residue_min": min(residues) if residues else None,
        "residue_max": max(residues) if residues else None,
        "has_explicit_hydrogens": has_explicit_hydrogens(pdb_path),
    }
