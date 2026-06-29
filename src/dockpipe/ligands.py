from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdDepictor


@dataclass(frozen=True)
class Ligand3D:
    smiles: str
    name: str
    sdf_path: Path


def _write_sdf_no_kekulize(mol: Chem.Mol, sdf_path: Path) -> None:
    """Write SDF while avoiding RDKit kekulization failures on aromatic edge cases."""
    sdf_path.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(sdf_path))
    writer.SetKekulize(False)
    writer.write(mol)
    writer.close()


def _pick_largest_fragment(mol: Chem.Mol) -> Chem.Mol:
    fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if not fragments:
        raise ValueError("SMILES did not produce any molecular fragments")

    def rank(fragment: Chem.Mol) -> tuple[int, int]:
        heavy_atoms = fragment.GetNumHeavyAtoms()
        organic_atoms = sum(1 for atom in fragment.GetAtoms() if atom.GetAtomicNum() == 6)
        return organic_atoms, heavy_atoms

    return max(fragments, key=rank)


def _mol_from_smiles_robust(smiles: str) -> Chem.Mol | None:
    """Parse SMILES with a fallback that skips kekulization.

    Some valid aromatic SMILES (e.g. [nH] in fused ring systems) fail the
    standard sanitization path in certain RDKit builds.  The fallback parses
    without sanitization and then runs all sanitization steps except
    SANITIZE_KEKULIZE so the molecule is still chemically correct for
    embedding and force-field optimization.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is not None:
        return mol
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None
    try:
        Chem.SanitizeMol(
            mol,
            Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
        )
        return mol
    except Exception:
        return None


def normalize_smiles_for_docking(smiles: str) -> tuple[str, bool]:
    mol = _mol_from_smiles_robust(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse or kekulize SMILES: {smiles}")

    fragment_count = len(Chem.GetMolFrags(mol))
    if fragment_count <= 1:
        return Chem.MolToSmiles(mol), False
    largest = _pick_largest_fragment(mol)
    return Chem.MolToSmiles(largest), True


def smiles_to_3d_sdf(
    smiles: str,
    out_sdf: Path,
    name: str = "LIG",
    seed: int = 42,
    optimize: str = "UFF",
) -> Ligand3D:
    normalized_smiles, _ = normalize_smiles_for_docking(smiles)
    mol = _mol_from_smiles_robust(normalized_smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse or kekulize SMILES: {smiles}")

    try:
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = int(seed)
        status = AllChem.EmbedMolecule(mol, params)
    except Exception as exc:
        raise RuntimeError(f"RDKit failed to generate a 3D conformer for {name}: {exc}") from exc
    if status != 0:
        raise RuntimeError(f"RDKit failed to embed ligand: {name}")

    if optimize.upper() == "UFF":
        AllChem.UFFOptimizeMolecule(mol)
    elif optimize.upper() == "MMFF":
        AllChem.MMFFOptimizeMolecule(mol)
    else:
        raise ValueError("optimize must be 'UFF' or 'MMFF'")

    mol.SetProp("_Name", name)
    _write_sdf_no_kekulize(mol, out_sdf)
    return Ligand3D(smiles=normalized_smiles, name=name, sdf_path=out_sdf)


def pdb_to_sdf(pdb_path: Path, sdf_path: Path, name: str = "LIG") -> Path:
    mol = Chem.MolFromPDBFile(str(pdb_path), removeHs=False)
    if mol is None:
        raise ValueError(f"Cannot load PDB ligand: {pdb_path}")
    mol = Chem.AddHs(mol, addCoords=True)
    mol.SetProp("_Name", name)
    _write_sdf_no_kekulize(mol, sdf_path)
    return sdf_path


def sdf_to_sdf(source_sdf: Path, sdf_path: Path, name: str = "LIG") -> Path:
    supplier = Chem.SDMolSupplier(str(source_sdf), removeHs=False)
    mol = next((item for item in supplier if item is not None), None)
    if mol is None:
        raise ValueError(f"Cannot load source ligand SDF: {source_sdf}")
    mol = Chem.AddHs(mol, addCoords=True)
    mol.SetProp("_Name", name)
    _write_sdf_no_kekulize(mol, sdf_path)
    return sdf_path


def pdb_to_sdf_with_template(
    pdb_path: Path,
    sdf_path: Path,
    smiles: str,
    name: str = "LIG",
    compute_2d: bool = False,
) -> Path:
    normalized_smiles, _ = normalize_smiles_for_docking(smiles)
    template = _mol_from_smiles_robust(normalized_smiles)
    if template is None:
        raise ValueError(f"Invalid template SMILES: {smiles}")

    pdb_mol = Chem.MolFromPDBFile(str(pdb_path), removeHs=False, sanitize=False, proximityBonding=True)
    if pdb_mol is None:
        raise ValueError(f"Cannot load PDB ligand: {pdb_path}")

    pdb_mol_no_h = Chem.RemoveHs(pdb_mol, sanitize=False)
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, pdb_mol_no_h)
    except Exception as exc:
        raise RuntimeError(
            f"Failed to assign bond orders from template SMILES to PDB ligand {pdb_path}: {exc}"
        ) from exc

    if compute_2d:
        rdDepictor.SetPreferCoordGen(True)
        mol.RemoveAllConformers()
        rdDepictor.Compute2DCoords(mol)
    else:
        mol = Chem.AddHs(mol, addCoords=True)
    mol.SetProp("_Name", name)
    _write_sdf_no_kekulize(mol, sdf_path)
    return sdf_path


def sdf_to_sdf_with_template(
    source_sdf: Path,
    sdf_path: Path,
    smiles: str,
    name: str = "LIG",
    add_hydrogens: bool = True,
) -> Path:
    normalized_smiles, _ = normalize_smiles_for_docking(smiles)
    template = _mol_from_smiles_robust(normalized_smiles)
    if template is None:
        raise ValueError(f"Invalid template SMILES: {smiles}")

    supplier = Chem.SDMolSupplier(str(source_sdf), removeHs=False)
    source_mol = next((mol for mol in supplier if mol is not None), None)
    if source_mol is None:
        raise ValueError(f"Cannot load source ligand SDF: {source_sdf}")

    source_no_h = Chem.RemoveHs(source_mol, sanitize=False)
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, source_no_h)
    except Exception as exc:
        raise RuntimeError(
            f"Failed to assign bond orders from template SMILES to source ligand SDF {source_sdf}: {exc}"
        ) from exc

    if add_hydrogens:
        mol = Chem.AddHs(mol, addCoords=True)
    mol.SetProp("_Name", name)
    _write_sdf_no_kekulize(mol, sdf_path)
    return sdf_path


def sdf_to_2d_template_sdf(
    source_sdf: Path,
    sdf_path: Path,
    smiles: str,
    name: str = "LIG",
) -> Path:
    normalized_smiles, _ = normalize_smiles_for_docking(smiles)
    template = _mol_from_smiles_robust(normalized_smiles)
    if template is None:
        raise ValueError(f"Invalid template SMILES: {smiles}")

    supplier = Chem.SDMolSupplier(str(source_sdf), removeHs=False)
    source_mol = next((mol for mol in supplier if mol is not None), None)
    if source_mol is None:
        raise ValueError(f"Cannot load source ligand SDF: {source_sdf}")

    tagged = Chem.Mol(source_mol)
    for atom in tagged.GetAtoms():
        if atom.GetAtomicNum() != 1:
            atom.SetAtomMapNum(atom.GetIdx() + 1)
        else:
            atom.SetAtomMapNum(0)

    source_no_h = Chem.RemoveHs(tagged, sanitize=False)
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, source_no_h)
    except Exception as exc:
        raise RuntimeError(
            f"Failed to assign bond orders from template SMILES to source ligand SDF {source_sdf}: {exc}"
        ) from exc

    rdDepictor.SetPreferCoordGen(True)
    mol.RemoveAllConformers()
    rdDepictor.Compute2DCoords(mol)
    mol.SetProp("_Name", name)
    _write_sdf_no_kekulize(mol, sdf_path)
    return sdf_path
