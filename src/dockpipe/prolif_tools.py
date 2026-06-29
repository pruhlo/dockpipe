from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import html as html_lib
import json
import logging
import re

import pandas as pd
import prolif as plf
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem import rdFMCS

LOGGER = logging.getLogger(__name__)


@dataclass(frozen=True)
class ProlifResult:
    dataframe: pd.DataFrame
    interactions: list[str]
    interaction_records: pd.DataFrame
    network_path: Path | None


def _fallback_interaction_html(interaction_records: pd.DataFrame) -> str:
    rows_html = ""
    if not interaction_records.empty:
        for _, row in interaction_records.iterrows():
            rows_html += (
                "<tr>"
                f"<td>{row.get('ligand', '')}</td>"
                f"<td>{row.get('protein', '')}</td>"
                f"<td>{row.get('interaction', '')}</td>"
                f"<td>{row.get('count', '')}</td>"
                "</tr>"
            )
    else:
        rows_html = "<tr><td colspan='4'>No interactions detected</td></tr>"

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <title>ProLIF Interaction Report</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 16px;
      color: #222;
    }}
    h2 {{
      margin: 0 0 8px 0;
    }}
    p {{
      margin: 0 0 12px 0;
    }}
    table {{
      border-collapse: collapse;
      width: 100%;
      max-width: 960px;
    }}
    th, td {{
      border: 1px solid #ddd;
      padding: 6px 8px;
      text-align: left;
      font-size: 13px;
    }}
    th {{
      background: #f4f4f4;
    }}
  </style>
</head>
<body>
  <h2>ProLIF interaction summary</h2>
  <p>LigNetwork rendering failed; this fallback report preserves detected interactions.</p>
  <table>
    <thead>
      <tr>
        <th>Ligand</th>
        <th>Protein residue</th>
        <th>Interaction</th>
        <th>Count</th>
      </tr>
    </thead>
    <tbody>
      {rows_html}
    </tbody>
  </table>
</body>
</html>
"""


def _strip_monomer_info(mol: Chem.Mol) -> Chem.Mol:
    for atom in mol.GetAtoms():
        atom.SetMonomerInfo(None)
    return mol


def _first_sdf_mol(sdf_path: Path) -> Chem.Mol:
    supplier = Chem.SDMolSupplier(str(sdf_path), removeHs=False)
    mol = next((item for item in supplier if item is not None), None)
    if mol is None:
        raise FileNotFoundError(f"Cannot read ligand SDF for ProLIF: {sdf_path}")
    return mol


def load_protein_pdb_for_prolif(pdb_path: Path) -> plf.Molecule:
    mol = None
    try:
        mol = Chem.MolFromPDBFile(str(pdb_path), removeHs=False, sanitize=True, proximityBonding=True)
    except Exception:
        mol = None
    if mol is None:
        mol = Chem.MolFromPDBFile(str(pdb_path), removeHs=False, sanitize=False, proximityBonding=True)
    if mol is None:
        raise FileNotFoundError(f"Cannot read protein PDB for ProLIF: {pdb_path}")

    # Keep the original PDB monomer info so ProLIF can preserve real residue labels
    # such as VAL530.A instead of collapsing the whole receptor to REC1:A.
    return plf.Molecule(mol)


def ligand_from_sdf(sdf_path: Path) -> plf.Molecule:
    try:
        return plf.sdf_supplier(str(sdf_path))[0]
    except Exception:
        mol = _first_sdf_mol(sdf_path)
        mol = _strip_monomer_info(mol)
        mol = Chem.AddHs(mol, addCoords=True)
        return plf.Molecule.from_rdkit(mol, resname="LIG", resnumber=1, chain="A")


def ligand_network_from_sdf(sdf_path: Path) -> plf.Molecule:
    try:
        return plf.sdf_supplier(str(sdf_path))[0]
    except Exception:
        mol = _first_sdf_mol(sdf_path)
        mol = Chem.Mol(mol)
        mol = _strip_monomer_info(mol)
        rdDepictor.SetPreferCoordGen(True)
        mol.RemoveAllConformers()
        rdDepictor.Compute2DCoords(mol)
        return plf.Molecule.from_rdkit(mol, resname="UNL", resnumber=1, chain="A")


def _remove_hs_with_origin_map(mol: Chem.Mol) -> tuple[Chem.Mol, dict[int, int], dict[int, int]]:
    tagged = Chem.Mol(mol)
    for atom in tagged.GetAtoms():
        atom.SetAtomMapNum(atom.GetIdx() + 1)
    no_h = Chem.RemoveHs(tagged, sanitize=False)
    no_h_to_orig: dict[int, int] = {}
    orig_to_no_h: dict[int, int] = {}
    for atom in no_h.GetAtoms():
        orig_idx = atom.GetAtomMapNum() - 1
        no_h_idx = atom.GetIdx()
        no_h_to_orig[no_h_idx] = orig_idx
        orig_to_no_h[orig_idx] = no_h_idx
        atom.SetAtomMapNum(0)
    return no_h, no_h_to_orig, orig_to_no_h


def build_display_atom_remap(source_sdf: Path, display_sdf: Path) -> dict[int, int]:
    source_mol = _first_sdf_mol(source_sdf)
    display_mol = _first_sdf_mol(display_sdf)

    heavy_source_to_display: dict[int, int] = {}
    for atom in display_mol.GetAtoms():
        atom_map_num = atom.GetAtomMapNum()
        if atom.GetAtomicNum() == 1 or atom_map_num <= 0:
            continue
        heavy_source_to_display[atom_map_num - 1] = atom.GetIdx()

    if not heavy_source_to_display:
        source_no_h, source_no_h_to_orig, _ = _remove_hs_with_origin_map(source_mol)
        display_no_h, display_no_h_to_orig, _ = _remove_hs_with_origin_map(display_mol)

        match = source_no_h.GetSubstructMatch(display_no_h)
        if match and len(match) == display_no_h.GetNumAtoms():
            for display_no_h_idx, source_no_h_idx in enumerate(match):
                source_orig_idx = source_no_h_to_orig[source_no_h_idx]
                display_orig_idx = display_no_h_to_orig.get(display_no_h_idx)
                if display_orig_idx is not None:
                    heavy_source_to_display[source_orig_idx] = display_orig_idx
        else:
            reverse = display_no_h.GetSubstructMatch(source_no_h)
            if reverse and len(reverse) == source_no_h.GetNumAtoms():
                heavy_source_to_display = {
                    source_no_h_to_orig[source_no_h_idx]: display_no_h_to_orig[reverse[source_no_h_idx]]
                    for source_no_h_idx in range(source_no_h.GetNumAtoms())
                    if reverse[source_no_h_idx] in display_no_h_to_orig
                }
            else:
                mcs = rdFMCS.FindMCS(
                    [source_no_h, display_no_h],
                    atomCompare=rdFMCS.AtomCompare.CompareElements,
                    bondCompare=rdFMCS.BondCompare.CompareAny,
                    ringMatchesRingOnly=True,
                )
                if mcs.numAtoms > 0:
                    query = Chem.MolFromSmarts(mcs.smartsString)
                    if query is not None:
                        src_match = source_no_h.GetSubstructMatch(query)
                        disp_match = display_no_h.GetSubstructMatch(query)
                        if src_match and disp_match and len(src_match) == len(disp_match):
                            for source_no_h_idx, display_no_h_idx in zip(src_match, disp_match):
                                source_orig_idx = source_no_h_to_orig.get(source_no_h_idx)
                                display_orig_idx = display_no_h_to_orig.get(display_no_h_idx)
                                if source_orig_idx is not None and display_orig_idx is not None:
                                    heavy_source_to_display[source_orig_idx] = display_orig_idx

    atom_remap: dict[int, int] = {}
    for atom in source_mol.GetAtoms():
        source_idx = atom.GetIdx()
        if atom.GetAtomicNum() == 1:
            neighbors = atom.GetNeighbors()
            if not neighbors:
                continue
            parent_idx = neighbors[0].GetIdx()
            mapped_parent = heavy_source_to_display.get(parent_idx)
            if mapped_parent is not None:
                atom_remap[source_idx] = mapped_parent
        else:
            mapped_heavy = heavy_source_to_display.get(source_idx)
            if mapped_heavy is not None:
                atom_remap[source_idx] = mapped_heavy
    return atom_remap


def format_lignetwork_html(html: str, ligand_atom_remap: dict[int, int] | None = None) -> str:
    pattern = re.compile(r"nodes\s*=\s*(\[[\s\S]*?\]);\s*edges\s*=\s*(\[[\s\S]*?\]);", re.S)
    match = pattern.search(html)
    if match:
        try:
            raw_nodes = match.group(1)
            raw_edges = match.group(2)
            nodes = json.loads(html_lib.unescape(raw_nodes))
            edges = json.loads(html_lib.unescape(raw_edges))

            node_ids = {node.get("id") for node in nodes}
            remap = ligand_atom_remap or {}
            valid_edges = []
            patched_edge_count = 0
            for edge in edges:
                edge_from = edge.get("from")
                edge_to = edge.get("to")
                if edge_from in node_ids and edge_to in node_ids:
                    valid_edges.append(edge)
                    continue
                mapped_from = remap.get(edge_from) if isinstance(edge_from, int) else None
                if mapped_from in node_ids and edge_to in node_ids:
                    patched = dict(edge)
                    patched["from"] = mapped_from
                    valid_edges.append(patched)
                    patched_edge_count += 1

            connected_ids: set[object] = set()
            for edge in valid_edges:
                connected_ids.add(edge.get("from"))
                connected_ids.add(edge.get("to"))

            filtered_nodes = []
            for node in nodes:
                node_id = node.get("id")
                group = node.get("group")
                # Keep ligand nodes always. For protein nodes, drop only those
                # that have no connected valid edges after remapping.
                if group == "protein" and node_id not in connected_ids:
                    continue
                filtered_nodes.append(node)

            escaped_nodes = html_lib.escape(json.dumps(filtered_nodes, ensure_ascii=False), quote=True)
            escaped_edges = html_lib.escape(json.dumps(valid_edges, ensure_ascii=False), quote=True)
            html = pattern.sub(f"nodes = {escaped_nodes};\n        edges = {escaped_edges};", html, count=1)
            dropped_edge_count = len(edges) - len(valid_edges)
            if patched_edge_count or dropped_edge_count:
                LOGGER.info(
                    "LigNetwork edge normalization: patched=%d dropped=%d total=%d",
                    patched_edge_count,
                    dropped_edge_count,
                    len(edges),
                )
        except Exception:
            pass

    css_block = """
body {
    position: relative;
    padding: 0;
    margin: 0;
    background: #fff;
    overflow: hidden;
}
#mynetwork {
    width: 100%;
    height: 650px;
    min-height: 650px;
}
#networklegend {
    position: absolute;
    left: 12px;
    right: 12px;
    bottom: 10px;
    width: auto;
    min-height: 0;
    padding: 6px 8px;
    box-sizing: border-box;
    background: rgba(255, 255, 255, 0.92);
    border-radius: 8px;
    z-index: 10;
}
#networklegend > div {
    display: flex;
    flex-wrap: wrap;
}
.legend-btn.residues.disabled {
    background: #b4b4b4 !important;
    color: #555 !important;
}
.legend-btn.interactions.disabled {
    border-color: #b4b4b4 !important;
    color: #555 !important;
}
"""
    html = re.sub(r'height="[^"]+"', 'height="660px"', html, count=1)
    html = re.sub(
        r"body\s*\{\s*padding:\s*0;\s*margin:\s*0;\s*background:\s*#fff;\s*\}\s*\.legend-btn\.residues\.disabled",
        css_block + "\n.legend-btn.residues.disabled",
        html,
        count=1,
    )
    return html


def compute_prolif(
    protein_pdb: Path,
    ligand_sdf: Path,
    out_prefix: Path,
    network_ligand_sdf: Path | None = None,
    vicinity_cutoff: float = 6.0,
    count: bool = True,
    network_use_coordinates: bool = False,
    network_kekulize: bool = True,
    network_molsize: int = 40,
    network_carbon: float = 0.0,
    network_raw_html: bool = False,
) -> ProlifResult:
    protein = load_protein_pdb_for_prolif(protein_pdb)
    ligand = ligand_from_sdf(ligand_sdf)
    network_ligand = ligand_network_from_sdf(network_ligand_sdf or ligand_sdf)
    fingerprint = plf.Fingerprint(count=bool(count), vicinity_cutoff=float(vicinity_cutoff))
    fingerprint.run_from_iterable([ligand], protein)
    dataframe = fingerprint.to_dataframe()

    interaction_rows: list[dict[str, object]] = []
    interactions: list[str] = []
    if not dataframe.empty:
        row = dataframe.iloc[0]
        for column, value in row.items():
            try:
                numeric_value = float(value)
                if numeric_value == 0:
                    continue
            except Exception:
                continue
            if isinstance(column, tuple) and len(column) >= 3:
                ligand_label = str(column[0])
                protein_label = str(column[1])
                interaction_label = str(column[2])
            else:
                ligand_label = ""
                protein_label = ""
                interaction_label = str(column)
            interactions.append(str(column))
            interaction_rows.append(
                {
                    "ligand": ligand_label,
                    "protein": protein_label,
                    "interaction": interaction_label,
                    "count": int(numeric_value) if float(numeric_value).is_integer() else numeric_value,
                }
            )
    interaction_records = pd.DataFrame(interaction_rows)

    network_path: Path | None = None
    try:
        out_prefix.parent.mkdir(parents=True, exist_ok=True)
        viewer = fingerprint.plot_lignetwork(
            network_ligand,
            kind="frame",
            frame=0,
            display_all=True,
            use_coordinates=bool(network_use_coordinates),
            kekulize=bool(network_kekulize),
            molsize=int(network_molsize),
            carbon=float(network_carbon),
        )
        html_path = out_prefix.with_suffix(".html")
        html = viewer._repr_html_() if hasattr(viewer, "_repr_html_") else str(viewer)
        if not network_raw_html:
            atom_remap = None
            try:
                atom_remap = build_display_atom_remap(ligand_sdf, network_ligand_sdf or ligand_sdf)
            except Exception as exc:
                LOGGER.warning("Ligand atom remap construction failed; continuing with HTML-only fallback. Error: %s", exc)
            try:
                html = format_lignetwork_html(html, ligand_atom_remap=atom_remap)
            except Exception as exc:
                LOGGER.warning("LigNetwork HTML post-processing failed; saving raw HTML. Error: %s", exc)
        html_path.write_text(html, encoding="utf-8")
        network_path = html_path
    except Exception as exc:
        LOGGER.warning("LigNetwork plot generation failed: %s", exc)
        try:
            html_path = out_prefix.with_suffix(".html")
            html_path.write_text(_fallback_interaction_html(interaction_records), encoding="utf-8")
            network_path = html_path
        except Exception as fallback_exc:
            LOGGER.warning("Fallback interaction HTML generation failed: %s", fallback_exc)
            network_path = None

    return ProlifResult(
        dataframe=dataframe,
        interactions=interactions,
        interaction_records=interaction_records,
        network_path=network_path,
    )
