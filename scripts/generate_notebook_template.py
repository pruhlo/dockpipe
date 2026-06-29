#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path


def normalize_target_yaml_for_notebook(target_yaml: str | Path) -> str:
    path = Path(target_yaml)
    parts = list(path.parts)
    if parts and parts[0] == "REFACTOR":
        path = Path(*parts[1:])
    return path.as_posix()


def markdown_cell(text: str) -> dict[str, object]:
    return {
        "cell_type": "markdown",
        "metadata": {},
        "source": [line + "\n" for line in text.strip().splitlines()],
    }


def code_cell(code: str) -> dict[str, object]:
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [line + "\n" for line in code.strip().splitlines()],
    }


def build_notebook(target_yaml: str, target_id: str, include_prolif: bool = True) -> dict[str, object]:
    target_yaml = normalize_target_yaml_for_notebook(target_yaml)
    section_lines = [
        "- Target-local structure preparation and figure generation",
        "- Grid box definition",
        "- Preflight validation",
        "- Redocking validation",
        "- Batch docking execution",
    ]
    if include_prolif:
        section_lines.insert(1, "- Receptor preparation and validation")
        section_lines.insert(-1, "- Reference ligand ProLIF analysis")
        section_lines.append("- ProLIF interaction analysis")

    if target_id == "1HWK":
        prep_outputs_code = """
prep_outputs = [
    TARGET_DIR / "inputs" / "receptor" / "1HWK_AB_protein_only.pdb",
    TARGET_DIR / "inputs" / "receptor" / "1HWK_AB_protein_only.pdbqt",
    TARGET_DIR / "inputs" / "ligands" / "atorvastatin_B1.pdb",
    TARGET_DIR / "inputs" / "ligands" / "atorvastatin_B1.pdbqt",
    TARGET_DIR / "artifacts" / "structure_preparation" / "figures" / "1HWK_AB_protein_only_focus.png",
]
for path in prep_outputs:
    print(f"{path.relative_to(ROOT)} :: exists={path.exists()}")
"""
    else:
        prep_outputs_code = f"""
prep_outputs = [
    TARGET_DIR / "inputs" / "receptor" / "{target_id}_protein_only.pdb",
    TARGET_DIR / "inputs" / "receptor" / "{target_id}_protein_only.pdbqt",
    TARGET_DIR / "inputs" / "ligands" / "reference_ligand.pdb",
    TARGET_DIR / "inputs" / "ligands" / "reference_ligand.pdbqt",
    TARGET_DIR / "artifacts" / "structure_preparation" / "figures" / "{target_id}_protein_for_docking.png",
]
for path in prep_outputs:
    print(f"{{path.relative_to(ROOT)}} :: exists={{path.exists()}}")
"""

    cells: list[dict[str, object]] = [
        markdown_cell(
            f"""
# Docking Workflow: {target_id}

This notebook is a publication-oriented, target-specific front-end for the refactored docking workflow.

Sections:
{chr(10).join(section_lines)}
"""
        ),
        markdown_cell(
            """
## Parameters

Edit the target manifest path or the gridbox center if needed.
The workflow assumes that the notebook runs from the `REFACTOR/` root directory, for example with the Docker working directory set to `/workspace` where `/workspace` is the `REFACTOR/` root.
It also assumes that AutoDock Vina and Meeko (`mk_prepare_ligand.py`, `mk_export.py`) are installed in the execution environment.
The optional target-local preparation bundle additionally expects ChimeraX and MGLTools/AutoDockTools paths to be configured before execution.
"""
        ),
        code_cell(
            f"""
from pathlib import Path
import json
import os
import pandas as pd
import subprocess
import sys
from IPython.display import HTML, Image, display


def find_refactor_root(start: Path) -> Path:
    current = start.resolve()
    for candidate in [current] + list(current.parents):
        if (candidate / "pyproject.toml").exists() and (candidate / "scripts" / "run_full_pipeline.py").exists():
            return candidate
    raise FileNotFoundError("Could not find REFACTOR root")


ROOT = find_refactor_root(Path.cwd())
TARGET_YAML = ROOT / "{target_yaml}"
TARGET_DIR = TARGET_YAML.parent
TARGET_PREP_DIR = TARGET_DIR / "scripts"
TARGET_VIZ_DIR = TARGET_DIR / "inputs" / "receptor" / "viz"
PREP_BUNDLE = TARGET_PREP_DIR / "prepare_structure_inputs.sh"
CENTER_NAME = "all_atoms"
SMILES_CSV = None  # e.g. ROOT / "targets/{target_id}/compound_sets/example_smiles.csv"
RMSD_THRESHOLD_ANGSTROM = 2.0
TOP_N_POSES = 1
VINA_SEED = 42

# Preparation-tool configuration.
# In the Docker image these values are populated from ENV automatically.
CHIMERAX_BIN = os.environ.get("CHIMERAX_BIN", "chimerax")
MGLTOOLS_PYTHONSH = os.environ.get(
    "MGLTOOLS_PYTHONSH",
    "/opt/mgltools_x86_64Linux2_1.5.7/bin/pythonsh",
)
PREPARE_RECEPTOR4 = os.environ.get(
    "PREPARE_RECEPTOR4",
    "/opt/mgltools_x86_64Linux2_1.5.7/MGLToolsPckgs/AutoDockTools/Utilities24/prepare_receptor4.py",
)
PREPARE_LIGAND4 = os.environ.get(
    "PREPARE_LIGAND4",
    "/opt/mgltools_x86_64Linux2_1.5.7/MGLToolsPckgs/AutoDockTools/Utilities24/prepare_ligand4.py",
)

print("ROOT:", ROOT)
print("TARGET_YAML:", TARGET_YAML)
print("TARGET_DIR:", TARGET_DIR)
print("CENTER_NAME:", CENTER_NAME)
print("RMSD_THRESHOLD_ANGSTROM:", RMSD_THRESHOLD_ANGSTROM)
print("TOP_N_POSES:", TOP_N_POSES)
print("VINA_SEED:", VINA_SEED)
print("CHIMERAX_BIN:", CHIMERAX_BIN)
print("MGLTOOLS_PYTHONSH:", MGLTOOLS_PYTHONSH)


def run_command(cmd, cwd=None, env=None):
    completed = subprocess.run(
        cmd,
        cwd=str(cwd) if cwd is not None else None,
        env=env,
        capture_output=True,
        text=True,
    )
    if completed.stdout:
        print("STDOUT:\\n" + completed.stdout)
    if completed.stderr:
        print("STDERR:\\n" + completed.stderr)
    if completed.returncode != 0:
        raise RuntimeError(
            f"Command failed with exit code {{completed.returncode}}: {{' '.join(str(x) for x in cmd)}}"
        )
    return completed


def run_json_command(cmd, cwd=None, env=None):
    completed = run_command(cmd, cwd=cwd, env=env)
    try:
        return json.loads(completed.stdout)
    except json.JSONDecodeError as exc:
        raise RuntimeError(
            "Command succeeded but did not return valid JSON. "
            f"Raw stdout was:\\n{{completed.stdout}}"
        ) from exc
"""
        ),
        markdown_cell(
            """
## 0. Target-Local Structure Preparation and Figure Generation

This optional section integrates target-local ChimeraX and MGLTools scripts stored directly under `targets/<target_id>/`.
Use it when you want the notebook to regenerate the docking-focused receptor fragment, the crystallographic reference ligand, the docking-ready PDBQT files, and the publication figure directly inside the target directory.
If the canonical files already exist under `inputs/`, you can skip this section.
"""
        ),
        code_cell(
            """
prep_files = [
    TARGET_PREP_DIR / "prepare_structure_inputs.sh",
    TARGET_PREP_DIR / "prepare_receptor.sh",
    TARGET_PREP_DIR / "prepare_ligand.sh",
    TARGET_VIZ_DIR / "prepare_target_protein_for_docking.cxc",
    TARGET_VIZ_DIR / "draw_protein_for_docking.cxc",
    TARGET_VIZ_DIR / "prepare_ligand_protein_for_docking.cxc",
]
for path in prep_files:
    print(f"{path.relative_to(ROOT)} :: exists={path.exists()}")
"""
        ),
        code_cell(
            """
prep_env = os.environ.copy()
prep_env.update(
    {
        "CHIMERAX_BIN": CHIMERAX_BIN,
        "MGLTOOLS_PYTHONSH": MGLTOOLS_PYTHONSH,
        "PREPARE_RECEPTOR4": PREPARE_RECEPTOR4,
        "PREPARE_LIGAND4": PREPARE_LIGAND4,
    }
)
run_command(["bash", str(PREP_BUNDLE)], cwd=TARGET_DIR, env=prep_env)
"""
        ),
        code_cell(prep_outputs_code),
    ]

    if include_prolif:
        cells.extend(
            [
                markdown_cell(
                    """
## 1. Receptor Preparation and Validation

This step cleans the receptor PDB used for ProLIF, checks the docking receptor PDBQT, and verifies that the ProLIF-ready receptor contains explicit hydrogens.
"""
                ),
                code_cell(
                    """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "prepare_and_check_receptor.py"),
    "--target",
    str(TARGET_YAML),
    "--json",
]
prepare_report = run_json_command(cmd)
prepare_report
"""
                ),
            ]
        )

    gridbox_section_number = 2 if include_prolif else 1
    preflight_section_number = 3 if include_prolif else 2
    redocking_section_number = 4 if include_prolif else 3
    reference_prolif_section_number = 5 if include_prolif else None
    batch_section_number = 6 if include_prolif else 4
    notes_section_number = 8 if include_prolif else 5
    prolif_section_number = 7 if include_prolif else None

    cells.extend(
        [
            markdown_cell(
                f"""
## {gridbox_section_number}. Grid Box Definition

Generate Vina-compatible gridbox configuration files from the crystallographic reference ligand.
"""
            ),
            code_cell(
                """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "gridbox.py"),
    "--target",
    str(TARGET_YAML),
    "--json",
]
gridbox_report = run_json_command(cmd)
gridbox_report
"""
            ),
            markdown_cell(
                f"""
## {preflight_section_number}. Preflight Validation Before Docking

Run this lightweight check before redocking and batch docking.
It validates the target manifest, required receptor and ligand files, external tools, and the selected gridbox center.
"""
            ),
            code_cell(
                """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "preflight_validate_target.py"),
    "--target",
    str(TARGET_YAML),
    "--center",
    CENTER_NAME,
    "--require-gridbox",
    "--json",
]
preflight_docking_report = run_json_command(cmd)
preflight_docking_report
"""
            ),
            markdown_cell(
                f"""
## {redocking_section_number}. Redocking Validation

The crystallographic reference ligand is converted to SDF, prepared for docking, docked back into the receptor, exported to SDF, and compared to the crystal pose by heavy-atom best RMSD.
The validation report explicitly returns `passed: true/false` based on the selected RMSD threshold and can evaluate the top-ranked pose only or the best pose within the top `N`.
"""
            ),
            code_cell(
                """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "validate_redocking.py"),
    "--target",
    str(TARGET_YAML),
    "--center",
    CENTER_NAME,
    "--rmsd-threshold",
    str(RMSD_THRESHOLD_ANGSTROM),
    "--top-n-poses",
    str(TOP_N_POSES),
    "--vina-seed",
    str(VINA_SEED),
    "--json",
]
redocking_report = run_json_command(cmd)
redocking_report
"""
            ),
            code_cell(
                """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "render_redocking_figure.py"),
    "--target",
    str(TARGET_YAML),
    "--center",
    CENTER_NAME,
    "--json",
]
redocking_figure_report = run_json_command(cmd)
redocking_figure_report
"""
            ),
            code_cell(
                """
redocking_png = Path(redocking_figure_report["figure_png"])
print("Redocking figure:", redocking_png)
if redocking_png.exists():
    display(Image(filename=str(redocking_png)))
else:
    print("Figure was not created.")
"""
            ),
        ]
    )

    if include_prolif and reference_prolif_section_number is not None:
        cells.extend(
            [
                markdown_cell(
                    f"""
## {reference_prolif_section_number}. Reference Ligand ProLIF Analysis

Prepare the docking-focused receptor fragment and the crystallographic reference ligand for ProLIF, then compute a reference interaction fingerprint and HTML ligand-network visualization.
"""
                ),
                code_cell(
                    """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "prepare_and_check_receptor.py"),
    "--target",
    str(TARGET_YAML),
    "--json",
]
prolif_receptor_report = run_json_command(cmd)
prolif_receptor_report
"""
                ),
                code_cell(
                    """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "prepare_reference_ligand_for_prolif.py"),
    "--target",
    str(TARGET_YAML),
    "--json",
]
reference_ligand_prep_report = run_json_command(cmd)
reference_ligand_prep_report
"""
                ),
                code_cell(
                    """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "analyze_reference_ligand_prolif.py"),
    "--target",
    str(TARGET_YAML),
    "--json",
]
reference_ligand_prolif_report = run_json_command(cmd)
reference_ligand_prolif_report
"""
                ),
                code_cell(
                    """
reference_table = Path(reference_ligand_prolif_report["interaction_table_csv"])
reference_table_long = Path(
    reference_ligand_prolif_report.get("interaction_table_long_csv", reference_table)
)
reference_network = reference_ligand_prolif_report.get("interaction_network_html")
if reference_table_long.exists() and reference_table_long != reference_table:
    display(pd.read_csv(reference_table_long))
else:
    raw_table = pd.read_csv(reference_table, header=[0, 1, 2], index_col=0)
    if 0 in raw_table.index:
        row = raw_table.loc[0]
    else:
        row = raw_table.iloc[0]
    interaction_rows = []
    for column, value in row.items():
        if pd.isna(value) or float(value) == 0:
            continue
        interaction_rows.append(
            {
                "ligand": column[0],
                "protein": column[1],
                "interaction": column[2],
                "count": int(value) if float(value).is_integer() else float(value),
            }
        )
    display(pd.DataFrame(interaction_rows))
print("Interaction count:", reference_ligand_prolif_report.get("interaction_count"))
print("Interactions:", ", ".join(reference_ligand_prolif_report.get("interactions", [])) or "None detected")
if reference_network:
    display(HTML(Path(reference_network).read_text(encoding="utf-8")))
else:
    print("No HTML network was created.")
"""
                ),
            ]
        )

    cells.extend(
        [
            markdown_cell(
                f"""
## {batch_section_number}. Batch Docking Execution

Provide a SMILES CSV with `name,smiles` columns. If `SMILES_CSV` remains `None`, the target default from `target.yaml` is used.
"""
            ),
            code_cell(
                """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "preflight_validate_target.py"),
    "--target",
    str(TARGET_YAML),
    "--center",
    CENTER_NAME,
    "--require-gridbox",
    "--require-compounds",
    "--json",
]
if SMILES_CSV is not None:
    cmd.extend(["--smiles-csv", str(SMILES_CSV)])
preflight_batch_report = run_json_command(cmd)
preflight_batch_report
"""
            ),
            code_cell(
                """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "batch_docking_pipeline.py"),
    "--target",
    str(TARGET_YAML),
    "--center",
    CENTER_NAME,
    "--json",
]
if SMILES_CSV is not None:
    cmd.extend(["--smiles-csv", str(SMILES_CSV)])
batch_report = run_json_command(cmd)
batch_report
"""
            ),
        ]
    )

    if include_prolif and prolif_section_number is not None:
        cells.extend(
            [
                markdown_cell(
                    f"""
## {prolif_section_number}. ProLIF Interaction Analysis

This step collects the best SDF pose for each successfully docked ligand and computes a ProLIF interaction table plus an HTML interaction network.
"""
                ),
                code_cell(
                    """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "preflight_validate_target.py"),
    "--target",
    str(TARGET_YAML),
    "--center",
    CENTER_NAME,
    "--require-batch-outputs",
    "--json",
]
preflight_prolif_report = run_json_command(cmd)
preflight_prolif_report
"""
                ),
                code_cell(
                    """
cmd = [
    sys.executable,
    str(ROOT / "scripts" / "prolif_analysis.py"),
    "--target",
    str(TARGET_YAML),
    "--center",
    CENTER_NAME,
    "--json",
]
prolif_report = run_json_command(cmd)
prolif_report
"""
                ),
            ]
        )

    cells.append(
        markdown_cell(
            f"""
## {notes_section_number}. Notes for Publication

- Record the exact target manifest used in supplementary information.
- Record whether target-local preparation scripts were used to regenerate receptor and ligand inputs.
- Archive the generated `artifacts/` directory together with the compound set CSV used for docking.
- If you use ChimeraX-generated figures in the manuscript, keep the corresponding `.cxc` scripts under `targets/<target_id>/inputs/receptor/viz/`.
"""
        )
    )

    return {
        "cells": cells,
        "metadata": {
            "kernelspec": {
                "display_name": "Python 3",
                "language": "python",
                "name": "python3",
            },
            "language_info": {
                "name": "python",
                "version": "3.10",
            },
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate a target-specific notebook template for the refactored docking workflow")
    parser.add_argument("--target-id", required=True, help="Target identifier used in the notebook title")
    parser.add_argument(
        "--target-yaml",
        required=True,
        help="Target manifest path relative to REFACTOR/, for example targets/6DK1/target.yaml",
    )
    parser.add_argument("--output", type=Path, required=True, help="Output notebook path")
    parser.add_argument(
        "--disable-prolif",
        action="store_true",
        help="Generate a notebook without ProLIF preparation and analysis sections",
    )
    args = parser.parse_args()

    notebook = build_notebook(args.target_yaml, args.target_id, include_prolif=not args.disable_prolif)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(notebook, indent=2), encoding="utf-8")
    print(args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
