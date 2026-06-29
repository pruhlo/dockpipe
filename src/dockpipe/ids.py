from __future__ import annotations

import hashlib
import re


def smiles_to_id(smiles: str, prefix: str = "lig") -> str:
    digest = hashlib.sha1(smiles.encode("utf-8")).hexdigest()[:10]
    return f"{prefix}_{digest}"


def safe_name(name: str, max_len: int = 64) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", name.strip())
    return cleaned[:max_len] or "ligand"
