"""Locate a local AlphaFold model by UniProt accession (the human AF DB staged on disk)."""
from pathlib import Path

AF_DIRS = [
    "/mnt/arcana/alphafold_human/structures",
    "/mnt/Arcana/alphafold_human/structures",
]


def model_path(acc):
    """Return a Path to the best local AlphaFold monomer model for `acc`, or None."""
    for d in AF_DIRS:
        dd = Path(d)
        if not dd.exists():
            continue
        for ver in ("v4", "v3", "v2", "v1"):
            for ext in (".pdb.gz", ".pdb", ".cif.gz"):
                p = dd / f"AF-{acc}-F1-model_{ver}{ext}"
                if p.exists():
                    return p
    return None


# TODO (the property ATP5F1A + collagen both needed, and a monomer cannot provide):
# multimer/assembly-interface ingestion — AlphaFold-Multimer or an RCSB complex — so the
# functional axis can tell "buried core (stability)" from "assembly interface (function)".
def multimer_path(acc):
    return None
