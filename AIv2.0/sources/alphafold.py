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
            for ext in (".pdb.gz", ".pdb", ".cif.gz", ".cif"):
                p = dd / f"AF-{acc}-F1-model_{ver}{ext}"
                if p.exists():
                    return p
    return None


# The property ATP5F1A + collagen + STAT all needed, and a monomer cannot provide:
# the assembly/complex interface — so the functional axis can tell "buried core (stability)"
# from "interface doing function (DN/GOF)". Downstream MUST treat a None here as an explicit
# unresolved state ("assembly_interface_no_multimer_model"), not mere absence (Nova's note).
# Signature anticipates that complexes are not "one accession, one model" — STAT dimers,
# collagen triples, ATP synthase, connexin hexamers all differ.
def multimer_path(acc, partners=None, assembly=None):
    """Return a local multimer/complex model path, or None if unresolved (not yet ingested)."""
    return None
