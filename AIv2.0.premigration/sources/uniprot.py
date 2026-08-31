"""
UniProt adapter — cached features + sequence, and the residue-numbering GUARD.

Mechanism-relevant annotation ONLY: sites, topology, subunit/quaternary, domains,
transit/signal peptides. UniProt's conservation/constraint tracks are NEVER pulled here —
those belong in population_context, walled off from the mechanism call.
"""
import json
import urllib.request
from pathlib import Path

CACHE = Path(__file__).resolve().parent.parent / "cache" / "uniprot"

# annotation an interface may legitimately read (no conservation, no frequency)
FUNCTIONAL_SITE_TYPES = ("Active site", "Binding site", "Site")
ARCHITECTURE_TYPES = ("Domain", "Region", "Propeptide", "Signal", "Transit peptide", "Chain", "Motif")


def fetch(acc):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{acc}.json"
    if f.exists():
        return json.loads(f.read_text())
    url = f"https://rest.uniprot.org/uniprotkb/{acc}.json"
    data = json.loads(urllib.request.urlopen(url, timeout=30).read().decode())
    tmp = f.with_suffix(".json.tmp")     # atomic-ish: a failed fetch never leaves corrupt cache
    tmp.write_text(json.dumps(data))
    tmp.replace(f)
    return data


def sequence(acc):
    return fetch(acc)["sequence"]["value"]


def verify_residue(acc, pos, expected_aa):
    """
    The numbering / gene guard. The COL5A1-vs-COL1A1 typo proved why this is load-bearing:
    the same residue number means opposite domains in paralogs, and a confident answer on
    the wrong substrate is the worst failure mode. Returns (ok: bool, actual_aa: str|None).
    """
    seq = sequence(acc)
    actual = seq[pos - 1] if 1 <= pos <= len(seq) else None
    return (actual == expected_aa, actual)


def features(acc, types=None):
    out = []
    for ft in fetch(acc).get("features", []):
        t = ft["type"]
        if types and t not in types:
            continue
        loc = ft.get("location", {})
        start = (loc.get("start") or {}).get("value")
        end = (loc.get("end") or {}).get("value")
        if start is None or end is None:     # UniProt uncertain/unknown positions — skip cleanly
            continue
        out.append({
            "type": t, "start": start, "end": end,
            "desc": ft.get("description", ""),
            "ligand": (ft.get("ligand") or {}).get("name", ""),
        })
    return out
