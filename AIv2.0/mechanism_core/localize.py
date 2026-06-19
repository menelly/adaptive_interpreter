"""
Step 1 — localize a variant on structure + annotation.

Consumes sources (structure, alphafold, uniprot). Does NOT import population_context
(CI-enforced). First thing it does is run the numbering guard; if the residue identity
doesn't match the gene, it HALTS rather than analyze the wrong substrate.
"""
from dataclasses import dataclass, field
from typing import Optional

from sources import alphafold, uniprot
from sources.structure import ProteinStructure


@dataclass
class Localization:
    gene: str
    acc: str
    pos: int
    wt: str
    numbering_ok: bool
    observed_aa: Optional[str]
    domain: str = ""
    burial: str = "unresolved"            # buried | intermediate | surface | unresolved
    plddt: float = 0.0
    charge_neighbors: list = field(default_factory=list)   # (resnum, aa, sign)
    cys_neighbors: list = field(default_factory=list)
    near_site_angstrom: Optional[float] = None
    exposed_interface_candidate: bool = False   # surface in monomer => *could* be an interface
    notes: list = field(default_factory=list)


def localize(gene, acc, pos, wt):
    ok, obs = uniprot.verify_residue(acc, pos, wt)
    loc = Localization(gene, acc, pos, wt, ok, obs)
    if not ok:
        loc.notes.append(
            f"NUMBERING GUARD FAILED: position {pos} is {obs!r} in {acc}, expected {wt!r}. "
            f"Likely wrong gene/isoform/numbering — halting before analyzing the wrong residue."
        )
        return loc

    for ft in uniprot.features(acc, uniprot.ARCHITECTURE_TYPES):
        if ft["start"] <= pos <= ft["end"]:
            loc.domain = ft["desc"] or ft["type"]   # innermost wins (features are nested outer->inner)

    sites = uniprot.features(acc, uniprot.FUNCTIONAL_SITE_TYPES)
    mp = alphafold.model_path(acc)
    if not mp:
        loc.notes.append(f"no local AlphaFold model for {acc} — structural fields unresolved")
        return loc

    s = ProteinStructure(mp)
    if not s.has(pos):
        loc.notes.append(f"residue {pos} absent from model")
        return loc
    loc.burial = s.burial_class(pos)
    loc.plddt = round(s.plddt(pos), 1)
    loc.charge_neighbors = s.charge_environment(pos)
    loc.cys_neighbors = s.near_cys(pos)
    loc.exposed_interface_candidate = s.is_exposed(pos)
    if sites:
        loc.near_site_angstrom = round(s.min_distance_to(pos, [x["start"] for x in sites]), 1)
    return loc
