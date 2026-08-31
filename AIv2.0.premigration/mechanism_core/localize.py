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
    domain: str = ""                      # innermost architecture feature (display convenience)
    domains: list = field(default_factory=list)   # ALL matching (Chain + domain + motif may each matter)
    burial: str = "unresolved"            # buried | intermediate | surface | unresolved
    plddt: float = 0.0
    charge_neighbors: list = field(default_factory=list)   # (resnum, aa, sign)
    cys_neighbors: list = field(default_factory=list)
    near_site_angstrom: Optional[float] = None
    exposed_interface_candidate: bool = False   # surface in monomer => *could* be an interface
    notes: list = field(default_factory=list)


def localize(gene, acc, pos, wt, structure=None):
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
            loc.domains.append(ft["desc"] or ft["type"])
    if loc.domains:
        loc.domain = loc.domains[-1]   # innermost, for display/quick checks

    sites = uniprot.features(acc, uniprot.FUNCTIONAL_SITE_TYPES)
    if structure is not None:
        s = structure                       # batch: load once, reuse across all variants
    else:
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
        targets = []
        for x in sites:                       # expand site RANGES, not just start (Nova's bug catch)
            targets.extend(range(x["start"], x["end"] + 1))
        loc.near_site_angstrom = round(s.min_distance_to(pos, targets), 1)
    return loc
