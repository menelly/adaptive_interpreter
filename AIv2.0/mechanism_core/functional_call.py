"""
Step 3 — the functional call. The decision tree from 2026-06-18.

The day's synthesis (Ren's leap: "the sign I can't read IS the sign"):

    Does the variant DESTABILIZE the fold / destroy a site?  (a legible "loss corpse")
    ├─ YES → simple LOF (degraded; recessive-leaning)            [HEXA; STAT1 prolines in a helix]
    └─ NO, but it perturbs a functional element → ALTERED FUNCTION
         ├─ perturbs the OUTPUT machinery (catalysis / DNA-binding / assembly)
         │     → loss-that-still-assembles → DN if multimeric    [ATP5F1A salt bridges; collagen p^n]
         └─ perturbs the protein's OWN REGULATION (off-switch / brake / autoinhibition)
               → GAIN                                            [STAT1 coiled-coil; STAT3 R382W/V637M]
       (perturbs nothing engaged → no_detected_perturbation)     [STAT1 Q63R; STAT3 V461L]

Key discipline:
  * Stability is MAGNITUDE, not DIRECTION. A big destabilization → loss. A perturbation in a
    functional region WITHOUT a destabilization corpse → altered function (the gain/DN basin).
  * "buried in the monomer" = core = stability axis; "exposed" = candidate assembly interface
    = function axis. Distinguishing DN (output) from GOF (regulation) needs to know WHICH
    element is perturbed — which often needs the multimer/regulatory annotation we may lack.
  * When the deciding property is missing, return UNRESOLVED with a stated reason — never bluff
    a sign. (Collagen taught us: confident-wrong is worse than honest-unresolved.)

This module is the documented skeleton + an honest first-pass router over a Localization.
The corpse-magnitude (ΔΔG) and engagement scoring are the next build; until then it routes to
the honest status and flags what it could not resolve.
"""
from mechanism_core.schema import (
    MechanismStatus, FunctionalDirection, DominanceBehavior, EvidenceBasis,
)
from mechanism_core import ddg_heuristic

_HELIX_BREAKER = "P"


def first_pass(loc, wt, mut, *, multimer_available=False):
    """
    Honest first-pass functional routing over a Localization. Returns a dict including
    `effect_basin` ∈ {loss_corpse, altered_function, no_detected_perturbation, unresolved}
    and `ddg_heuristic` (pseudo-kcal/mol, LOW confidence). The invention: "perturbed + no corpse
    + engaged" is a FIRST-CLASS state (the DN/GOF basin); the engine says UNRESOLVED rather than
    guess a sign it cannot support (collagen taught us why).
    """
    out = {
        "status": MechanismStatus.UNRESOLVED_INSUFFICIENT_CONTEXT,
        "effect_basin": "unresolved",
        "direction": FunctionalDirection.UNRESOLVED,
        "dominance": DominanceBehavior.UNRESOLVED,
        "evidence": EvidenceBasis.PRINCIPLED_PREDICTION,
        "confidence": 0.0,
        "ddg_heuristic": None,
        "reason": "",
        "unresolved": [],
    }
    if not loc.numbering_ok:
        out["reason"] = "numbering guard failed — wrong substrate"
        out["unresolved"].append("residue_identity")
        return out

    helical = any(k in (loc.domain or "").lower() for k in ("coiled", "helic"))
    near_site = (loc.near_site_angstrom is not None and loc.near_site_angstrom <= 8.0)
    salt_bridge = wt in "RKHDE" and any(len(c) >= 4 and c[3] <= 3.4 for c in loc.charge_neighbors)
    engaged = bool(loc.domains) and (near_site or salt_bridge or bool(loc.cys_neighbors)
                                     or loc.exposed_interface_candidate or helical)

    # proline into a folded/helical region: a backbone loss-corpse the side-chain ΔΔG underrates
    if mut == _HELIX_BREAKER and loc.burial in ("buried", "intermediate"):
        out.update(status=MechanismStatus.DETECTED_PERTURBATION, effect_basin="loss_corpse",
                   direction=FunctionalDirection.LOSS, confidence=0.65,
                   reason="proline into a folded/" + ("helical " if helical else "") +
                          "region → backbone break → loss corpse")
        return out

    ddg, terms = ddg_heuristic.estimate(wt, mut, loc.burial, loc.charge_neighbors, helical=helical)
    out["ddg_heuristic"] = ddg
    tdesc = "; ".join(terms) if terms else "no destabilizing term"

    if ddg >= ddg_heuristic.DESTABILIZING:
        out.update(status=MechanismStatus.DETECTED_PERTURBATION, effect_basin="loss_corpse",
                   direction=FunctionalDirection.LOSS, confidence=0.55,
                   reason=f"heuristic ΔΔG≈{ddg} kcal/mol ({tdesc}) → destabilizing loss corpse")
        out["unresolved"].append("ddG is heuristic — confirm with FoldX/ThermoMPNN")
        if loc.burial == "buried":
            out["unresolved"].append("core_vs_functional_cleft")
        return out

    if ddg <= ddg_heuristic.TOLERATED:
        if engaged:
            out.update(status=MechanismStatus.DETECTED_PERTURBATION, effect_basin="altered_function",
                       confidence=0.4,
                       reason=f"heuristic ΔΔG≈{ddg} (stability barely touched) but in an engaged region "
                              f"→ ALTERED FUNCTION (DN vs GAIN), not destabilization")
            out["unresolved"].append("assembly_or_regulatory_element"
                                     + ("" if multimer_available else " (no multimer model)"))
            return out
        out.update(status=MechanismStatus.NO_DETECTED_PERTURBATION,
                   effect_basin="no_detected_perturbation", confidence=0.5,
                   reason=f"heuristic ΔΔG≈{ddg} (tolerated) + no functional element engaged")
        return out

    # borderline ΔΔG — a real engine would decide loss-vs-tolerated
    out.update(status=MechanismStatus.DETECTED_PERTURBATION,
               effect_basin="altered_function" if engaged else "unresolved", confidence=0.35,
               reason=f"heuristic ΔΔG≈{ddg} borderline ({tdesc}); a real ΔΔG would decide loss-vs-tolerated")
    out["unresolved"].append("borderline_ddG — confirm with FoldX/ThermoMPNN")
    if engaged:
        out["unresolved"].append("assembly_or_regulatory_element")
    return out
