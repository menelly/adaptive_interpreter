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
    MechanismStatus, FunctionalDirection, DominanceBehavior, EvidenceBasis, Tracked, Resolution,
)

# residues whose loss of a small side chain is a structural "corpse" when buried/in a helix
_HELIX_BREAKER = "P"  # proline


def first_pass(loc, wt, mut, *, multimer_available=False):
    """
    Honest first-pass functional routing over a Localization.
    Returns a dict of {status, direction, dominance, evidence, confidence, reason, unresolved[]}.
    Conservative: it will say UNRESOLVED rather than guess a direction it can't support yet.
    """
    out = {
        "status": MechanismStatus.UNRESOLVED_INSUFFICIENT_CONTEXT,
        "direction": FunctionalDirection.UNRESOLVED,
        "dominance": DominanceBehavior.UNRESOLVED,
        "evidence": EvidenceBasis.PRINCIPLED_PREDICTION,
        "confidence": 0.0,
        "reason": "",
        "unresolved": [],
    }
    if not loc.numbering_ok:
        out["reason"] = "numbering guard failed — wrong substrate"
        out["unresolved"].append("residue_identity")
        return out

    # ---- corpse check (loss signature) ----
    # helix-breaking proline, or a charge buried in the core: legible destabilization → LOF
    helical_domain = any(k in (loc.domain or "").lower() for k in ("coiled", "helic"))
    proline_into_structure = (mut == _HELIX_BREAKER and loc.burial in ("buried", "intermediate"))
    if proline_into_structure:
        out.update(status=MechanismStatus.DETECTED_PERTURBATION,
                   direction=FunctionalDirection.LOSS,
                   reason="proline introduced into folded/helical region → backbone break → loss corpse",
                   confidence=0.7)
        return out

    # ---- benign exit: nothing engaged, conservative, no corpse ----
    if loc.burial == "surface" and not loc.charge_neighbors and not loc.cys_neighbors:
        out.update(status=MechanismStatus.NO_DETECTED_PERTURBATION,
                   reason="surface, conservative environment, no functional element engaged",
                   confidence=0.5)
        return out

    # ---- altered-function basin: perturbation present, but is there a corpse? ----
    # deep buried core + non-radical change = stability axis only; if the change is mild it's
    # tolerated (collagen V1374M). Radical buried change = corpse → LOF.
    if loc.burial == "buried":
        out.update(status=MechanismStatus.DETECTED_PERTURBATION,
                   reason="buried-core change — stability axis; magnitude depends on ΔΔG (not yet computed)",
                   confidence=0.3)
        out["unresolved"].append("ddG_magnitude")
        return out

    # exposed / intermediate + engaged (charge/cys/site) but no corpse → the altered-function basin.
    # Direction (DN vs GOF) needs to know if the perturbed element is OUTPUT vs REGULATION —
    # which usually needs the multimer/regulatory annotation. Honest UNRESOLVED, flagged.
    out.update(status=MechanismStatus.DETECTED_PERTURBATION,
               reason="functional-surface perturbation, no destabilization corpse → ALTERED FUNCTION "
                      "(DN vs GAIN), but the perturbed element (output vs regulation) is not resolvable "
                      "from the monomer",
               confidence=0.4)
    out["unresolved"].append("assembly_or_regulatory_element (needs multimer / regulatory annotation)")
    return out
