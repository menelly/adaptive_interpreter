"""
Heuristic ΔΔG — a fast, conservation-FREE, structure-weighted estimate of fold destabilization.

NOT a substitute for FoldX/Rosetta/ThermoMPNN — it is a physics-flavored sanity baseline that
un-sticks the "buried-core, magnitude?" fork using only properties we already compute (burial,
the substitution, the local charge environment). No evolutionary/conservation signal enters, so
it does not breach the mechanism firewall. Output is pseudo-kcal/mol with LOW confidence.

Terms (all burial-weighted where a core effect):
  * core incompatibility — burying a polar/charged residue (or a Pro) where a nonpolar core wants
    packing costs energy; nonpolar->nonpolar (V->L, V->M) is ~free.
  * volume change — a buried cavity (mutant smaller) or clash (bigger) destabilizes.
  * buried charge introduced — extra desolvation penalty for a charge shoved into the core.
  * lost salt bridge — WT is charged and has a TIGHT opposite-charge neighbor that the mutant kills.
"""
# residue volumes (A^3)
_VOL = {"G":60,"A":89,"S":89,"C":109,"D":111,"P":113,"N":114,"T":116,"E":138,"V":140,
        "Q":144,"H":153,"M":163,"I":167,"L":167,"K":169,"R":173,"F":190,"Y":194,"W":228}
# "cost to bury": nonpolar core-compatible = 0; rising for polar/charged; Pro is a backbone problem
_CORE = {"A":0,"V":0,"I":0,"L":0,"M":0,"F":0,"C":0,"W":0,"Y":0.5,"G":1.0,
         "S":1.5,"T":1.5,"N":2.0,"Q":2.0,"H":2.0,"P":2.5,"D":3.5,"E":3.5,"K":3.5,"R":3.5}
_BURIAL_FRAC = {"buried": 1.0, "intermediate": 0.5, "surface": 0.15}
_CHARGED = set("DEKR")


def estimate(wt, mut, burial_class, charge_neighbors, helical=False):
    """Return (ddg_pseudo_kcal_per_mol, [term_notes]). Heuristic; LOW confidence by construction."""
    if wt == mut:
        return 0.0, []
    b = _BURIAL_FRAC.get(burial_class, 0.4)
    terms = []
    ddg = 0.0

    core = b * max(0.0, _CORE.get(mut, 1.0) - _CORE.get(wt, 1.0))
    if core > 0.05:
        ddg += core; terms.append(f"core-incompat +{core:.1f}")

    # cavity (mutant smaller) vs clash (mutant bigger): a clash costs more (Nova). Keeps
    # conservative buried swaps (V->L, V->M) safely below the 'tolerated' line.
    dv = _VOL.get(mut, 140) - _VOL.get(wt, 140)
    vol = b * (0.020 if dv > 0 else 0.012) * abs(dv)
    if vol > 0.05:
        ddg += vol; terms.append(("clash" if dv > 0 else "cavity") + f" +{vol:.1f}")

    # proline in a helix is BACKBONE geometry, not ordinary core incompatibility (Nova)
    if mut == "P" and helical:
        p = b * 1.5; ddg += p; terms.append(f"proline-in-helix +{p:.1f}")

    if mut in _CHARGED and wt not in _CHARGED:
        c = 1.5 * b; ddg += c; terms.append(f"buried-charge +{c:.1f}")

    if wt in _CHARGED:
        wt_sign = "-" if wt in "DE" else "+"
        tight_opp = [c for c in charge_neighbors
                     if len(c) >= 4 and c[3] <= 3.6 and c[2] != wt_sign]
        # mutant kills the bridge if it loses the charge or flips sign
        kills = mut not in _CHARGED or ((mut in "DE") != (wt in "DE"))
        if tight_opp and kills:
            sb = 1.8 * len(tight_opp); ddg += sb
            terms.append(f"lost-salt-bridge x{len(tight_opp)} +{sb:.1f}")

    return round(ddg, 2), terms


# rough interpretation thresholds (pseudo-kcal/mol); ordering is more trustworthy than the number
DESTABILIZING = 3.0   # >= this → likely a loss corpse
TOLERATED = 1.5       # <= this → stability barely touched
