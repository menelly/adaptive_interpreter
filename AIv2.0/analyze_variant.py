#!/usr/bin/env python3
"""
Analyze a variant end-to-end: localize (structure + annotation) → first-pass functional call.
This is the permanent replacement for the throwaway bash. Mechanism-only; no proxies.

Usage:
    python3 analyze_variant.py STAT1   P42224 R382W
    python3 analyze_variant.py STAT1   P42224 Arg70Pro
    python3 analyze_variant.py ATP5F1A P25705 R207H
    python3 analyze_variant.py COL1A1  P02452 V1374M
"""
import sys
import re
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mechanism_core.localize import localize
from mechanism_core import functional_call

_3to1 = {"Ala":"A","Arg":"R","Asn":"N","Asp":"D","Cys":"C","Gln":"Q","Glu":"E","Gly":"G",
         "His":"H","Ile":"I","Leu":"L","Lys":"K","Met":"M","Phe":"F","Pro":"P","Ser":"S",
         "Thr":"T","Trp":"W","Tyr":"Y","Val":"V"}


def parse_variant(v):
    m = re.match(r"^([A-Z])(\d+)([A-Z])$", v)
    if m:
        return m.group(1), int(m.group(2)), m.group(3)
    m = re.match(r"^([A-Za-z]{3})(\d+)([A-Za-z]{3})$", v)
    if m:
        try:
            return _3to1[m.group(1).capitalize()], int(m.group(2)), _3to1[m.group(3).capitalize()]
        except KeyError as e:
            raise SystemExit(f"unknown amino-acid code in {v!r}: {e}") from e
    raise SystemExit(f"can't parse variant {v!r} (use R382W or Arg382Trp)")


def analyze(gene, acc, var, multimer=False):
    wt, pos, mut = parse_variant(var)
    loc = localize(gene, acc, pos, wt)
    print(f"=== {gene} {wt}{pos}{mut}  ({acc}) ===")
    print(f"  numbering guard: {'OK' if loc.numbering_ok else 'FAILED'}  (observed {loc.observed_aa})")
    if not loc.numbering_ok:
        for n in loc.notes:
            print("   !", n)
        return loc, None
    print(f"  domains         : {' / '.join(loc.domains) or '(none annotated)'}")
    print(f"  burial / pLDDT  : {loc.burial} / {loc.plddt}   exposed_interface_candidate={loc.exposed_interface_candidate}")
    cn = ", ".join(f"{a}{n}{s}@{dist}Å" for n, a, s, dist in loc.charge_neighbors) or "-"
    print(f"  charge neighbors: {cn}")
    print(f"  cys neighbors   : {loc.cys_neighbors or '-'}   nearest annotated site: {loc.near_site_angstrom}Å")
    for n in loc.notes:
        print("   note:", n)
    call = functional_call.first_pass(loc, wt, mut, multimer_available=multimer)
    print(f"  --> {call['status'].value} | basin={call['effect_basin']} | "
          f"direction={call['direction'].value} | conf={call['confidence']}")
    print(f"      {call['reason']}")
    if call["unresolved"]:
        print(f"      UNRESOLVED: {', '.join(call['unresolved'])}")
    return loc, call


if __name__ == "__main__":
    multimer = "--multimer" in sys.argv
    args = [a for a in sys.argv[1:] if a != "--multimer"]
    if len(args) < 3:
        raise SystemExit(__doc__)
    analyze(args[0], args[1], args[2], multimer=multimer)
