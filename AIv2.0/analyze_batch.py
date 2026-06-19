#!/usr/bin/env python3
"""
Run the v2 framework over a whole missense TSV (one gene) — loads the structure ONCE.
Tabulates effect_basin x clinical_sig so we can SEE how the framework separates pathogenic
from benign on a real gene. Mechanism-only; the clinical_sig column is the held-out key.

Usage:
    python3 analyze_batch.py ../inputs_missense_only/BMPR2_input.tsv BMPR2 Q13873
"""
import sys
import re
import csv
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sources.alphafold import model_path
from sources.structure import ProteinStructure
from mechanism_core.localize import localize
from mechanism_core import functional_call

_3to1 = {"Ala":"A","Arg":"R","Asn":"N","Asp":"D","Cys":"C","Gln":"Q","Glu":"E","Gly":"G",
         "His":"H","Ile":"I","Leu":"L","Lys":"K","Met":"M","Phe":"F","Pro":"P","Ser":"S",
         "Thr":"T","Trp":"W","Tyr":"Y","Val":"V"}
BASINS = ["loss_corpse", "altered_function", "unresolved", "no_detected_perturbation"]


def parse_hgvs_p(s):
    s = s.strip().replace("p.", "")
    m = re.match(r"^([A-Z])(\d+)([A-Z])$", s)
    if m:
        return m.group(1), int(m.group(2)), m.group(3)
    m = re.match(r"^([A-Za-z]{3})(\d+)([A-Za-z]{3})$", s)
    if m and m.group(1).capitalize() in _3to1 and m.group(3).capitalize() in _3to1:
        return _3to1[m.group(1).capitalize()], int(m.group(2)), _3to1[m.group(3).capitalize()]
    return None


def norm_sig(s):
    s = (s or "").lower()
    has_p = "pathogenic" in s
    has_b = "benign" in s
    if "conflict" in s:
        return "conflicting"
    if has_p and not has_b:
        return "pathogenic"
    if has_b and not has_p:
        return "benign"
    if "uncertain" in s or "vus" in s:
        return "vus"
    return "other"


def main():
    tsv, gene, acc = sys.argv[1], sys.argv[2], sys.argv[3]
    mp = model_path(acc)
    if not mp:
        raise SystemExit(f"no local AlphaFold model for {acc}")
    print(f"loading {gene} ({acc}) structure {mp.name} ...", flush=True)
    s = ProteinStructure(mp)
    s._percentiles()    # warm burial calibration once
    print(f"  {len(s.res)} residues; calibrating burial done", flush=True)

    table = defaultdict(Counter)   # clinical_sig -> Counter(effect_basin)
    n = skipped = guard = 0
    with open(tsv) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            pv = parse_hgvs_p(row.get("hgvs_p", ""))
            if not pv:
                skipped += 1
                continue
            wt, pos, mut = pv
            loc = localize(gene, acc, pos, wt, structure=s)
            if not loc.numbering_ok:
                guard += 1
                continue
            call = functional_call.first_pass(loc, wt, mut)
            table[norm_sig(row.get("clinical_sig", ""))][call["effect_basin"]] += 1
            n += 1
            if n % 200 == 0:
                print(f"  ...{n} scored", flush=True)

    print(f"\n=== {gene}: {n} scored | {skipped} unparseable | {guard} numbering-guard-halts ===\n")
    hdr = f"{'clinical_sig':13}" + "".join(f"{b:>20}" for b in BASINS) + f"{'n':>7}"
    print(hdr)
    print("-" * len(hdr))
    for sig in ("pathogenic", "benign", "vus", "conflicting", "other"):
        if sig in table:
            c = table[sig]
            tot = sum(c.values())
            cells = "".join(f"{c.get(b,0):>20}" for b in BASINS)
            print(f"{sig:13}{cells}{tot:>7}")
    # the headline ratio: of variants the engine gives a non-unresolved call, does pathogenic
    # enrich in loss_corpse/altered and benign in no_detected_perturbation?
    print("\n  (loss_corpse + altered_function = 'flagged'; no_detected_perturbation = 'cleared')")


if __name__ == "__main__":
    main()
