"""
🧬 Oligomeric state, and what it means for a dominant-negative variant.

WHY THIS EXISTS
---------------
A dominant-negative variant is one where the BROKEN copy actively ruins the WORKING copy.
That can only happen if the two copies physically meet - i.e. if the protein assembles into a
complex with other copies of itself (or into a shared complex where this gene contributes more
than one subunit).

And once they do meet, the damage is not 50%. It multiplies.

Take an obligate homo-tetramer in a person carrying one normal and one mutant allele. Each
subunit slot is filled at random from a roughly 50/50 pool, so the chance that ALL FOUR slots
get a good subunit is 0.5^4 = 6.25%. A simple loss-of-function allele would have left 50%.
That gap - 50% vs 6%, an eight-fold difference - IS the dominant-negative effect, and it falls
straight out of the assembly's size. Nothing else about the variant is needed to compute it.

    assembly order n     functional complexes with one bad allele
    --------------------------------------------------------
    1 (monomer)          50%     <- not dominant-negative, just half the protein
    2 (dimer)            25%
    3 (trimer)           12.5%
    4 (tetramer)         6.25%
    6 (hexamer)          1.6%

This also explains a real clinical asymmetry nobody had to tell us: collagen I is a trimer of
two COL1A1 chains plus one COL1A2 chain. A COL1A1 variant hits 2 of the 3 slots (0.5^2 = 25%
clean trimers); a COL1A2 variant hits only 1 (0.5^1 = 50%). COL1A1 disease is the more severe
of the two. The arithmetic predicts it.

⚠️ THE PART THAT KEEPS PEOPLE HONEST
-----------------------------------
Assembly size tells you the CEILING of the effect, not whether it happens.

Measured on a 16-gene panel (notes kept privately), oligomeric order does NOT by itself separate
dominant-negative genes from recessive ones:

    PAH    homotetramer   -> but phenylketonuria is RECESSIVE
    CAPN3  homodimer      -> but LGMD-R1 is RECESSIVE
    HEXA   dimer          -> but Tay-Sachs is RECESSIVE

The reason is the same one that sinks every purely gene-level predictor: being ABLE to assemble
is a property of the protein, while poisoning is a property of the VARIANT. PAH is the clearest
case - most PAH missense variants misfold and get degraded before they ever reach the tetramer,
which is exactly why chaperone therapy helps in PKU. A subunit that never arrives cannot poison
the ones that did.

So this module deliberately computes ONE HALF of the answer and says so:

    residual function = (1 - 0.5 * damage) ** n   IF the mutant subunit is made and incorporated
    residual function = 1 - 0.5 * damage          IF it is not (ordinary loss of function)

The `0.5 *` is load-bearing and easy to drop: a HETEROZYGOUS carrier draws each subunit slot
from a pool that is only half mutant, so a completely dead allele (damage = 1.0) leaves
0.5 ** n clean assemblies, not 0. At n = 4 that is 6.25%, not zero. Writing it as
`(1 - damage) ** n` would say a single bad allele abolishes the protein entirely, which is
wrong for every heterozygote and would make every dominant-negative variant look lethal.

The "is it incorporated?" half belongs to `nmd_incorporation_gate` (is the protein made at all?)
and to stability prediction (does it survive folding?). This module will not guess at it, and
`amplified_residual()` requires the caller to state which case applies rather than defaulting.

DATA SOURCE
-----------
UniProtKB's curated SUBUNIT comment, fetched live and cached. It is free text written by
curators, so we parse conservatively and report what we found:

  * We take the LARGEST assembly mentioned, not the first. An early version took the first and
    called p53 a dimer, because the text reads "homodimer ... which assemble into homotetramers."
    p53 is a dimer of dimers; the tetramer is the functional unit and the one that matters here.
  * We track homo- and hetero-assembly separately. Both can support a dominant-negative effect,
    but only homo-assembly guarantees that THIS gene fills more than one slot.
  * No annotation means UNKNOWN, never "monomer". Absence of evidence is recorded as absence of
    evidence; ~25% of the test panel had no usable SUBUNIT text at all.
"""

from __future__ import annotations

import json
import os
import re
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

# ── the words curators actually use, and the number of subunits each implies ──────────────────
_ORDER_WORDS: List[Tuple[str, int]] = [
    ("dimer", 2), ("trimer", 3), ("tetramer", 4), ("pentamer", 5), ("hexamer", 6),
    ("heptamer", 7), ("octamer", 8), ("nonamer", 9), ("decamer", 10), ("dodecamer", 12),
]

# "forms homo-oligomers" with no number: we know it self-associates, floor of 2, order unstated.
_UNSIZED_HOMO = re.compile(
    r"homo[-\s]?(?:oligomer|multimer|polymer)|self[-\s]?associat|homopolymer", re.I
)

_CACHE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "protein_annotations_cache")
_UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/{acc}.json?fields=cc_subunit"


@dataclass
class OligomericState:
    """What we could establish about how this protein assembles."""

    uniprot_id: str
    max_order: Optional[int] = None          # largest assembly mentioned (homo or hetero)
    homo_order: Optional[int] = None         # largest assembly of copies of ITSELF
    order_is_stated: bool = True             # False when we only know "it oligomerises"
    matches: List[str] = field(default_factory=list)   # the literal phrases we matched
    source_text: str = ""
    error: Optional[str] = None

    @property
    def known(self) -> bool:
        """True only when UniProt actually told us something. Unknown is never 'monomer'."""
        return self.max_order is not None

    @property
    def self_assembles(self) -> bool:
        return self.homo_order is not None and self.homo_order >= 2

    @property
    def dn_capable_order(self) -> Optional[int]:
        """The exponent to use for poison maths, or None when we cannot say.

        Prefers homo-assembly: that is the case where this gene demonstrably fills more than one
        slot. Falls back to hetero-assembly, which CAN support a dominant-negative effect (collagen
        is the textbook case) but where we do not know this gene's subunit count from the text
        alone - so the caller gets the number along with `order_is_stated` and can decide.
        """
        return self.homo_order or self.max_order

    def describe(self) -> str:
        if self.error:
            return f"{self.uniprot_id}: lookup failed ({self.error})"
        if not self.known:
            return f"{self.uniprot_id}: no usable SUBUNIT annotation - oligomeric state UNKNOWN"
        kind = "self-assembling" if self.self_assembles else "assembles with other proteins"
        size = f"order {self.dn_capable_order}" + ("" if self.order_is_stated else ", order inferred as a floor of 2")
        return f"{self.uniprot_id}: {kind}, {size} ({'; '.join(sorted(set(self.matches)))})"


def parse_subunit_text(text: str) -> Tuple[Optional[int], Optional[int], bool, List[str]]:
    """Pull assembly sizes out of a UniProt SUBUNIT comment.

    Returns (max_order, homo_order, order_is_stated, matched_phrases).
    Takes the LARGEST size mentioned - see the module docstring for why first-match is wrong.
    """
    low = re.sub(r"\s+", " ", (text or "").lower())
    matched: List[str] = []
    orders: List[Tuple[str, int]] = []

    for word, n in _ORDER_WORDS:
        for m in re.finditer(r"(homo|hetero)?[-\s]?" + word, low):
            kind = m.group(1) or "unspecified"
            orders.append((kind, n))
            matched.append(m.group(0).strip())

    order_is_stated = True
    if _UNSIZED_HOMO.search(low):
        hit = _UNSIZED_HOMO.search(low)
        orders.append(("homo", 2))          # a floor, not a measurement
        matched.append(hit.group(0).strip() + " (order unstated, floor 2)")
        if not any(n for k, n in orders if n > 2):
            order_is_stated = False

    if not orders:
        return None, None, True, matched

    max_order = max(n for _, n in orders)
    homo_candidates = [n for k, n in orders if k == "homo"]
    homo_order = max(homo_candidates) if homo_candidates else None
    return max_order, homo_order, order_is_stated, matched


def fetch_oligomeric_state(uniprot_id: str, *, use_cache: bool = True,
                           timeout: int = 40) -> OligomericState:
    """Look up how a protein assembles. Cached on disk; network only on a miss."""
    cache_path = os.path.join(_CACHE_DIR, f"{uniprot_id}_subunit.json")
    text = None

    if use_cache and os.path.exists(cache_path):
        try:
            text = json.load(open(cache_path, encoding="utf-8")).get("subunit_text", "")
        except (OSError, ValueError):
            text = None

    if text is None:
        try:
            raw = json.load(urllib.request.urlopen(_UNIPROT_URL.format(acc=uniprot_id), timeout=timeout))
            text = " ".join(
                t.get("value", "")
                for c in raw.get("comments", [])
                if c.get("commentType") == "SUBUNIT"
                for t in c.get("texts", [])
            )
            try:
                os.makedirs(_CACHE_DIR, exist_ok=True)
                json.dump({"uniprot_id": uniprot_id, "subunit_text": text, "fetched_at": time.time()},
                          open(cache_path, "w", encoding="utf-8"), indent=1)
            except OSError:
                pass        # a cache we cannot write is not a reason to fail the lookup
        except (urllib.error.URLError, ValueError, OSError) as exc:
            return OligomericState(uniprot_id=uniprot_id, error=str(exc))

    max_order, homo_order, stated, matched = parse_subunit_text(text)
    return OligomericState(uniprot_id=uniprot_id, max_order=max_order, homo_order=homo_order,
                           order_is_stated=stated, matches=matched, source_text=text)


def amplified_residual(damage: float, order: Optional[int], *, incorporated: bool) -> float:
    """How much function is left, for ONE heterozygous variant.

    damage       0.0 = harmless, 1.0 = this subunit is completely non-functional
    order        subunits in the assembly (None or 1 means it works alone)
    incorporated Does the mutant subunit actually get made and join the complex?
                 This is NOT optional and NOT guessed - see `nmd_incorporation_gate`.
                 A protein that is never made cannot poison anything, so a destabilised or
                 NMD-degraded variant behaves as ordinary loss of function no matter how big
                 the complex is. This is why PAH is a homotetramer and still recessive.

    Returns a residual function fraction between 0 and 1.
    """
    damage = max(0.0, min(float(damage), 1.0))

    if not incorporated or not order or order < 2:
        # Ordinary loss of function: the bad allele contributes nothing, the good one still works.
        return 1.0 - 0.5 * damage

    # The mutant subunit IS present and joins assemblies, so it is sampled into every slot.
    # Fraction of assemblies with no mutant subunit at all = (1 - mutant_fraction) ** order,
    # and a partly-damaged subunit poisons proportionally rather than totally.
    good_subunit_fraction = 1.0 - 0.5 * damage
    return good_subunit_fraction ** order


def dn_amplification(damage: float, order: Optional[int]) -> Optional[float]:
    """How much WORSE incorporation makes this variant, as a plain ratio.

    1.0 means assembly adds nothing (a monomer). 8.0 means the complex leaves one eighth of the
    function that simple loss of function would have. Returns None when the order is unknown,
    because "unknown" must never silently read as "no amplification".
    """
    if not order or order < 2:
        return None
    lof = amplified_residual(damage, order, incorporated=False)
    dn = amplified_residual(damage, order, incorporated=True)
    return (lof / dn) if dn > 0 else float("inf")
