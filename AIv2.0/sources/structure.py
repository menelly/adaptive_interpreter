"""
AIv2.0 — reusable structural analysis.

This is the permanent home of the burial / pLDDT / charge-environment math we kept
re-deriving in throwaway bash all day. Load an AlphaFold (or any) PDB once, then query
per-residue properties. Single-chain; contig naming is irrelevant.

    from sources.structure import ProteinStructure
    from sources.alphafold import model_path
    s = ProteinStructure(model_path("P42224"))          # STAT1
    s.burial_class(382), s.plddt(382), s.charge_environment(382)

Caveat baked in (the lesson): high contact-number = buried IN THE MONOMER = core =
*stability* axis. Low contact-number = exposed = a *candidate assembly interface* =
the *function* axis. `is_exposed()` is therefore "could be an interface", not "is one";
confirming a real interface needs the multimer (see sources.alphafold.multimer TODO).
"""
from __future__ import annotations
import gzip, math, statistics
from dataclasses import dataclass, field
from pathlib import Path

BACKBONE = {"N", "CA", "C", "O", "OXT"}
ACIDIC = {"ASP", "GLU"}
BASIC = {"ARG", "LYS", "HIS"}


@dataclass
class Residue:
    num: int
    aa: str                      # 3-letter
    atoms: list = field(default_factory=list)   # (name, x, y, z, bfactor)


class ProteinStructure:
    def __init__(self, pdb_path):
        if pdb_path is None:
            raise FileNotFoundError("no structure path given")
        self.path = Path(pdb_path)
        self.res: dict[int, Residue] = {}
        self._cn: dict[tuple, int] = {}
        self._pct = None
        self._load()

    def _load(self):
        op = gzip.open if str(self.path).endswith(".gz") else open
        with op(self.path, "rt") as fh:
            for L in fh:
                if not L.startswith("ATOM"):
                    continue
                nm = L[12:16].strip(); aa = L[17:20].strip(); rs = int(L[22:26])
                el = (L[76:78].strip() or nm[0])
                if el == "H":
                    continue
                self.res.setdefault(rs, Residue(rs, aa)).atoms.append(
                    (nm, float(L[30:38]), float(L[38:46]), float(L[46:54]), float(L[60:66])))
        if not self.res:
            raise ValueError(f"no ATOM records parsed from {self.path}")

    # ---- geometry ----
    @staticmethod
    def _atom_distance(a, b):
        """Euclidean distance between two atoms stored as (name, x, y, z, bfactor)."""
        return math.sqrt((a[1]-b[1])**2 + (a[2]-b[2])**2 + (a[3]-b[3])**2)

    def has(self, n): return n in self.res

    def _require(self, n):
        if n not in self.res:
            raise KeyError(f"residue {n} not found in {self.path.name} "
                           f"(isoform/numbering mismatch?)")

    def aa(self, n):
        self._require(n); return self.res[n].aa

    def _heavy(self, n):
        self._require(n); return self.res[n].atoms

    def _side(self, n):
        self._require(n)
        sc = [a for a in self.res[n].atoms if a[0] not in BACKBONE]
        return sc or self.res[n].atoms

    def contact_number(self, n, cutoff=8.0):
        """Heavy atoms of OTHER residues within `cutoff` Å of any heavy atom of n. Burial proxy."""
        key = (n, cutoff)
        if key in self._cn:
            return self._cn[key]
        t = self._heavy(n); c = 0
        for o, r in self.res.items():
            if o == n:
                continue
            for a in r.atoms:
                if any(self._atom_distance(a, x) < cutoff for x in t):
                    c += 1
        self._cn[key] = c
        return c

    def _percentiles(self, sample_cap=400):
        """Burial calibration. For big proteins (MYO7A ~2200 res) calibrate from an evenly
        spaced sample rather than every residue — the quartiles are stable and it's ~Nx faster."""
        if self._pct is None:
            nums = sorted(self.res)
            if len(nums) > sample_cap:
                step = max(1, len(nums) // sample_cap)
                nums = nums[::step]
            allcn = sorted(self.contact_number(n) for n in nums)
            self._pct = (allcn[len(allcn)//4], statistics.median(allcn), allcn[3*len(allcn)//4])
        return self._pct

    def burial_class(self, n):
        p25, _, p75 = self._percentiles()
        cn = self.contact_number(n)
        return "buried" if cn >= p75 else ("surface" if cn <= p25 else "intermediate")

    def is_exposed(self, n):
        """Surface in the monomer → candidate assembly interface (NOT confirmed without multimer)."""
        return self.burial_class(n) == "surface"

    def plddt(self, n):
        a = self._heavy(n)
        return sum(x[4] for x in a) / len(a)

    def charge_environment(self, n, cutoff=4.5):
        """Acidic/basic residues whose sidechain comes within cutoff of n's sidechain.
        Returns (resnum, aa, sign, min_dist_A) — distance matters: ~2.7-3.2 Å is salt-bridge
        geometry, ~4-4.5 Å is merely 'nearby' (different confidence; Nova's note)."""
        sc = self._side(n); out = []
        for o, r in self.res.items():
            if o == n:
                continue
            if r.aa not in ACIDIC and r.aa not in BASIC:
                continue
            so = [a for a in r.atoms if a[0] not in BACKBONE] or r.atoms
            md = min(self._atom_distance(a, x) for a in so for x in sc)
            if md < cutoff:
                out.append((o, r.aa, "-" if r.aa in ACIDIC else "+", round(md, 1)))
        return out

    def near_cys(self, n, cutoff=6.0):
        """Cys residues near n (disulfide context)."""
        sc = self._side(n); out = []
        for o, r in self.res.items():
            if o == n or r.aa != "CYS":
                continue
            so = [a for a in r.atoms if a[0] not in BACKBONE] or r.atoms
            if min(self._atom_distance(a, x) for a in so for x in sc) < cutoff:
                out.append(o)
        return out

    def min_distance_to(self, n, targets):
        t = self._heavy(n); best = float("inf")
        for tr in targets:
            if tr not in self.res or tr == n:
                continue
            for a in self._heavy(tr):
                for x in t:
                    best = min(best, self._atom_distance(a, x))
        return best
