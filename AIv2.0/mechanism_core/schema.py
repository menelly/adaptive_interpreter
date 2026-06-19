"""
AdaptiveInterpreter 2.0 — mechanism_core schema (the executable epistemology).

This module encodes the RULES before the predictor exists (spec §14.13/§15.7):
  * mechanism_core never emits clinical words (benign/pathogenic/VUS) — §14.2
  * every value carries provenance + a resolution status — §6.6
  * missing data propagates as `unresolved`, never a proxy fallback — §6.6/§15.5
  * dominance behavior is DERIVED output, never a stored gene label — §3.2
  * evidence_status separates validated mechanism from principled extrapolation — §15.4
  * coverage_report makes the Step-0 ceiling visible — §15.3

Hard architectural rule (CI-enforced, tests/test_firewall.py):
  mechanism_core MUST NOT import population_context. Frequency / conservation /
  meta-predictors cannot reach a mechanism call by construction.
"""
from __future__ import annotations
from dataclasses import dataclass, field, asdict
from enum import Enum
from typing import Optional, Any


# ──────────────────────────────────────────────────────────────────────────
# Resolution + provenance — every decisive field knows how sure it is
# ──────────────────────────────────────────────────────────────────────────
class Resolution(str, Enum):
    RESOLVED = "resolved"
    PARTIAL = "partial"
    ORDINAL_ONLY = "ordinal_only"     # ranked but not numerically calibrated
    NOT_APPLICABLE = "not_applicable"
    UNRESOLVED = "unresolved"


@dataclass
class Provenance:
    source: str = "unknown"           # e.g. "AlphaFold-Multimer", "UniProt:subunit", "InterPro"
    detail: str = ""
    confidence: float = 0.0           # 0..1


@dataclass
class Tracked:
    """A value that carries its own resolution status + provenance. value=None when unresolved."""
    value: Any = None
    status: Resolution = Resolution.UNRESOLVED
    provenance: Provenance = field(default_factory=Provenance)

    @classmethod
    def unresolved(cls, why: str = "") -> "Tracked":
        return cls(None, Resolution.UNRESOLVED, Provenance("none", why, 0.0))


@dataclass
class Range:
    """Banded/uncertain quantity. Width is the honesty — never a false point estimate (§15.5)."""
    lo: float
    hi: float
    def width(self) -> float: return self.hi - self.lo
    def midpoint(self) -> float: return (self.lo + self.hi) / 2.0


# ──────────────────────────────────────────────────────────────────────────
# Controlled vocabularies. NOTE: these deliberately contain NO clinical terms.
# ──────────────────────────────────────────────────────────────────────────
class MechanismStatus(str, Enum):          # §14.2 — replaces the banned word "BENIGN"
    NO_DETECTED_PERTURBATION = "no_detected_perturbation"
    DETECTED_PERTURBATION = "detected_perturbation"
    AMBIGUOUS_PERTURBATION = "ambiguous_perturbation"
    UNRESOLVED_INSUFFICIENT_CONTEXT = "unresolved_insufficient_context"


class FunctionalDirection(str, Enum):      # the functional axis (§3.1)
    LOSS = "loss"
    GAIN = "gain"
    NONE = "none"
    MIXED = "mixed"
    UNRESOLVED = "unresolved"


class DominanceBehavior(str, Enum):        # DERIVED only (§3.2) — never an input gene label
    RECESSIVE = "recessive"
    DOMINANT_HI = "dominant_haploinsufficiency"
    DOMINANT_NEGATIVE = "dominant_negative"
    GAIN_DRIVEN = "gain_driven"
    UNRESOLVED = "unresolved"


class EvidenceBasis(str, Enum):            # §15.4 — the small island of validated mechanism
    MECHANISTICALLY_VALIDATED = "mechanistically_validated"
    ARCHITECTURE_VALIDATED = "architecture_validated"
    PRINCIPLED_PREDICTION = "principled_prediction"
    INSUFFICIENT_CONTEXT = "insufficient_context"


class Quaternary(str, Enum):               # the DN gate lives here (§3.4)
    MONOMER = "monomer"
    HOMO_OLIGOMER = "homo_oligomer"
    HETERO_COMPLEX = "hetero_complex"
    POLYMER = "polymer"
    UNRESOLVED = "unresolved"


# Clinical words that must NEVER appear as a mechanism_core output value.
BANNED_CLINICAL_TERMS = (
    "benign", "likely_benign", "pathogenic", "likely_pathogenic",
    "vus", "variant of uncertain significance", "uncertain_significance",
)


# ──────────────────────────────────────────────────────────────────────────
# Core objects (foundation subset — enough to encode the rules + pass tests)
# ──────────────────────────────────────────────────────────────────────────
@dataclass
class Variant:
    gene: str
    hgvs_p: str = ""
    hgvs_c: str = ""
    consequence_class: str = "missense"   # missense|inframe_indel|nonsense|frameshift|splice|synonymous
    genomic: str = ""


@dataclass
class ProteinContext:
    """Step 0 — the decisive, variant-independent object. Coverage of THIS sets the ceiling (§15.1)."""
    gene: str
    molecular_function: Tracked = field(default_factory=Tracked.unresolved)
    quaternary: Tracked = field(default_factory=Tracked.unresolved)         # {state, order_n, obligate} — DN gate
    regulatory_role: Tracked = field(default_factory=Tracked.unresolved)    # sets transfer steepness
    transfer: Tracked = field(default_factory=Tracked.unresolved)           # ordinal first (§14.5)
    tissue_demand: Tracked = field(default_factory=Tracked.unresolved)      # sets tolerance height
    domains: list = field(default_factory=list)
    functional_sites: list = field(default_factory=list)
    structure_refs: list = field(default_factory=list)


@dataclass
class CoverageReport:
    """§15.3 — first-class output; stops a dossier from sounding equally confident on thin air."""
    decisive_fields: dict = field(default_factory=dict)   # field -> Resolution value
    resolved_fraction: float = 0.0
    routing_confidence: str = "insufficient"              # high|moderate|low|insufficient
    ceiling_note: str = ""

    @classmethod
    def from_context(cls, ctx: ProteinContext) -> "CoverageReport":
        decisive = {
            "molecular_function": ctx.molecular_function.status.value,
            "quaternary": ctx.quaternary.status.value,
            "regulatory_role": ctx.regulatory_role.status.value,
            "transfer": ctx.transfer.status.value,
            "tissue_demand": ctx.tissue_demand.status.value,
        }
        resolved = sum(1 for v in decisive.values()
                       if v in (Resolution.RESOLVED.value, Resolution.PARTIAL.value, Resolution.ORDINAL_ONLY.value))
        frac = resolved / len(decisive)
        conf = ("high" if frac >= 0.8 else "moderate" if frac >= 0.5 else "low" if frac > 0 else "insufficient")
        worst = [k for k, v in decisive.items() if v == Resolution.UNRESOLVED.value]
        return cls(decisive, round(frac, 3), conf, "missing: " + ", ".join(worst) if worst else "")


@dataclass
class Dossier:
    """Output — a mechanistic dossier, never a label (§8). Mechanism fields are clinical-word-free."""
    genotype: dict
    mechanism_status: MechanismStatus = MechanismStatus.UNRESOLVED_INSUFFICIENT_CONTEXT
    functional_direction: FunctionalDirection = FunctionalDirection.UNRESOLVED
    residual_capacity: Optional[Range] = None
    dn_potential: Tracked = field(default_factory=Tracked.unresolved)       # bool|unresolved (never forced y/n) §14.8
    dominance_behavior: DominanceBehavior = DominanceBehavior.UNRESOLVED    # DERIVED
    evidence_status: EvidenceBasis = EvidenceBasis.INSUFFICIENT_CONTEXT
    coverage: CoverageReport = field(default_factory=CoverageReport)
    explanation: str = ""
    dominant_uncertainty: str = ""
    confidence: float = 0.0


# ──────────────────────────────────────────────────────────────────────────
# Runtime guard — the banned-word rule, executable (§14.12 first gate)
# ──────────────────────────────────────────────────────────────────────────
def assert_mechanism_clean(obj: Any, _path: str = "dossier") -> None:
    """Raise if any clinical label leaks into a mechanism_core output value. Recurses dicts/lists/dataclasses."""
    if hasattr(obj, "__dataclass_fields__"):
        obj = asdict(obj)
    if isinstance(obj, dict):
        for k, v in obj.items():
            assert_mechanism_clean(v, f"{_path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            assert_mechanism_clean(v, f"{_path}[{i}]")
    elif isinstance(obj, str):
        low = obj.lower()
        for term in BANNED_CLINICAL_TERMS:
            # word-ish containment; the enums are designed to never contain these
            if term in low:
                raise AssertionError(
                    f"clinical term {term!r} leaked into mechanism output at {_path} (value={obj!r}). "
                    f"mechanism_core speaks mechanism, not clinical labels (spec §14.2/§14.12)."
                )
