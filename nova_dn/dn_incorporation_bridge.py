"""Three-valued composition bridge between NMD incorporation gating and oligomeric DN math.

Combines three independent mechanistic legs with full provenance:
    1. Translation / NMD leg (`nova_dn.nmd_incorporation_gate`):
       Determines whether a variant is expected to yield a translated mutant
       polypeptide (vs. mRNA degradation via NMD or loss of translation
       initiation via `start_loss`).
    2. Folding & assembly stability leg (caller-supplied, default UNKNOWN):
       Determines whether a translated mutant subunit actually folds and
       survives long enough to enter a macromolecular complex. Because
       translation alone does not imply assembly stability—for example,
       phenylalanine hydroxylase (PAH) is a homotetramer whose missense
       variants predominantly misfold and are degraded before tetramer
       assembly, producing recessive loss of function rather than dominant-
       negative poisoning—this bridge NEVER assumes stability by default.
    3. Oligomeric stoichiometry leg (`nova_dn.oligomeric_state`):
       Provides the assembly order `n` and stoichiometric amplification
       `(1 - 0.5 * damage) ** n` versus ordinary heterozygous loss of
       function `1 - 0.5 * damage`.

Three-valued incorporation contract:
    - `INCORPORATES`:
        Translation is permitted by the NMD gate AND explicit folding/assembly
        evidence confirms `subunit_survives_folding=True`. Stoichiometric
        amplification is applied when `oligomer_order >= 2`.
    - `DOES_NOT_INCORPORATE`:
        Either translation is vetoed by the NMD/initiation gate OR explicit
        stability evidence reports `subunit_survives_folding=False`. Ordinary
        loss-of-function residual (`1 - 0.5 * damage`) is returned and
        amplification is withheld.
    - `UNKNOWN_STABILITY`:
        Translation is permitted by the NMD gate, but folding/assembly
        stability is unknown (`folding_stability_known=False`). The bridge
        defaults conservatively to ordinary loss-of-function residual
        (`1 - 0.5 * damage`), explicitly flagging that stoichiometric DN
        amplification was withheld and why.

Every result retains the full NMD gate outcome, stability state, oligomeric
order, theoretical ceiling (`potential_dn_residual`), and deciding leg so
downstream callers always see which mechanistic evidence drove the output.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional

from .nmd_incorporation_gate import (
    IncorporationGateResult,
    TranscriptExonStructure,
    evaluate_nmd_incorporation_gate,
)
from .oligomeric_state import (
    OligomericState,
    amplified_residual,
    dn_amplification,
)


class IncorporationStatus(str, Enum):
    """Three-valued incorporation contract separating translation from folding stability."""

    INCORPORATES = "incorporates"
    DOES_NOT_INCORPORATE = "does_not_incorporate"
    UNKNOWN_STABILITY = "unknown_stability"


@dataclass
class DNIncorporationAmplificationResult:
    """Full-provenance result combining NMD gating, stability status, and oligomer math."""

    reported_residual: float
    ordinary_lof_residual: float
    potential_dn_residual: Optional[float]
    potential_amplification_ratio: Optional[float]
    damage: float

    incorporation_status: IncorporationStatus
    amplification_applied: bool
    amplification_withheld: bool
    amplification_withheld_reason: Optional[str]
    deciding_leg: str

    # Leg 1: Translation / NMD provenance
    nmd_gate: IncorporationGateResult

    # Leg 2: Folding / assembly stability provenance
    folding_stability_known: bool
    subunit_survives_folding: Optional[bool]

    # Leg 3: Oligomeric stoichiometry provenance
    oligomer_order: Optional[int]
    oligomer_known: bool
    oligomer_self_assembles: Optional[bool] = None
    oligomer_order_is_stated: Optional[bool] = None
    oligomer_description: Optional[str] = None

    caveats: List[str] = field(default_factory=list)
    explanation: str = ""

    def to_dict(self) -> Dict[str, Any]:
        payload = asdict(self)
        payload["incorporation_status"] = self.incorporation_status.value
        return payload


def evaluate_dn_incorporation_amplification(
    damage: float,
    *,
    variant: Optional[str] = None,
    variant_type: Optional[str] = None,
    aa_position: Optional[int] = None,
    protein_length: Optional[int] = None,
    cds_pos_nt: Optional[int] = None,
    exon_structure: Optional[TranscriptExonStructure] = None,
    nmd_gate: Optional[IncorporationGateResult] = None,
    oligomeric_state: Optional[OligomericState] = None,
    oligomer_order: Optional[int] = None,
    folding_stability_known: bool = False,
    subunit_survives_folding: Optional[bool] = None,
) -> DNIncorporationAmplificationResult:
    """Combine NMD translation gating, folding-stability status, and oligomeric order.

    Args:
        damage: Variant subunit damage in [0.0, 1.0] (0 = harmless, 1 = dead subunit).
        variant: Optional HGVS protein string (used if `nmd_gate` is not precomputed).
        variant_type: Optional explicit consequence label.
        aa_position: Optional 1-based amino-acid position.
        protein_length: Optional wild-type protein length in amino acids.
        cds_pos_nt: Optional 1-based CDS nucleotide coordinate of the PTC.
        exon_structure: Optional `TranscriptExonStructure` for exon-aware NMD evaluation.
        nmd_gate: Optional precomputed `IncorporationGateResult`.
        oligomeric_state: Optional `OligomericState` from `nova_dn.oligomeric_state`.
        oligomer_order: Optional explicit stoichiometry override (e.g., 2 for COL1A1 chains
            in the heterotrimeric type I collagen triple helix).
        folding_stability_known: Whether experimental/structural evidence establishes whether
            the mutant polypeptide folds and survives to assemble (default False).
        subunit_survives_folding: Required boolean when `folding_stability_known=True`;
            must remain None when `folding_stability_known=False`.

    Returns:
        `DNIncorporationAmplificationResult` with full per-leg provenance and conservative
        default behavior whenever stability or oligomeric order is unknown.
    """
    # Enforce explicit stability contract (never silently coerce stability assumptions)
    if folding_stability_known and subunit_survives_folding is None:
        raise ValueError(
            "subunit_survives_folding must be explicitly True or False when "
            "folding_stability_known=True."
        )
    if not folding_stability_known and subunit_survives_folding is not None:
        raise ValueError(
            "Set folding_stability_known=True explicitly when supplying "
            "subunit_survives_folding."
        )

    clamped_damage = max(0.0, min(float(damage), 1.0))

    # Leg 1: Translation / NMD gate
    gate = nmd_gate or evaluate_nmd_incorporation_gate(
        variant=variant,
        variant_type=variant_type,
        aa_position=aa_position,
        protein_length=protein_length,
        cds_pos_nt=cds_pos_nt,
        exon_structure=exon_structure,
    )

    # Leg 3: Oligomeric state / stoichiometry
    effective_order: Optional[int]
    oligomer_known: bool
    oligomer_self_assembles: Optional[bool] = None
    oligomer_order_is_stated: Optional[bool] = None
    oligomer_description: Optional[str] = None

    if oligomer_order is not None:
        if int(oligomer_order) < 1:
            raise ValueError("oligomer_order must be >= 1 when specified.")
        effective_order = int(oligomer_order)
        oligomer_known = True
        oligomer_order_is_stated = True
        oligomer_description = f"explicit oligomer_order={effective_order}"
        if oligomeric_state is not None:
            oligomer_self_assembles = oligomeric_state.self_assembles
            oligomer_description = (
                f"explicit oligomer_order={effective_order} "
                f"(source state: {oligomeric_state.describe()})"
            )
    elif oligomeric_state is not None:
        effective_order = oligomeric_state.dn_capable_order
        oligomer_known = oligomeric_state.known
        oligomer_self_assembles = oligomeric_state.self_assembles
        oligomer_order_is_stated = oligomeric_state.order_is_stated
        oligomer_description = oligomeric_state.describe()
    else:
        effective_order = None
        oligomer_known = False
        oligomer_description = "oligomeric state not provided (UNKNOWN)"

    # Baseline heterozygous LOF residual and theoretical DN ceiling (when order >= 2)
    ordinary_lof = amplified_residual(clamped_damage, effective_order, incorporated=False)
    has_multimer_order = effective_order is not None and effective_order >= 2
    potential_dn = (
        amplified_residual(clamped_damage, effective_order, incorporated=True)
        if has_multimer_order
        else None
    )
    potential_ratio = dn_amplification(clamped_damage, effective_order) if has_multimer_order else None

    caveats: List[str] = list(gate.caveats)

    # Determine three-valued incorporation status from Leg 1 + Leg 2
    if not gate.incorporation_possible:
        status = IncorporationStatus.DOES_NOT_INCORPORATE
        deciding_leg = "nmd_translation_gate"
    elif folding_stability_known:
        if subunit_survives_folding:
            status = IncorporationStatus.INCORPORATES
            deciding_leg = "folding_stability_evidence"
        else:
            status = IncorporationStatus.DOES_NOT_INCORPORATE
            deciding_leg = "folding_stability_evidence"
    else:
        status = IncorporationStatus.UNKNOWN_STABILITY
        deciding_leg = "folding_stability_unknown_conservative_default"

    # Decide conservative reported residual and withheld flags
    if status == IncorporationStatus.INCORPORATES:
        if has_multimer_order:
            reported = potential_dn
            assert reported is not None
            amplification_applied = True
            amplification_withheld = False
            withheld_reason = None
            if oligomeric_state is not None and not oligomeric_state.self_assembles and oligomer_order is None:
                caveats.append(
                    "Oligomeric order comes from hetero-assembly annotation rather than "
                    "confirmed homo-assembly; verify how many slots this gene fills."
                )
            if oligomer_order_is_stated is False:
                caveats.append(
                    "Assembly order was inferred as a floor of 2 from unsized homo-oligomer annotation."
                )
            explanation = (
                f"Translation permitted ({gate.rule_triggered}) and folding stability confirmed; "
                f"applied order-{effective_order} stoichiometric amplification: residual "
                f"{reported:.4f} vs ordinary LOF {ordinary_lof:.4f}."
            )
        else:
            reported = ordinary_lof
            amplification_applied = False
            amplification_withheld = False
            if not oligomer_known:
                deciding_leg = "oligomeric_state_unknown"
                withheld_reason = "oligomeric_state_unknown"
                caveats.append(
                    "Oligomeric state is UNKNOWN; returning ordinary LOF residual without amplification."
                )
                explanation = (
                    f"Incorporation supported, but oligomeric order is unknown; "
                    f"reporting ordinary LOF residual ({reported:.4f})."
                )
            else:
                deciding_leg = "monomer_no_amplification"
                withheld_reason = "monomer_no_amplification"
                explanation = (
                    f"Monomeric protein (order=1) has no stoichiometric amplification; "
                    f"reporting ordinary LOF residual ({reported:.4f})."
                )

    elif status == IncorporationStatus.DOES_NOT_INCORPORATE:
        reported = ordinary_lof
        amplification_applied = False
        amplification_withheld = has_multimer_order
        if not gate.incorporation_possible:
            withheld_reason = "translation_vetoed_by_nmd_gate" if has_multimer_order else None
            explanation = (
                f"Subunit does not incorporate ({gate.rule_triggered}); "
                f"stoichiometric amplification withheld -> ordinary LOF residual ({reported:.4f})."
            )
        else:
            withheld_reason = "subunit_misfolds_or_degraded" if has_multimer_order else None
            explanation = (
                "Translation is permitted, but explicit stability evidence indicates the mutant "
                "subunit misfolds or is degraded before assembly; stoichiometric amplification "
                f"withheld -> ordinary LOF residual ({reported:.4f})."
            )

    else:  # IncorporationStatus.UNKNOWN_STABILITY
        reported = ordinary_lof
        amplification_applied = False
        if has_multimer_order:
            amplification_withheld = True
            withheld_reason = "folding_stability_unknown"
            caveats.append(
                "Folding/assembly stability is unknown (folding_stability_known=False): "
                "a translated mutant subunit may still misfold and be degraded before complex "
                "assembly (e.g., PAH homotetramer variants causing recessive PKU). "
                f"Order-{effective_order} DN amplification (ceiling {potential_dn:.4f}) was "
                f"withheld; ordinary LOF residual ({reported:.4f}) is reported conservatively."
            )
            explanation = (
                f"Translation permitted ({gate.rule_triggered}), but folding/assembly stability "
                f"is UNKNOWN; order-{effective_order} amplification withheld conservatively -> "
                f"ordinary LOF residual ({reported:.4f}; theoretical ceiling if incorporated: "
                f"{potential_dn:.4f})."
            )
        else:
            amplification_withheld = False
            withheld_reason = (
                "oligomeric_state_unknown" if not oligomer_known else "monomer_no_amplification"
            )
            if not oligomer_known:
                caveats.append(
                    "Both folding stability and oligomeric order are unknown; "
                    "reporting ordinary LOF residual conservatively."
                )
            explanation = (
                f"Translation permitted ({gate.rule_triggered}), stability unknown, and "
                f"no multimer order >= 2 established ({withheld_reason}); "
                f"reporting ordinary LOF residual ({reported:.4f})."
            )

    return DNIncorporationAmplificationResult(
        reported_residual=reported,
        ordinary_lof_residual=ordinary_lof,
        potential_dn_residual=potential_dn,
        potential_amplification_ratio=potential_ratio,
        damage=clamped_damage,
        incorporation_status=status,
        amplification_applied=amplification_applied,
        amplification_withheld=amplification_withheld,
        amplification_withheld_reason=withheld_reason,
        deciding_leg=deciding_leg,
        nmd_gate=gate,
        folding_stability_known=folding_stability_known,
        subunit_survives_folding=subunit_survives_folding,
        oligomer_order=effective_order,
        oligomer_known=oligomer_known,
        oligomer_self_assembles=oligomer_self_assembles,
        oligomer_order_is_stated=oligomer_order_is_stated,
        oligomer_description=oligomer_description,
        caveats=caveats,
        explanation=explanation,
    )
