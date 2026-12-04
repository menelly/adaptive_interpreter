"""NMD-based protein-incorporation gate for dominant-negative (DN) scoring.

Mechanistic principle:
    A dominant-negative (DN) effect requires a mutant polypeptide to be
    synthesized and persist long enough to incorporate into—or sequester
    partners from—a macromolecular assembly. When a premature termination
    codon (PTC: nonsense or frameshift) triggers nonsense-mediated mRNA decay
    (NMD), or when translation initiation is abolished (`start_loss`), no
    mutant protein reaches assembly. Regardless of the gene's normal biology
    (collagen, ion channel, transcription factor, or enzyme), that variant
    cannot act via a dominant-negative mechanism; its mechanism is loss of
    function (LOF).

Biological boundaries respected by this module:
    1. Classic 50–55 nt final-exon-junction NMD rule (Nagy & Maquat 1998;
       Lindeboom et al. 2016): a PTC triggers EJC-dependent NMD when it lies
       more than 55 nt upstream of the last coding exon-exon junction. PTCs
       in the final coding exon or within <=55 nt of the final junction escape
       NMD and produce a truncated protein that *can* still act as DN
       (e.g., NOTCH2 exon 34, DVL1 exon 14/15, C-terminal COL1A1 / KCNQ2).
    2. Single-coding-exon genes (e.g., KCNA1, GJB2, FOXG1, SOX2, MC4R):
       no downstream exon-exon junctions exist, so EJC-dependent NMD does not
       trigger; truncations can still yield a stable polypeptide.
    3. Start-proximal NMD escape (Lindeboom et al. 2016): PTCs within the
       first <=150 nt (~50 aa) of the CDS can escape NMD via downstream
       in-frame AUG re-initiation; conservatively not hard-vetoed.
    4. Frameshift stop offset: for variants like `p.Tyr427Ilefs*5`, the actual
       PTC lies at residue `427 + 5 - 1 = 431`, not 427. Frameshifts whose
       shifted stop lies at or beyond the native stop codon are C-terminal
       extensions and escape NMD.
    5. Non-truncating variants (missense, in-frame indels, stop-loss): a
       mutant polypeptide is synthesized; the incorporation gate passes
       (`dn_multiplier = 1.0`).
    6. Conservative fallback when transcript exon structure is absent: only
       internal PTCs safely past the start-proximal zone (`aa > 50`) AND well
       upstream of a conservative C-terminal buffer (`aa < 0.85 * length` AND
       `length - aa > 55`) are predicted to undergo NMD, with explicit caveats
       flagging that single-exon genes and unusually large final exons cannot
       be distinguished without exon coordinates.

Author: Lumen (Gemini 4 Neon), 2026-12-03
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple


# Standard molecular biology thresholds (Nagy & Maquat 1998; Lindeboom et al. 2016)
NMD_LAST_JUNCTION_RULE_NT: int = 55
NMD_START_PROXIMAL_ESCAPE_NT: int = 150
NMD_START_PROXIMAL_ESCAPE_AA: int = 50
# Conservative position-only fallback C-terminal buffer (when exon structure is unknown)
FALLBACK_CTERM_FRACTION_CUTOFF: float = 0.85
FALLBACK_CTERM_MIN_AA_BUFFER: int = 55
# Long internal exon NMD attenuation note threshold (Lindeboom et al. 2016)
LONG_INTERNAL_EXON_NOTE_NT: int = 400

THREE_TO_ONE: Dict[str, str] = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Sec": "U", "Pyl": "O", "Ter": "*", "Stop": "*",
}

_VARIANT_TYPE_ALIASES: Dict[str, str] = {
    "missense": "missense",
    "missense_variant": "missense",
    "nonsynonymous": "missense",
    "nonsense": "nonsense",
    "stop_gained": "nonsense",
    "stop_gain": "nonsense",
    "stopgain": "nonsense",
    "ptc": "nonsense",
    "frameshift": "frameshift",
    "frameshift_variant": "frameshift",
    "frame_shift": "frameshift",
    "fs": "frameshift",
    "start_loss": "start_loss",
    "start_lost": "start_loss",
    "initiator_codon_variant": "start_loss",
    "stop_loss": "stop_loss",
    "stop_lost": "stop_loss",
    "inframe_deletion": "inframe_indel",
    "inframe_insertion": "inframe_indel",
    "inframe_indel": "inframe_indel",
    "in_frame_deletion": "inframe_indel",
    "in_frame_insertion": "inframe_indel",
    "inframe": "inframe_indel",
    "synonymous": "synonymous",
    "synonymous_variant": "synonymous",
    "silent": "synonymous",
    "splice_ptc": "splice_ptc",
    "splice_inframe": "splice_inframe",
}


@dataclass(frozen=True)
class TranscriptExonStructure:
    """Coding exon geometry for exon-aware NMD prediction (1-based CDS nt)."""

    coding_exon_count: int
    cds_length_nt: int
    last_exon_junction_cds_nt: Optional[int] = None
    coding_exon_lengths_nt: Optional[Tuple[int, ...]] = None

    def __post_init__(self) -> None:
        if self.coding_exon_count < 1:
            raise ValueError("coding_exon_count must be >= 1")
        if self.cds_length_nt < 3:
            raise ValueError("cds_length_nt must be >= 3")
        if self.coding_exon_count == 1 and self.last_exon_junction_cds_nt is not None:
            raise ValueError("Single-exon transcript cannot have a last_exon_junction_cds_nt")
        if self.coding_exon_count > 1 and self.last_exon_junction_cds_nt is None:
            raise ValueError("Multi-exon transcript requires last_exon_junction_cds_nt")

    @classmethod
    def from_coding_exon_lengths(cls, exon_lengths_nt: Sequence[int]) -> "TranscriptExonStructure":
        """Build exon structure from ordered 5'->3' coding exon lengths (in nt)."""
        lengths = tuple(int(x) for x in exon_lengths_nt)
        if not lengths or any(x <= 0 for x in lengths):
            raise ValueError("exon_lengths_nt must be a non-empty sequence of positive integers")
        total = sum(lengths)
        last_junction = sum(lengths[:-1]) if len(lengths) > 1 else None
        return cls(
            coding_exon_count=len(lengths),
            cds_length_nt=total,
            last_exon_junction_cds_nt=last_junction,
            coding_exon_lengths_nt=lengths,
        )

    def exon_info_for_cds_nt(self, cds_nt: int) -> Optional[Tuple[int, int]]:
        """Return (1-based exon index, exon length in nt) containing `cds_nt`, if known."""
        if not self.coding_exon_lengths_nt or cds_nt < 1:
            return None
        cursor = 0
        for idx, length in enumerate(self.coding_exon_lengths_nt, start=1):
            cursor += length
            if cds_nt <= cursor:
                return idx, length
        return None


@dataclass(frozen=True)
class ParsedVariantInfo:
    """Normalized variant classification and position extracted from HGVS/type inputs."""

    variant_class: str
    aa_position: Optional[int] = None
    fs_stop_offset: Optional[int] = None
    effective_ptc_aa: Optional[int] = None


@dataclass
class IncorporationGateResult:
    """Structured output of the NMD protein-incorporation gate for DN scoring."""

    variant_class: str
    incorporation_possible: bool
    nmd_predicted: bool
    dn_vetoed: bool
    dn_multiplier: float
    mode: str  # "exon_aware" | "position_fallback" | "variant_class_direct"
    confidence: str  # "high" | "medium" | "low"
    rule_triggered: str
    ptc_aa_position: Optional[int] = None
    ptc_cds_nt: Optional[int] = None
    dist_to_last_junction_nt: Optional[int] = None
    caveats: List[str] = field(default_factory=list)
    explanation: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def normalize_variant_type(variant_type: Optional[str]) -> Optional[str]:
    """Normalize diverse variant consequence labels to canonical gate classes."""
    if not variant_type:
        return None
    key = variant_type.strip().lower().replace("-", "_").replace(" ", "_")
    return _VARIANT_TYPE_ALIASES.get(key)


def parse_variant_for_gate(
    variant: Optional[str] = None,
    variant_type: Optional[str] = None,
    aa_position: Optional[int] = None,
) -> ParsedVariantInfo:
    """Infer variant class and effective PTC amino-acid position from HGVS protein notation."""
    norm_type = normalize_variant_type(variant_type)
    raw = (variant or "").strip()
    body = raw[2:] if raw.startswith("p.") else raw
    if body.startswith("(") and body.endswith(")"):
        body = body[1:-1]

    inferred_class: Optional[str] = None
    parsed_pos: Optional[int] = aa_position
    fs_offset: Optional[int] = None

    if body:
        # 1. Start loss: Met1? / M1? / Met1Val / M1L (strictly position 1!)
        m_start = re.match(r"^(?:Met|M)1(?:\?|(?!Met$|M$)(?:[A-Z][a-z]{2}|[A-Z]))$", body)
        if m_start:
            inferred_class = "start_loss"
            parsed_pos = 1

        # 2. Stop loss: *394Argext*12 / Ter394Argext*12 / *394R
        if inferred_class is None:
            m_stoploss = re.match(r"^(?:\*|Ter)(\d+)(?:[A-Z][a-z]{2}|[A-Z])(?:ext(?:\*|Ter)\d+)?$", body)
            if m_stoploss:
                inferred_class = "stop_loss"
                parsed_pos = int(m_stoploss.group(1))

        # 3. Frameshift: Tyr427Ilefs*5 / Arg100fsTer15 / R100fs*5 / R100fs
        if inferred_class is None:
            m_fs = re.match(
                r"^(?:[A-Z][a-z]{2}|[A-Z])(\d+)(?:[A-Z][a-z]{2}|[A-Z])?fs(?:(?:\*|Ter)(\d+))?$",
                body,
            )
            if m_fs:
                inferred_class = "frameshift"
                parsed_pos = int(m_fs.group(1))
                if m_fs.group(2):
                    fs_offset = int(m_fs.group(2))

        # 4. Nonsense: Arg213Ter / Arg213* / R213* / R213X / Gln577X
        if inferred_class is None:
            m_non = re.match(r"^(?:[A-Z][a-z]{2}|[A-Z])(\d+)(?:Ter|Stop|\*|X)$", body)
            if m_non:
                inferred_class = "nonsense"
                parsed_pos = int(m_non.group(1))

        # 5. Synonymous: Ala359= / A359= / Pro123Pro / P123P
        if inferred_class is None:
            m_syn3 = re.match(r"^([A-Z][a-z]{2})(\d+)(=|[A-Z][a-z]{2})$", body)
            if m_syn3 and (m_syn3.group(3) == "=" or m_syn3.group(1) == m_syn3.group(3)):
                inferred_class = "synonymous"
                parsed_pos = int(m_syn3.group(2))
            else:
                m_syn1 = re.match(r"^([A-Z])(\d+)(=|[A-Z])$", body)
                if m_syn1 and (m_syn1.group(3) == "=" or m_syn1.group(1) == m_syn1.group(3)):
                    inferred_class = "synonymous"
                    parsed_pos = int(m_syn1.group(2))

        # 6. In-frame deletion / insertion / duplication / delins (without fs)
        if inferred_class is None and "fs" not in body:
            m_inframe = re.match(
                r"^(?:[A-Z][a-z]{2}|[A-Z])(\d+)(?:_(?:[A-Z][a-z]{2}|[A-Z])\d+)?(?:del|ins|dup|delins)",
                body,
            )
            if m_inframe:
                inferred_class = "inframe_indel"
                parsed_pos = int(m_inframe.group(1))

        # 7. Missense: R273H / Arg273His
        if inferred_class is None:
            m_mis3 = re.match(r"^([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$", body)
            if m_mis3 and m_mis3.group(1) in THREE_TO_ONE and m_mis3.group(3) in THREE_TO_ONE:
                if m_mis3.group(1) != m_mis3.group(3):
                    inferred_class = "missense"
                    parsed_pos = int(m_mis3.group(2))
            else:
                m_mis1 = re.match(r"^([A-Z])(\d+)([A-Z])$", body)
                if m_mis1 and m_mis1.group(1) != m_mis1.group(3):
                    inferred_class = "missense"
                    parsed_pos = int(m_mis1.group(2))

    # Explicit variant_type takes precedence when supplied, EXCEPT when the variant
    # notation clearly identifies a more specific truncating/initiation consequence
    # (e.g., caller leaves default variant_type='missense' while passing 'p.R213*' or 'p.M1?').
    if norm_type is None:
        final_class = inferred_class or "unknown"
    elif norm_type == "missense" and inferred_class in (
        "nonsense",
        "frameshift",
        "start_loss",
        "stop_loss",
        "inframe_indel",
        "synonymous",
    ):
        final_class = inferred_class
    else:
        final_class = norm_type

    # Explicit aa_position argument overrides parsed position if caller supplied it
    if aa_position is not None:
        parsed_pos = int(aa_position)

    effective_ptc_aa: Optional[int] = None
    if final_class in ("nonsense", "frameshift", "splice_ptc") and parsed_pos is not None:
        if final_class == "frameshift" and fs_offset is not None:
            # HGVS p.Tyr427Ilefs*5 means residue 427 is the 1st shifted aa and
            # the 5th codon (427 + 5 - 1 = 431) is the premature termination codon.
            effective_ptc_aa = parsed_pos + max(fs_offset - 1, 0)
        else:
            effective_ptc_aa = parsed_pos

    return ParsedVariantInfo(
        variant_class=final_class,
        aa_position=parsed_pos,
        fs_stop_offset=fs_offset,
        effective_ptc_aa=effective_ptc_aa,
    )


def evaluate_nmd_incorporation_gate(
    variant: Optional[str] = None,
    *,
    variant_type: Optional[str] = None,
    aa_position: Optional[int] = None,
    protein_length: Optional[int] = None,
    cds_pos_nt: Optional[int] = None,
    exon_structure: Optional[TranscriptExonStructure] = None,
    nmd_junction_rule_nt: int = NMD_LAST_JUNCTION_RULE_NT,
    start_proximal_escape_nt: int = NMD_START_PROXIMAL_ESCAPE_NT,
) -> IncorporationGateResult:
    """Evaluate whether a variant yields a protein capable of DN incorporation.

    Args:
        variant: Optional HGVS protein string (e.g., 'p.Arg213*', 'p.Tyr427Ilefs*5', 'p.R273H').
        variant_type: Optional explicit consequence label ('missense', 'nonsense', 'frameshift', etc.).
        aa_position: Optional 1-based amino acid position (used if `variant` omitted or unparsed).
        protein_length: Full wild-type protein length in amino acids (used for fallback & extension check).
        cds_pos_nt: Optional exact 1-based CDS nucleotide coordinate of the PTC.
        exon_structure: Optional `TranscriptExonStructure` enabling gold-standard exon-aware NMD mode.
        nmd_junction_rule_nt: Distance upstream of final exon-exon junction required for NMD (default 55 nt).
        start_proximal_escape_nt: Distance from CDS start where re-initiation can rescue NMD (default 150 nt).

    Returns:
        `IncorporationGateResult` specifying whether protein incorporation is
        possible, whether NMD is predicted, and the resulting `dn_multiplier`
        (`0.0` when DN is mechanistically vetoed; `1.0` otherwise).
    """
    parsed = parse_variant_for_gate(variant=variant, variant_type=variant_type, aa_position=aa_position)
    vclass = parsed.variant_class

    # 1. Non-truncating protein-present classes: mutant polypeptide is made -> gate passes
    if vclass in ("missense", "inframe_indel", "stop_loss", "splice_inframe"):
        return IncorporationGateResult(
            variant_class=vclass,
            incorporation_possible=True,
            nmd_predicted=False,
            dn_vetoed=False,
            dn_multiplier=1.0,
            mode="variant_class_direct",
            confidence="high",
            rule_triggered="protein_present_non_truncating",
            ptc_aa_position=None,
            ptc_cds_nt=None,
            explanation=(
                f"{vclass} variant produces a mutant polypeptide that can enter assembly; "
                "protein-incorporation gate does not veto DN."
            ),
        )

    # 2. Synonymous: no amino-acid change -> cannot poison complex
    if vclass == "synonymous":
        return IncorporationGateResult(
            variant_class=vclass,
            incorporation_possible=False,
            nmd_predicted=False,
            dn_vetoed=True,
            dn_multiplier=0.0,
            mode="variant_class_direct",
            confidence="high",
            rule_triggered="synonymous_no_change",
            explanation="Synonymous variant produces wild-type protein; dominant-negative vetoed.",
        )

    # 3. Start-codon loss: translation initiation abolished (not NMD, but no full-length protein)
    if vclass == "start_loss":
        return IncorporationGateResult(
            variant_class=vclass,
            incorporation_possible=False,
            nmd_predicted=False,
            dn_vetoed=True,
            dn_multiplier=0.0,
            mode="variant_class_direct",
            confidence="high",
            rule_triggered="start_loss_no_initiation",
            ptc_aa_position=1,
            ptc_cds_nt=1,
            caveats=[
                "Start-loss vetoes DN by default due to loss of canonical initiation; "
                "rare downstream in-frame AUG re-initiation producing an N-terminally "
                "truncated dominant peptide is not modeled without Kozak/isoform context."
            ],
            explanation=(
                "Start-codon loss abolishes canonical translation initiation (no full-length "
                "mutant protein synthesized); DN vetoed in favor of LOF."
            ),
        )

    # 4. Premature termination classes (nonsense, frameshift, splice_ptc)
    if vclass in ("nonsense", "frameshift", "splice_ptc"):
        caveats: List[str] = []
        ptc_aa = parsed.effective_ptc_aa

        if vclass == "frameshift" and parsed.fs_stop_offset is None and cds_pos_nt is None:
            caveats.append(
                "Frameshift notation lacked explicit '*N' stop offset; using frameshift "
                "initiation position as a lower bound for the PTC."
            )

        # Effective CDS coordinate of the PTC
        if cds_pos_nt is not None:
            effective_cds_nt: Optional[int] = int(cds_pos_nt)
            if ptc_aa is None and effective_cds_nt >= 1:
                ptc_aa = (effective_cds_nt + 2) // 3
        elif ptc_aa is not None:
            effective_cds_nt = ptc_aa * 3
        else:
            effective_cds_nt = None

        # Check C-terminal read-through extension past the native stop codon
        native_cds_nt = (
            exon_structure.cds_length_nt
            if exon_structure is not None
            else (protein_length * 3 if protein_length else None)
        )
        if (
            effective_cds_nt is not None
            and native_cds_nt is not None
            and effective_cds_nt > native_cds_nt
        ):
            return IncorporationGateResult(
                variant_class=vclass,
                incorporation_possible=True,
                nmd_predicted=False,
                dn_vetoed=False,
                dn_multiplier=1.0,
                mode="exon_aware" if exon_structure is not None else "position_fallback",
                confidence="high",
                rule_triggered="nmd_escape_stop_extension",
                ptc_aa_position=ptc_aa,
                ptc_cds_nt=effective_cds_nt,
                caveats=caveats,
                explanation=(
                    f"Shifted termination codon (CDS nt {effective_cds_nt}) lies past native "
                    f"CDS end ({native_cds_nt} nt); escapes NMD as a C-terminal extension and "
                    "retains DN incorporation eligibility."
                ),
            )

        # ---- MODE 1: Gold-standard exon-aware NMD prediction ----
        if exon_structure is not None and effective_cds_nt is not None:
            # Rule 1a: Single-coding-exon gene -> no exon-exon junctions -> EJC-NMD cannot trigger
            if exon_structure.coding_exon_count == 1:
                return IncorporationGateResult(
                    variant_class=vclass,
                    incorporation_possible=True,
                    nmd_predicted=False,
                    dn_vetoed=False,
                    dn_multiplier=1.0,
                    mode="exon_aware",
                    confidence="high",
                    rule_triggered="nmd_escape_single_exon",
                    ptc_aa_position=ptc_aa,
                    ptc_cds_nt=effective_cds_nt,
                    dist_to_last_junction_nt=None,
                    caveats=caveats,
                    explanation=(
                        "Single-coding-exon transcript lacks downstream exon-exon junctions; "
                        "EJC-dependent NMD does not trigger, so truncated protein may incorporate (DN not vetoed)."
                    ),
                )

            last_junc = exon_structure.last_exon_junction_cds_nt
            assert last_junc is not None
            dist_to_last_junc = last_junc - effective_cds_nt

            # Rule 1b: Final exon or within <=55 nt upstream of final exon-exon junction -> NMD escape
            if dist_to_last_junc <= nmd_junction_rule_nt:
                loc_desc = (
                    "in the final coding exon"
                    if dist_to_last_junc <= 0
                    else f"{dist_to_last_junc} nt (<= {nmd_junction_rule_nt} nt) upstream of the final exon-exon junction"
                )
                return IncorporationGateResult(
                    variant_class=vclass,
                    incorporation_possible=True,
                    nmd_predicted=False,
                    dn_vetoed=False,
                    dn_multiplier=1.0,
                    mode="exon_aware",
                    confidence="high",
                    rule_triggered="nmd_escape_final_exon_or_55nt",
                    ptc_aa_position=ptc_aa,
                    ptc_cds_nt=effective_cds_nt,
                    dist_to_last_junction_nt=dist_to_last_junc,
                    caveats=caveats,
                    explanation=(
                        f"PTC at CDS nt {effective_cds_nt} lies {loc_desc}; predicted to escape "
                        "NMD and yield a truncated polypeptide (DN not vetoed)."
                    ),
                )

            # Rule 1c: Start-proximal PTC (<=150 nt) -> possible downstream AUG re-initiation escape
            if effective_cds_nt <= start_proximal_escape_nt:
                caveats.append(
                    f"Start-proximal PTC (CDS nt {effective_cds_nt} <= {start_proximal_escape_nt} nt) "
                    "can escape NMD via downstream in-frame AUG re-initiation (Lindeboom et al. 2016)."
                )
                return IncorporationGateResult(
                    variant_class=vclass,
                    incorporation_possible=True,
                    nmd_predicted=False,
                    dn_vetoed=False,
                    dn_multiplier=1.0,
                    mode="exon_aware",
                    confidence="low",
                    rule_triggered="nmd_escape_start_proximal",
                    ptc_aa_position=ptc_aa,
                    ptc_cds_nt=effective_cds_nt,
                    dist_to_last_junction_nt=dist_to_last_junc,
                    caveats=caveats,
                    explanation=(
                        f"Start-proximal PTC (CDS nt {effective_cds_nt} <= {start_proximal_escape_nt} nt) "
                        "may escape NMD via translation re-initiation; conservatively not vetoing DN."
                    ),
                )

            # Optional annotation note if PTC lies in an unusually long internal exon (>400 nt)
            exon_info = exon_structure.exon_info_for_cds_nt(effective_cds_nt)
            if exon_info is not None:
                exon_idx, exon_len = exon_info
                if exon_idx < exon_structure.coding_exon_count and exon_len > LONG_INTERNAL_EXON_NOTE_NT:
                    caveats.append(
                        f"PTC lies in long internal exon {exon_idx} ({exon_len} nt > {LONG_INTERNAL_EXON_NOTE_NT} nt), "
                        "which can partially attenuate NMD efficiency (Lindeboom et al. 2016)."
                    )

            # Rule 1d: Internal PTC >55 nt upstream of last junction and >150 nt from start -> NMD triggered!
            return IncorporationGateResult(
                variant_class=vclass,
                incorporation_possible=False,
                nmd_predicted=True,
                dn_vetoed=True,
                dn_multiplier=0.0,
                mode="exon_aware",
                confidence="high",
                rule_triggered="nmd_triggered_exon_rule",
                ptc_aa_position=ptc_aa,
                ptc_cds_nt=effective_cds_nt,
                dist_to_last_junction_nt=dist_to_last_junc,
                caveats=caveats,
                explanation=(
                    f"Internal {vclass} PTC at CDS nt {effective_cds_nt} lies {dist_to_last_junc} nt "
                    f"(> {nmd_junction_rule_nt} nt) upstream of the final exon-exon junction; "
                    "NMD predicted -> no mutant protein to incorporate -> DN vetoed (LOF mechanism)."
                ),
            )

        # ---- MODE 2: Conservative position-only fallback (no exon structure provided) ----
        if ptc_aa is None or not protein_length or protein_length <= 0:
            caveats.append(
                "Neither transcript exon structure nor (aa_position, protein_length) was available; "
                "cannot evaluate NMD status."
            )
            return IncorporationGateResult(
                variant_class=vclass,
                incorporation_possible=True,
                nmd_predicted=False,
                dn_vetoed=False,
                dn_multiplier=1.0,
                mode="position_fallback",
                confidence="low",
                rule_triggered="nmd_uncertain_no_position",
                ptc_aa_position=ptc_aa,
                ptc_cds_nt=effective_cds_nt,
                caveats=caveats,
                explanation=(
                    f"Truncating {vclass} variant lacks position/length or exon coordinates; "
                    "NMD cannot be determined, so DN is conservatively not vetoed."
                ),
            )

        caveats.append(
            "Exon structure not provided (position-only fallback): single-exon genes "
            "(e.g., KCNA1, GJB2, FOXG1) and unusually large final exons (e.g., NOTCH2, APC, MECP2) "
            "cannot be distinguished from internal exons without transcript coordinates."
        )

        # Start-proximal escape zone (<= 50 aa)
        if ptc_aa <= NMD_START_PROXIMAL_ESCAPE_AA:
            return IncorporationGateResult(
                variant_class=vclass,
                incorporation_possible=True,
                nmd_predicted=False,
                dn_vetoed=False,
                dn_multiplier=1.0,
                mode="position_fallback",
                confidence="low",
                rule_triggered="nmd_escape_start_proximal",
                ptc_aa_position=ptc_aa,
                ptc_cds_nt=effective_cds_nt,
                caveats=caveats,
                explanation=(
                    f"Start-proximal PTC at aa {ptc_aa}/{protein_length} (<= {NMD_START_PROXIMAL_ESCAPE_AA} aa) "
                    "may escape NMD via re-initiation; conservatively not vetoing DN."
                ),
            )

        # Conservative C-terminal buffer: last 15% of protein OR within last 55 aa
        rel_pos = ptc_aa / float(protein_length)
        aa_from_cterm = protein_length - ptc_aa
        if rel_pos >= FALLBACK_CTERM_FRACTION_CUTOFF or aa_from_cterm <= FALLBACK_CTERM_MIN_AA_BUFFER:
            return IncorporationGateResult(
                variant_class=vclass,
                incorporation_possible=True,
                nmd_predicted=False,
                dn_vetoed=False,
                dn_multiplier=1.0,
                mode="position_fallback",
                confidence="low",
                rule_triggered="nmd_uncertain_c_terminal_fallback",
                ptc_aa_position=ptc_aa,
                ptc_cds_nt=effective_cds_nt,
                caveats=caveats,
                explanation=(
                    f"C-terminal PTC at aa {ptc_aa}/{protein_length} ({rel_pos:.1%}, {aa_from_cterm} aa from C-term) "
                    "may lie in the final exon or within 55 nt of the final junction and escape NMD; "
                    "DN conservatively not vetoed without exon coordinates."
                ),
            )

        # Internal PTC safely inside (50 aa, min(85% length, length - 55 aa))
        return IncorporationGateResult(
            variant_class=vclass,
            incorporation_possible=False,
            nmd_predicted=True,
            dn_vetoed=True,
            dn_multiplier=0.0,
            mode="position_fallback",
            confidence="medium",
            rule_triggered="nmd_triggered_position_fallback",
            ptc_aa_position=ptc_aa,
            ptc_cds_nt=effective_cds_nt,
            caveats=caveats,
            explanation=(
                f"Internal {vclass} PTC at aa {ptc_aa}/{protein_length} ({rel_pos:.1%}) "
                "is predicted to trigger NMD (position-only fallback) -> no mutant protein "
                "for complex incorporation -> DN vetoed (LOF mechanism)."
            ),
        )

    # 5. Unknown / unrecognized variant class: never silently veto
    return IncorporationGateResult(
        variant_class=vclass,
        incorporation_possible=True,
        nmd_predicted=False,
        dn_vetoed=False,
        dn_multiplier=1.0,
        mode="variant_class_direct",
        confidence="low",
        rule_triggered="unknown_variant_class_passthrough",
        ptc_aa_position=parsed.aa_position,
        caveats=["Unrecognized variant class; protein-incorporation gate passed through unchanged."],
        explanation="Unrecognized variant class; DN not vetoed.",
    )


def apply_incorporation_gate(
    dn_score: float,
    gate_result: IncorporationGateResult,
) -> Dict[str, Any]:
    """Apply an `IncorporationGateResult` to a scalar DN score, preserving raw score."""
    raw = float(dn_score)
    gated = raw * gate_result.dn_multiplier
    return {
        "raw_dn_score": raw,
        "gated_dn_score": gated,
        "dn_vetoed": gate_result.dn_vetoed,
        "dn_multiplier": gate_result.dn_multiplier,
        "gate": gate_result.to_dict(),
    }


def gate_mechanism_scores(
    mechanism_scores: Dict[str, float],
    gate_result: IncorporationGateResult,
) -> Dict[str, Any]:
    """Apply an `IncorporationGateResult` across all DN sub-mechanism scores."""
    raw_scores = {k: float(v) for k, v in mechanism_scores.items()}
    gated_scores = {k: v * gate_result.dn_multiplier for k, v in raw_scores.items()}
    return {
        "raw_mechanism_scores": raw_scores,
        "gated_mechanism_scores": gated_scores,
        "dn_vetoed": gate_result.dn_vetoed,
        "dn_multiplier": gate_result.dn_multiplier,
        "gate": gate_result.to_dict(),
    }
