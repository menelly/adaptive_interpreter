"""Unit and biological-control tests for nova_dn/dn_incorporation_bridge.py.

Verifies the three-valued incorporation contract (INCORPORATES /
DOES_NOT_INCORPORATE / UNKNOWN_STABILITY), conservative default behavior on
unknown stability (anchored on the PAH homotetramer negative control), full
per-leg provenance visibility, and strict contract guardrails.
"""

from __future__ import annotations

import pytest

from nova_dn.dn_incorporation_bridge import (
    IncorporationStatus,
    evaluate_dn_incorporation_amplification,
)
from nova_dn.nmd_incorporation_gate import TranscriptExonStructure
from nova_dn.oligomeric_state import OligomericState


PAH_TETRAMER = OligomericState(
    uniprot_id="P00439",
    max_order=4,
    homo_order=4,
    order_is_stated=True,
    matches=["homotetramer"],
    source_text="Homotetramer.",
)

TP53_TETRAMER = OligomericState(
    uniprot_id="P04637",
    max_order=4,
    homo_order=4,
    order_is_stated=True,
    matches=["homodimer", "homotetramer"],
    source_text="Forms homodimers, which assemble into homotetramers.",
)

TP53_EXONS = TranscriptExonStructure(
    coding_exon_count=10,
    cds_length_nt=1179,
    last_exon_junction_cds_nt=1097,
)

COL1A1_EXONS = TranscriptExonStructure(
    coding_exon_count=51,
    cds_length_nt=4392,
    last_exon_junction_cds_nt=4149,
)


class TestPAHHomotetramerNegativeControl:
    """PAH is a homotetramer whose missense variants misfold and degrade before assembly.

    The bridge MUST NEVER return a confident DN amplification for a PAH missense
    without explicit stability evidence; it must withhold amplification loudly
    and fall back conservatively to ordinary LOF (1 - 0.5 * damage).
    """

    def test_pah_missense_with_unknown_stability_withholds_dn_amplification(self):
        res = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Arg408Trp",
            protein_length=452,
            oligomeric_state=PAH_TETRAMER,
        )

        # Conservative residual: ordinary LOF (0.50), NEVER 0.0625
        assert res.reported_residual == pytest.approx(0.50)
        assert res.ordinary_lof_residual == pytest.approx(0.50)
        assert res.incorporation_status == IncorporationStatus.UNKNOWN_STABILITY
        assert res.amplification_applied is False
        assert res.amplification_withheld is True
        assert res.amplification_withheld_reason == "folding_stability_unknown"
        assert res.deciding_leg == "folding_stability_unknown_conservative_default"

        # Provenance: all three legs + theoretical ceiling remain visible
        assert res.nmd_gate.incorporation_possible is True
        assert res.nmd_gate.rule_triggered == "protein_present_non_truncating"
        assert res.folding_stability_known is False
        assert res.subunit_survives_folding is None
        assert res.oligomer_order == 4
        assert res.oligomer_known is True
        assert res.potential_dn_residual == pytest.approx(0.0625)
        assert res.potential_amplification_ratio == pytest.approx(8.0)
        assert any("stability" in c.lower() for c in res.caveats)

    def test_pah_missense_with_explicit_misfolding_evidence_rules_out_incorporation(self):
        res = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Arg408Trp",
            protein_length=452,
            oligomeric_state=PAH_TETRAMER,
            folding_stability_known=True,
            subunit_survives_folding=False,
        )

        assert res.incorporation_status == IncorporationStatus.DOES_NOT_INCORPORATE
        assert res.reported_residual == pytest.approx(0.50)
        assert res.amplification_applied is False
        assert res.amplification_withheld is True
        assert res.amplification_withheld_reason == "subunit_misfolds_or_degraded"
        assert res.deciding_leg == "folding_stability_evidence"
        assert res.nmd_gate.incorporation_possible is True


class TestTP53AndCollagenThreeLegInteractions:
    def test_tp53_three_way_contrast(self):
        # 1. Internal nonsense (p.Arg213*) -> NMD vetoes translation -> DOES_NOT_INCORPORATE (0.50)
        nmd_res = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Arg213*",
            protein_length=393,
            exon_structure=TP53_EXONS,
            oligomeric_state=TP53_TETRAMER,
        )
        assert nmd_res.incorporation_status == IncorporationStatus.DOES_NOT_INCORPORATE
        assert nmd_res.reported_residual == pytest.approx(0.50)
        assert nmd_res.deciding_leg == "nmd_translation_gate"
        assert nmd_res.amplification_withheld is True
        assert nmd_res.amplification_withheld_reason == "translation_vetoed_by_nmd_gate"
        assert nmd_res.nmd_gate.nmd_predicted is True

        # Even if stability is asserted True, a transcript destroyed by NMD cannot incorporate
        nmd_override_attempt = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Arg213*",
            protein_length=393,
            exon_structure=TP53_EXONS,
            oligomeric_state=TP53_TETRAMER,
            folding_stability_known=True,
            subunit_survives_folding=True,
        )
        assert nmd_override_attempt.incorporation_status == IncorporationStatus.DOES_NOT_INCORPORATE
        assert nmd_override_attempt.reported_residual == pytest.approx(0.50)
        assert nmd_override_attempt.deciding_leg == "nmd_translation_gate"

        # 2. Classic missense (p.Arg175His) without stability evidence -> UNKNOWN_STABILITY -> 0.50
        unknown_res = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Arg175His",
            protein_length=393,
            exon_structure=TP53_EXONS,
            oligomeric_state=TP53_TETRAMER,
        )
        assert unknown_res.incorporation_status == IncorporationStatus.UNKNOWN_STABILITY
        assert unknown_res.reported_residual == pytest.approx(0.50)
        assert unknown_res.potential_dn_residual == pytest.approx(0.0625)

        # 3. Classic missense with confirmed folding/assembly stability -> INCORPORATES -> 0.0625
        confirmed_res = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Arg175His",
            protein_length=393,
            exon_structure=TP53_EXONS,
            oligomeric_state=TP53_TETRAMER,
            folding_stability_known=True,
            subunit_survives_folding=True,
        )
        assert confirmed_res.incorporation_status == IncorporationStatus.INCORPORATES
        assert confirmed_res.reported_residual == pytest.approx(0.0625)
        assert confirmed_res.amplification_applied is True
        assert confirmed_res.amplification_withheld is False
        assert confirmed_res.amplification_withheld_reason is None
        assert confirmed_res.deciding_leg == "folding_stability_evidence"

    def test_col1a1_early_nonsense_vs_confirmed_gly_missense_and_col1a2_asymmetry(self):
        # COL1A1 early nonsense (OI type I LOF) -> NMD -> 0.50
        early_ptc = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Arg237*",
            protein_length=1464,
            exon_structure=COL1A1_EXONS,
            oligomer_order=2,
        )
        assert early_ptc.reported_residual == pytest.approx(0.50)
        assert early_ptc.incorporation_status == IncorporationStatus.DOES_NOT_INCORPORATE

        # COL1A1 confirmed stable Gly substitution (2 slots in collagen I trimer) -> 0.25
        col1a1_dn = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Gly352Ser",
            protein_length=1464,
            exon_structure=COL1A1_EXONS,
            oligomer_order=2,
            folding_stability_known=True,
            subunit_survives_folding=True,
        )
        # COL1A2 confirmed stable Gly substitution (1 slot in collagen I trimer) -> 0.50
        col1a2_dn = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Gly352Ser",
            protein_length=1366,
            oligomer_order=1,
            folding_stability_known=True,
            subunit_survives_folding=True,
        )
        assert col1a1_dn.reported_residual == pytest.approx(0.25)
        assert col1a2_dn.reported_residual == pytest.approx(0.50)
        assert col1a1_dn.reported_residual < col1a2_dn.reported_residual

    def test_single_exon_kcna1_truncation_escapes_nmd_and_respects_stability_leg(self):
        kcna1_exons = TranscriptExonStructure.from_coding_exon_lengths([1485])
        kcna1_tetramer = OligomericState(uniprot_id="Q09470", max_order=4, homo_order=4)

        # Stability unknown -> escapes NMD, but conservatively withholds 0.0625
        unk = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Arg239*",
            protein_length=495,
            exon_structure=kcna1_exons,
            oligomeric_state=kcna1_tetramer,
        )
        assert unk.nmd_gate.rule_triggered == "nmd_escape_single_exon"
        assert unk.incorporation_status == IncorporationStatus.UNKNOWN_STABILITY
        assert unk.reported_residual == pytest.approx(0.50)
        assert unk.amplification_withheld is True

        # Stability confirmed -> applies 0.0625
        conf = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Arg239*",
            protein_length=495,
            exon_structure=kcna1_exons,
            oligomeric_state=kcna1_tetramer,
            folding_stability_known=True,
            subunit_survives_folding=True,
        )
        assert conf.incorporation_status == IncorporationStatus.INCORPORATES
        assert conf.reported_residual == pytest.approx(0.0625)

    def test_start_loss_vetoes_amplification_via_translation_leg(self):
        res = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Met1?",
            protein_length=393,
            oligomeric_state=TP53_TETRAMER,
        )
        assert res.incorporation_status == IncorporationStatus.DOES_NOT_INCORPORATE
        assert res.nmd_gate.nmd_predicted is False
        assert res.nmd_gate.rule_triggered == "start_loss_no_initiation"
        assert res.reported_residual == pytest.approx(0.50)
        assert res.deciding_leg == "nmd_translation_gate"


class TestOligomerCaveatsAndContractGuardrails:
    def test_unknown_oligomeric_state_never_amplifies(self):
        unknown_state = OligomericState(uniprot_id="Q00000")
        res = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Arg175His",
            oligomeric_state=unknown_state,
            folding_stability_known=True,
            subunit_survives_folding=True,
        )
        assert res.oligomer_known is False
        assert res.oligomer_order is None
        assert res.reported_residual == pytest.approx(0.50)
        assert res.potential_dn_residual is None
        assert res.amplification_applied is False
        assert res.deciding_leg == "oligomeric_state_unknown"

    def test_hetero_assembly_and_unsized_homo_attach_caveats(self):
        hetero_state = OligomericState(uniprot_id="P00001", max_order=4, homo_order=None)
        res_h = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Gly100Ser",
            oligomeric_state=hetero_state,
            folding_stability_known=True,
            subunit_survives_folding=True,
        )
        assert res_h.reported_residual == pytest.approx(0.0625)
        assert any("hetero-assembly" in c.lower() for c in res_h.caveats)

        unsized_state = OligomericState(
            uniprot_id="P00002", max_order=2, homo_order=2, order_is_stated=False
        )
        res_u = evaluate_dn_incorporation_amplification(
            damage=1.0,
            variant="p.Gly100Ser",
            oligomeric_state=unsized_state,
            folding_stability_known=True,
            subunit_survives_folding=True,
        )
        assert res_u.reported_residual == pytest.approx(0.25)
        assert any("floor of 2" in c.lower() for c in res_u.caveats)

    def test_contradictory_stability_flags_raise_value_error(self):
        with pytest.raises(ValueError, match="subunit_survives_folding"):
            evaluate_dn_incorporation_amplification(
                damage=1.0,
                variant="p.R175H",
                oligomer_order=4,
                folding_stability_known=True,
                subunit_survives_folding=None,
            )

        with pytest.raises(ValueError, match="folding_stability_known=True"):
            evaluate_dn_incorporation_amplification(
                damage=1.0,
                variant="p.R175H",
                oligomer_order=4,
                folding_stability_known=False,
                subunit_survives_folding=True,
            )

        with pytest.raises(ValueError, match="oligomer_order"):
            evaluate_dn_incorporation_amplification(
                damage=1.0,
                variant="p.R175H",
                oligomer_order=0,
            )

    def test_to_dict_serializes_full_three_leg_provenance(self):
        res = evaluate_dn_incorporation_amplification(
            damage=0.8,
            variant="p.Arg408Trp",
            protein_length=452,
            oligomeric_state=PAH_TETRAMER,
        )
        d = res.to_dict()
        assert d["incorporation_status"] == "unknown_stability"
        assert d["deciding_leg"] == "folding_stability_unknown_conservative_default"
        assert d["nmd_gate"]["variant_class"] == "missense"
        assert d["oligomer_order"] == 4
        assert d["folding_stability_known"] is False
        assert d["reported_residual"] == pytest.approx(0.60)
        assert d["potential_dn_residual"] == pytest.approx(0.60 ** 4)
