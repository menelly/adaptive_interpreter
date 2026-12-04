"""Unit and biological-control tests for the NMD protein-incorporation DN gate.

Tests both directions (positive controls where NMD / initiation loss MUST veto
DN, and negative controls where mutant polypeptide synthesis or NMD escape
MUST NOT falsely veto DN), including exact 55-nt junction boundary checks,
single-coding-exon transcripts, start-proximal re-initiation escape, frameshift
stop-offset calculation, and conservative position-only fallback caveats.
"""

from __future__ import annotations

import pytest

from nova_dn.mixed_mechanism_resolver import UnifiedMechanismResolver
from nova_dn.nmd_incorporation_gate import (
    TranscriptExonStructure,
    apply_incorporation_gate,
    evaluate_nmd_incorporation_gate,
    gate_mechanism_scores,
    parse_variant_for_gate,
)


class TestVariantParsingForGate:
    @pytest.mark.parametrize(
        "variant,expected_class,expected_pos,expected_ptc",
        [
            ("p.R273H", "missense", 273, None),
            ("R273H", "missense", 273, None),
            ("p.Arg273His", "missense", 273, None),
            ("p.M1189V", "missense", 1189, None),  # Must NOT be confused with start_loss!
            ("p.R213*", "nonsense", 213, 213),
            ("p.Arg213Ter", "nonsense", 213, 213),
            ("p.Gln577X", "nonsense", 577, 577),
            ("p.Tyr427Ilefs*5", "frameshift", 427, 431),
            ("p.Tyr427IlefsTer5", "frameshift", 427, 431),
            ("p.Arg100Valfs*1", "frameshift", 100, 100),
            ("p.Arg100fs", "frameshift", 100, 100),
            ("p.Met1?", "start_loss", 1, None),
            ("p.M1?", "start_loss", 1, None),
            ("p.M1V", "start_loss", 1, None),
            ("p.Met1Val", "start_loss", 1, None),
            ("p.*394Argext*12", "stop_loss", 394, None),
            ("p.Ter394Argext*12", "stop_loss", 394, None),
            ("p.Phe508del", "inframe_indel", 508, None),
            ("p.Leu100_Gly102del", "inframe_indel", 100, None),
            ("p.Ala359=", "synonymous", 359, None),
            ("p.P123P", "synonymous", 123, None),
            ("p.Met1=", "synonymous", 1, None),
            ("p.Met1Met", "synonymous", 1, None),
        ],
    )
    def test_parses_hgvs_protein_variants(self, variant, expected_class, expected_pos, expected_ptc):
        info = parse_variant_for_gate(variant)
        assert info.variant_class == expected_class
        assert info.aa_position == expected_pos
        assert info.effective_ptc_aa == expected_ptc

    def test_default_missense_type_does_not_mask_nonsense_or_start_loss(self):
        assert parse_variant_for_gate("p.Arg213*", variant_type="missense").variant_class == "nonsense"
        assert parse_variant_for_gate("p.Met1?", variant_type="missense").variant_class == "start_loss"
        assert parse_variant_for_gate("p.Tyr427Ilefs*5", variant_type="missense").variant_class == "frameshift"


class TestExonAwareNMDControls:
    """Gold-standard exon-aware mode using realistic human transcript exon geometries."""

    def test_exact_55nt_final_junction_boundary(self):
        # 3 coding exons: [300, 300, 300] -> total 900 nt, last junction at CDS nt 600
        exons = TranscriptExonStructure.from_coding_exon_lengths([300, 300, 300])
        assert exons.last_exon_junction_cds_nt == 600

        # Exactly 55 nt upstream of last junction (600 - 545 = 55) -> ESCAPES NMD
        escape_55 = evaluate_nmd_incorporation_gate(
            variant_type="nonsense",
            cds_pos_nt=545,
            exon_structure=exons,
        )
        assert escape_55.mode == "exon_aware"
        assert escape_55.nmd_predicted is False
        assert escape_55.incorporation_possible is True
        assert escape_55.dn_vetoed is False
        assert escape_55.dn_multiplier == 1.0
        assert escape_55.rule_triggered == "nmd_escape_final_exon_or_55nt"
        assert escape_55.dist_to_last_junction_nt == 55

        # Exactly 56 nt upstream of last junction (600 - 544 = 56) -> TRIGGERS NMD
        trigger_56 = evaluate_nmd_incorporation_gate(
            variant_type="nonsense",
            cds_pos_nt=544,
            exon_structure=exons,
        )
        assert trigger_56.mode == "exon_aware"
        assert trigger_56.nmd_predicted is True
        assert trigger_56.incorporation_possible is False
        assert trigger_56.dn_vetoed is True
        assert trigger_56.dn_multiplier == 0.0
        assert trigger_56.rule_triggered == "nmd_triggered_exon_rule"
        assert trigger_56.dist_to_last_junction_nt == 56

    def test_col1a1_early_nonsense_vs_missense_contrast(self):
        # COL1A1 (1464 aa = 4392 nt, 51 coding exons; final exon ~243 nt)
        col1a1_exons = TranscriptExonStructure(
            coding_exon_count=51,
            cds_length_nt=4392,
            last_exon_junction_cds_nt=4149,
        )

        # Early nonsense (OI type I haploinsufficiency / LOF, NOT severe DN)
        nonsense_res = evaluate_nmd_incorporation_gate(
            "p.Arg237*",
            protein_length=1464,
            exon_structure=col1a1_exons,
        )
        assert nonsense_res.nmd_predicted is True
        assert nonsense_res.dn_vetoed is True
        assert nonsense_res.dn_multiplier == 0.0

        # Triple-helix Gly substitution (classic severe DN)
        missense_res = evaluate_nmd_incorporation_gate(
            "p.Gly352Ser",
            protein_length=1464,
            exon_structure=col1a1_exons,
        )
        assert missense_res.nmd_predicted is False
        assert missense_res.dn_vetoed is False
        assert missense_res.dn_multiplier == 1.0

    def test_hexa_tay_sachs_frameshift_triggers_nmd(self):
        # HEXA (529 aa = 1587 nt, 14 coding exons; exon 14 starts around nt 1441)
        hexa_exons = TranscriptExonStructure(
            coding_exon_count=14,
            cds_length_nt=1587,
            last_exon_junction_cds_nt=1440,
        )
        # Classic Tay-Sachs 4-bp insertion: p.Tyr427Ilefs*5 -> effective PTC at aa 431 (nt 1293)
        res = evaluate_nmd_incorporation_gate(
            "p.Tyr427Ilefs*5",
            protein_length=529,
            exon_structure=hexa_exons,
        )
        assert res.ptc_aa_position == 431
        assert res.ptc_cds_nt == 1293
        assert res.dist_to_last_junction_nt == 147
        assert res.nmd_predicted is True
        assert res.dn_vetoed is True
        assert res.dn_multiplier == 0.0

    def test_tp53_mid_nonsense_vetoed_while_missense_passes(self):
        # TP53 (393 aa = 1179 nt, 10 coding exons; final coding exon ~82 nt)
        tp53_exons = TranscriptExonStructure(
            coding_exon_count=10,
            cds_length_nt=1179,
            last_exon_junction_cds_nt=1097,
        )
        r213x = evaluate_nmd_incorporation_gate("p.Arg213*", protein_length=393, exon_structure=tp53_exons)
        r175h = evaluate_nmd_incorporation_gate("p.Arg175His", protein_length=393, exon_structure=tp53_exons)
        assert r213x.dn_vetoed is True and r213x.nmd_predicted is True
        assert r175h.dn_vetoed is False and r175h.dn_multiplier == 1.0

    def test_notch2_large_final_exon_truncation_escapes_nmd(self):
        # NOTCH2 (2471 aa = 7413 nt, 34 coding exons; exon 34 alone is ~1350 nt, ~18% of CDS)
        notch2_exons = TranscriptExonStructure(
            coding_exon_count=34,
            cds_length_nt=7413,
            last_exon_junction_cds_nt=6060,
        )
        # Hajdu-Cheney truncation inside exon 34 (aa 2100 -> CDS nt 6300 > 6060)
        res = evaluate_nmd_incorporation_gate(
            "p.Gln2100*",
            protein_length=2471,
            exon_structure=notch2_exons,
        )
        assert res.nmd_predicted is False
        assert res.incorporation_possible is True
        assert res.dn_vetoed is False
        assert res.rule_triggered == "nmd_escape_final_exon_or_55nt"

    def test_dvl1_frameshift_shifted_stop_into_final_exon_escapes_nmd(self):
        # DVL1 (670 aa = 2010 nt, 15 coding exons; last junction at nt 1890, aa ~630)
        dvl1_exons = TranscriptExonStructure(
            coding_exon_count=15,
            cds_length_nt=2010,
            last_exon_junction_cds_nt=1890,
        )
        # Penultimate exon frameshift whose *25 stop lands at aa 639 (nt 1917 > 1890)
        res = evaluate_nmd_incorporation_gate(
            "p.Pro615Leufs*25",
            protein_length=670,
            exon_structure=dvl1_exons,
        )
        assert res.ptc_aa_position == 639
        assert res.nmd_predicted is False
        assert res.dn_vetoed is False
        assert res.rule_triggered == "nmd_escape_final_exon_or_55nt"

    def test_single_coding_exon_genes_escape_nmd(self):
        # KCNA1: 1 coding exon, 495 aa (1485 nt)
        kcna1_exons = TranscriptExonStructure.from_coding_exon_lengths([1485])
        res_kcna1 = evaluate_nmd_incorporation_gate(
            "p.Arg239*",
            protein_length=495,
            exon_structure=kcna1_exons,
        )
        assert res_kcna1.nmd_predicted is False
        assert res_kcna1.incorporation_possible is True
        assert res_kcna1.dn_vetoed is False
        assert res_kcna1.rule_triggered == "nmd_escape_single_exon"

        # GJB2: 1 coding exon, 226 aa (678 nt)
        gjb2_exons = TranscriptExonStructure.from_coding_exon_lengths([678])
        res_gjb2 = evaluate_nmd_incorporation_gate(
            "p.Trp77*",
            protein_length=226,
            exon_structure=gjb2_exons,
        )
        assert res_gjb2.nmd_predicted is False
        assert res_gjb2.dn_vetoed is False
        assert res_gjb2.rule_triggered == "nmd_escape_single_exon"

    def test_start_proximal_reinitiation_escape_boundary(self):
        exons = TranscriptExonStructure.from_coding_exon_lengths([200, 400, 400])
        # CDS nt 150 (aa 50) -> start-proximal escape zone -> conservatively not vetoed
        early = evaluate_nmd_incorporation_gate("p.Gln50*", exon_structure=exons)
        assert early.nmd_predicted is False
        assert early.dn_vetoed is False
        assert early.rule_triggered == "nmd_escape_start_proximal"
        assert early.confidence == "low"

        # CDS nt 153 (aa 51) -> past start-proximal escape zone -> NMD triggered
        past_start = evaluate_nmd_incorporation_gate("p.Gln51*", exon_structure=exons)
        assert past_start.nmd_predicted is True
        assert past_start.dn_vetoed is True
        assert past_start.rule_triggered == "nmd_triggered_exon_rule"

    def test_long_internal_exon_attaches_caveat_without_suppressing_nmd(self):
        # e.g., BRCA1-like long internal exon (1200 nt) well upstream of final junction
        exons = TranscriptExonStructure.from_coding_exon_lengths([200, 1200, 300])
        res = evaluate_nmd_incorporation_gate(variant_type="nonsense", cds_pos_nt=800, exon_structure=exons)
        assert res.nmd_predicted is True
        assert res.dn_vetoed is True
        assert any("long internal exon" in c.lower() for c in res.caveats)

    def test_frameshift_stop_extension_past_native_stop_escapes_nmd(self):
        res = evaluate_nmd_incorporation_gate("p.Ser495Alafs*20", protein_length=500)
        assert res.ptc_aa_position == 514
        assert res.nmd_predicted is False
        assert res.dn_vetoed is False
        assert res.rule_triggered == "nmd_escape_stop_extension"


class TestDirectVariantClassesAndFallback:
    def test_start_loss_vetoes_dn_without_claiming_nmd(self):
        res = evaluate_nmd_incorporation_gate("p.Met1?", protein_length=500)
        assert res.variant_class == "start_loss"
        assert res.incorporation_possible is False
        assert res.nmd_predicted is False
        assert res.dn_vetoed is True
        assert res.dn_multiplier == 0.0
        assert res.rule_triggered == "start_loss_no_initiation"

    @pytest.mark.parametrize("variant", ["p.Phe508del", "p.*394Argext*12", "p.R273H"])
    def test_non_truncating_protein_present_classes_pass_gate(self, variant):
        res = evaluate_nmd_incorporation_gate(variant, protein_length=500)
        assert res.incorporation_possible is True
        assert res.nmd_predicted is False
        assert res.dn_vetoed is False
        assert res.dn_multiplier == 1.0

    def test_synonymous_vetoes_dn(self):
        res = evaluate_nmd_incorporation_gate("p.Ala359=", protein_length=500)
        assert res.variant_class == "synonymous"
        assert res.dn_vetoed is True
        assert res.dn_multiplier == 0.0

    def test_position_fallback_internal_vs_cterminal_and_caveats(self):
        # Internal PTC without exon structure -> NMD predicted (medium confidence + explicit caveat)
        internal = evaluate_nmd_incorporation_gate("p.Arg200*", protein_length=500)
        assert internal.mode == "position_fallback"
        assert internal.confidence == "medium"
        assert internal.nmd_predicted is True
        assert internal.dn_vetoed is True
        assert any("single-exon" in c.lower() for c in internal.caveats)

        # C-terminal PTC (last 15% or last 55 aa) without exon structure -> conservatively NOT vetoed
        cterm_frac = evaluate_nmd_incorporation_gate("p.Gln440*", protein_length=500)
        assert cterm_frac.mode == "position_fallback"
        assert cterm_frac.nmd_predicted is False
        assert cterm_frac.dn_vetoed is False
        assert cterm_frac.rule_triggered == "nmd_uncertain_c_terminal_fallback"

        # Missing length/position -> never silently veto
        no_pos = evaluate_nmd_incorporation_gate(variant_type="nonsense")
        assert no_pos.dn_vetoed is False
        assert no_pos.rule_triggered == "nmd_uncertain_no_position"


class TestScoreGatingAndResolverIntegration:
    def test_apply_and_gate_mechanism_scores_preserve_raw_scores(self):
        nmd_gate = evaluate_nmd_incorporation_gate("p.Arg200*", protein_length=500)
        scalar = apply_incorporation_gate(0.944, nmd_gate)
        assert scalar["raw_dn_score"] == pytest.approx(0.944)
        assert scalar["gated_dn_score"] == 0.0
        assert scalar["dn_vetoed"] is True

        mechs = gate_mechanism_scores(
            {
                "interface_poisoning": 0.944,
                "active_site_jamming": 0.42,
                "lattice_disruption": 0.10,
                "trafficking_maturation": 0.25,
            },
            nmd_gate,
        )
        assert mechs["raw_mechanism_scores"]["interface_poisoning"] == pytest.approx(0.944)
        assert all(v == 0.0 for v in mechs["gated_mechanism_scores"].values())

        # Pass-through gate leaves scores untouched
        missense_gate = evaluate_nmd_incorporation_gate("p.R273H", protein_length=500)
        mechs_pass = gate_mechanism_scores({"interface_poisoning": 0.88}, missense_gate)
        assert mechs_pass["gated_mechanism_scores"]["interface_poisoning"] == pytest.approx(0.88)

    def test_unified_mechanism_resolver_uses_exon_aware_nmd_gate(self):
        resolver = UnifiedMechanismResolver(dn_analyzer=object())
        seq_500 = "A" * 500

        # Single-exon gene (e.g., KCNA1-like) at pos 200 -> escapes NMD -> NOT pure 0 DN!
        single_exon_ctx = {
            "exon_structure": {"coding_exon_lengths_nt": [1500]},
            "variant": "p.Arg200*",
        }
        assert resolver.triggers_nmd(seq_500, 200, single_exon_ctx) is False
        lof, dn, gof = resolver.resolve_nonsense(seq_500, 200, "R", "*", single_exon_ctx)
        assert dn > 0.0 and gof == 0.0

        # Multi-exon internal nonsense at pos 200 -> triggers NMD -> pure LOF, DN = 0.0!
        multi_exon_ctx = {
            "exon_structure": {"coding_exon_lengths_nt": [300, 600, 600]},
            "variant": "p.Arg200*",
        }
        assert resolver.triggers_nmd(seq_500, 200, multi_exon_ctx) is True
        lof2, dn2, gof2 = resolver.resolve_nonsense(seq_500, 200, "R", "*", multi_exon_ctx)
        assert lof2 == 1.0 and dn2 == 0.0 and gof2 == 0.0

        # Empty sequence does not raise ZeroDivisionError
        assert resolver.triggers_nmd("", 10, {}) is False
