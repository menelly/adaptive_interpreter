"""Checks for nova_dn/oligomeric_state.py.

Offline by default: the parsing tests feed in UniProt SUBUNIT text directly, so they never touch
the network. The one live test is marked and skipped unless ADAPTIVE_LIVE_TESTS=1.
"""

import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from nova_dn.oligomeric_state import (  # noqa: E402
    OligomericState,
    amplified_residual,
    dn_amplification,
    fetch_oligomeric_state,
    parse_subunit_text,
)


# ── parsing real curator text ────────────────────────────────────────────────────────────────

def test_takes_the_largest_assembly_not_the_first():
    """The bug this was written against: p53's text says 'homodimer' BEFORE 'homotetramer'.

    Reading first-match-wins calls p53 a dimer. It is a dimer of dimers, and the tetramer is the
    functional unit, so the tetramer is the number the poison maths needs.
    """
    text = ("Forms homodimers, which assemble into homotetramers. Binds DNA as a homotetramer. "
            "Interacts with MDM2.")
    max_order, homo_order, stated, _ = parse_subunit_text(text)
    assert max_order == 4
    assert homo_order == 4
    assert stated is True


def test_homo_and_hetero_are_tracked_separately():
    """Both can support a dominant-negative effect, but only homo guarantees this gene fills
    more than one slot, so they must not be conflated."""
    max_order, homo_order, _, _ = parse_subunit_text("Heterotetramer of two alpha and two beta chains.")
    assert max_order == 4
    assert homo_order is None          # nothing says it assembles with copies of ITSELF


def test_unsized_self_association_is_a_floor_not_a_measurement():
    max_order, homo_order, stated, matches = parse_subunit_text("Forms homo-oligomers of variable size.")
    assert homo_order == 2
    assert stated is False, "an unstated order must be flagged, not reported as a solid 2"
    assert any("order unstated" in m for m in matches)


def test_no_annotation_means_unknown_never_monomer():
    """🕳️ Absence of evidence recorded as absence of evidence. Treating a missing annotation as
    'monomer' would silently rule out dominant-negative for every under-curated protein."""
    max_order, homo_order, _, _ = parse_subunit_text("")
    state = OligomericState(uniprot_id="Q00000", max_order=max_order, homo_order=homo_order)
    assert state.known is False
    assert state.dn_capable_order is None
    assert "UNKNOWN" in state.describe()


def test_text_with_no_oligomer_words_is_also_unknown():
    max_order, homo_order, _, _ = parse_subunit_text("Interacts with ATP7B. Found in lysosomes.")
    assert max_order is None and homo_order is None


# ── the poison arithmetic ────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("order,expected", [(1, 0.50), (2, 0.25), (3, 0.125), (4, 0.0625)])
def test_a_dead_subunit_multiplies_down_with_assembly_size(order, expected):
    """One dead allele in an assembly of n leaves 0.5**n clean assemblies. This IS the effect."""
    assert amplified_residual(1.0, order, incorporated=True) == pytest.approx(expected)


def test_a_subunit_that_is_never_made_cannot_poison_anything():
    """⚠️ The control that keeps this honest, and the reason PAH is a recessive homotetramer.

    Same dead variant, same tetramer. The ONLY difference is whether the mutant protein reaches
    the complex. If it does not, this must collapse to ordinary loss of function - 50% - with no
    amplification at all. If this test ever passes while returning 0.0625, the module has started
    predicting dominance from gene architecture alone, which is exactly the error it exists to avoid.
    """
    assert amplified_residual(1.0, 4, incorporated=False) == pytest.approx(0.5)
    assert amplified_residual(1.0, 4, incorporated=True) == pytest.approx(0.0625)


def test_harmless_variant_stays_harmless_however_big_the_complex():
    """A negative control that can fail: zero damage must mean full function at every order."""
    for order in (1, 2, 4, 12):
        assert amplified_residual(0.0, order, incorporated=True) == pytest.approx(1.0)


def test_unknown_order_never_reads_as_no_amplification():
    assert dn_amplification(1.0, None) is None
    assert dn_amplification(1.0, 1) is None


def test_amplification_ratio_matches_the_textbook_numbers():
    assert dn_amplification(1.0, 2) == pytest.approx(2.0)      # 50% -> 25%
    assert dn_amplification(1.0, 4) == pytest.approx(8.0)      # 50% -> 6.25%


def test_collagen_chain_asymmetry_is_predicted_not_assumed():
    """🧬 A real clinical fact the arithmetic should reproduce without being told.

    Collagen I is two COL1A1 chains plus one COL1A2 chain. A heterozygous COL1A1 variant is
    sampled into 2 of the 3 slots; a COL1A2 variant into 1. Osteogenesis imperfecta from COL1A1
    is the more severe of the two, and the exponents say why.
    """
    col1a1 = amplified_residual(1.0, 2, incorporated=True)   # 2 slots drawn from a 50/50 pool
    col1a2 = amplified_residual(1.0, 1, incorporated=True)   # 1 slot
    assert col1a1 == pytest.approx(0.25)
    assert col1a2 == pytest.approx(0.50)
    assert col1a1 < col1a2, "the arithmetic must reproduce the known severity asymmetry"


def test_partial_damage_is_not_rounded_to_total():
    """A half-broken subunit should poison less than a fully broken one at the same order."""
    assert amplified_residual(0.5, 4, incorporated=True) > amplified_residual(1.0, 4, incorporated=True)


# ── one live check, off by default ───────────────────────────────────────────────────────────

@pytest.mark.skipif(os.environ.get("ADAPTIVE_LIVE_TESTS") != "1",
                    reason="set ADAPTIVE_LIVE_TESTS=1 to query UniProt")
def test_live_tp53_is_a_tetramer():
    state = fetch_oligomeric_state("P04637")
    assert state.known
    assert state.dn_capable_order == 4
