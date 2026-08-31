"""Banned-word gate: no clinical label may appear in a mechanism_core output (spec §14.12).
The vocabularies are designed so this is structurally hard; this test proves the guard works."""
from mechanism_core.schema import (
    MechanismStatus, FunctionalDirection, DominanceBehavior, EvidenceBasis,
    BANNED_CLINICAL_TERMS, Dossier, assert_mechanism_clean,
)


def test_controlled_vocabularies_contain_no_clinical_terms():
    vals = ([e.value for e in MechanismStatus] + [e.value for e in FunctionalDirection]
            + [e.value for e in DominanceBehavior] + [e.value for e in EvidenceBasis])
    for v in vals:
        low = v.lower()
        for term in BANNED_CLINICAL_TERMS:
            assert term not in low, f"controlled vocab value {v!r} contains banned clinical term {term!r}"


def test_clean_dossier_passes():
    d = Dossier(genotype={"gene": "HEXA"},
                mechanism_status=MechanismStatus.DETECTED_PERTURBATION,
                functional_direction=FunctionalDirection.LOSS,
                dominance_behavior=DominanceBehavior.RECESSIVE,
                explanation="buried-core destabilization; monomeric → no poisoning route")
    assert_mechanism_clean(d)  # must not raise


def test_leaked_clinical_word_is_caught():
    d = Dossier(genotype={"gene": "X"}, explanation="this looks pathogenic to me")
    try:
        assert_mechanism_clean(d)
    except AssertionError:
        return
    raise AssertionError("guard FAILED to catch a leaked clinical word ('pathogenic')")
