"""
AdaptiveInterpreter 2.0 — mechanism_core.

Reasons from structure + function + pathway to a mechanistic dossier.
NEVER imports population_context (frequency/conservation/meta-predictors) — enforced
in CI by tests/test_firewall.py. If you need population data, it lives sealed in
population_context/ and only attaches to a final report OUTSIDE this package.
"""
from .schema import (  # noqa: F401
    Resolution, Provenance, Tracked, Range,
    MechanismStatus, FunctionalDirection, DominanceBehavior, EvidenceBasis, Quaternary,
    Variant, ProteinContext, CoverageReport, Dossier,
    BANNED_CLINICAL_TERMS, assert_mechanism_clean,
)
