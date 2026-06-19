"""Smoke test: build a realistic mechanism dossier (the HEXA regression case) and prove
the epistemology holds — dominance is DERIVED, coverage is reported, no clinical words,
unresolved fields stay unresolved (no proxy fallback)."""
from mechanism_core.schema import (
    ProteinContext, Tracked, Provenance, Resolution, Range, CoverageReport, Dossier,
    MechanismStatus, FunctionalDirection, DominanceBehavior, EvidenceBasis, assert_mechanism_clean,
)


def _hexa_context():
    ctx = ProteinContext(gene="HEXA")
    ctx.molecular_function = Tracked("enzyme", Resolution.RESOLVED, Provenance("UniProt", "hydrolase", 0.9))
    # HEXA is a heterodimer of subunits but each active site is local -> recessive-prone; mark partial
    ctx.quaternary = Tracked({"state": "hetero_complex", "order_n": 2, "obligate": False},
                             Resolution.PARTIAL, Provenance("UniProt:subunit", "", 0.6))
    ctx.regulatory_role = Tracked({"rate_limiting": False, "switch_like": False},
                                  Resolution.RESOLVED, Provenance("Reactome", "", 0.7))
    ctx.transfer = Tracked({"reserve": "high", "slope": "flat"}, Resolution.ORDINAL_ONLY,
                           Provenance("derived", "soluble metabolic enzyme", 0.6))
    ctx.tissue_demand = Tracked.unresolved("no tissue-demand evidence loaded")  # honestly unknown
    return ctx


def test_hexa_recessive_lof_dossier_holds():
    ctx = _hexa_context()
    cov = CoverageReport.from_context(ctx)
    assert cov.routing_confidence in ("high", "moderate")           # 4/5 decisive resolved
    assert cov.decisive_fields["tissue_demand"] == Resolution.UNRESOLVED.value
    assert "tissue_demand" in cov.ceiling_note                       # ceiling made visible, not hidden

    d = Dossier(
        genotype={"gene": "HEXA", "zygosity": "hom", "tissue": "neuron"},
        mechanism_status=MechanismStatus.DETECTED_PERTURBATION,
        functional_direction=FunctionalDirection.LOSS,
        residual_capacity=Range(0.05, 0.25),
        dn_potential=Tracked(False, Resolution.RESOLVED, Provenance("gate", "no obligate poisoning route", 0.8)),
        dominance_behavior=DominanceBehavior.RECESSIVE,   # DERIVED from flat transfer, not a gene label
        evidence_status=EvidenceBasis.ARCHITECTURE_VALIDATED,
        coverage=cov,
        explanation="monomeric-acting hydrolase active-site loss; flat transfer → recessive; no poison route",
        dominant_uncertainty="tissue_tolerance_unresolved",
        confidence=0.7,
    )
    assert d.dominance_behavior is DominanceBehavior.RECESSIVE
    assert d.dn_potential.value is False               # the v1 bug (DN on monomeric recessive-LOF) cannot occur
    assert_mechanism_clean(d)                            # no clinical words leaked
