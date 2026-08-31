#!/usr/bin/env python3
"""
Step-0 feasibility probe (spec §15.2) — the go/no-go on the WHOLE approach.

Builds ProteinContext ONLY for ~200 stratified genes and measures how often the
DECISIVE fields resolve. If decisive coverage is high → v2 is a predictor; if low
→ v2 is a hard-case mechanism-hypothesis tool. Either is a real outcome.

⚠️ PRE-REGISTRATION (Ren's rule, agreed BEFORE seeing the number — see the chat):
   Set DECISION_THRESHOLDS together, commit them, THEN run. The probe REFUSES to
   run with thresholds unset, so the go/no-go can't be motivated-reasoned after.

Also measures WIDTH-WHEN-RESOLVED: coverage tells us how often it can speak;
width-when-resolved tells us whether what it says is tight enough to act on.
Both axes, or we don't actually know if v2 is viable.

STATUS: scaffold. Blocked on sources/ adapters (build_protein_context). The
sampling, measurement, and decision gate are real; the context build is a TODO
that reuses v1's data sources (refGene/UniProt/AlphaFold/Reactome/expr-atlas).
"""
from __future__ import annotations

# ── PRE-REGISTERED decision gate (fill in WITH Ren, before running) ───────────
DECISION_THRESHOLDS = {
    # fraction of the ~200 genes whose DECISIVE fields (quaternary, regulatory_role,
    # transfer slope/reserve, tissue_demand) resolve at least to ordinal level:
    "predictor_if_resolved_fraction_at_least": None,   # e.g. 0.60  -> build as predictor
    "hypothesis_tool_if_below":                None,   # e.g. 0.30  -> ship as hard-case oracle
    # and the usefulness axis: median dossier width on RESOLVED genes must beat this
    "max_median_resolved_capacity_width":      None,   # e.g. 0.40  -> tighter than this = actionable
}


def _thresholds_preregistered() -> bool:
    return all(v is not None for v in DECISION_THRESHOLDS.values())


def sample_genes(n: int = 200):
    """TODO: stratified random sample by broad protein class (enzyme/channel/structural/...)."""
    raise NotImplementedError("wire to a gene list + protein-class strata")


def build_protein_context(gene: str):
    """TODO: reuse v1 sources (sources/ adapters) to populate ProteinContext.
    Until then the probe cannot run — which is correct: no faking coverage."""
    raise NotImplementedError("blocked on sources/ adapters (Step 0 build)")


def main():
    if not _thresholds_preregistered():
        raise SystemExit(
            "REFUSING to run: set DECISION_THRESHOLDS WITH Ren first (pre-registration).\n"
            "The go/no-go number must be agreed before we see the coverage result."
        )
    # ... build contexts, tally CoverageReport.resolved_fraction across the sample,
    #     measure median resolved-capacity width, write coverage_report.{json,md}, decide.
    raise NotImplementedError("scaffold — implement once sources/ adapters land")


if __name__ == "__main__":
    main()
