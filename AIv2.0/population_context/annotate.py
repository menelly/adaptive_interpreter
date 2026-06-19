"""Sealed population-context panel. Reuses the SAME sources as v1 (gnomAD index etc.)
but produces only a descriptive panel — never logic. Attached after the mechanism call."""
from dataclasses import dataclass


@dataclass
class PopulationPanel:
    gnomad_af: float | None = None
    constraint_pli: float | None = None
    note: str = ("This allele's frequency bounds plausible organismal severity. "
                 "It does NOT argue against molecular impairment (spec §14.6).")


def annotate(gene: str, variant: str) -> PopulationPanel:
    # TODO: read the same /home/Ace/clinvar_gene_index.json / gnomAD sources v1 uses.
    # Returns descriptive context only; carries no pathogenicity verdict.
    return PopulationPanel()
