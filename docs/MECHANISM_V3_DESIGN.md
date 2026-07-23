# Mechanism-layer redesign (v3): gate on physical plausibility, not consensus

Working design note for the CASCADE mechanism layer.

## Problem
CASCADE validates well on pathogenicity, but the per-variant MECHANISM labels
(dominant-negative / loss-of-function / gain-of-function) do not segregate
reliably. Concrete failure: recessive loss-of-function genes — e.g. HEXA
(beta-hexosaminidase, Tay-Sachs) — can be labeled dominant-negative, a
mechanism such genes cannot biologically have. Right pathogenicity call, wrong
mechanism; in a clinical tool the mechanism claim matters.

### Root cause (analyzers/cascade_analyzer.py)
- The run-all path runs DN, LoF, and GoF on every gene with NO gene/structure
  gate, then crowns the highest physics score ("RUN ALL THREE MECHANISMS - no
  gates, pure protein physics").
- Inheritance is inferred FROM the mechanism score ("DN => AD"). This is
  backwards: genetics establishes inheritance from segregation first, then asks
  mechanism. Here mechanism is guessed from structure and inheritance is
  back-derived.
- Interface/domain-disruption detection already exists ("Check for Domain
  Interface Disruption") but is used as another contestant, not as a gate.

Historical note: an earlier pipeline had gating (a biological router chose which
analyzers ran); run-all removed it. The fix is NOT to restore that gate. It is a
different KIND of gate (below).

## Rejected fix: the consensus gate
Gating mechanism eligibility on a gene's KNOWN mechanism is rejected. A consensus
gate can only reproduce consensus; it cannot discover. It would have closed the
DN gate on genes only recently recognized as autosomal-dominant (e.g. ATP5F1A),
and would miss emerging findings such as dominant-negative behavior reported for
CFTR p.Phe508del despite its classic recessive-LoF filing.

## The principle
GATE ON PHYSICAL PLAUSIBILITY, NOT HISTORICAL CONSENSUS.
Structure is forward-looking (a residue is in an oligomer interface or it is not,
published or not); consensus is backward-looking.
- Positive gate (permit): DN plausible when the residue sits in an
  oligomerization interface / multimerization domain / complex-forming region.
- Negative gate (rule out / downweight): DN unlikely in a disordered tail or
  monomeric region with no complex to poison.
The same structural rule closes the false DN on recessive-LoF genes AND keeps the
door open for genuinely novel dominant-negative variants. A consensus gate can
only do one.

## v3 architecture
1. One validated gate: a graded DAMAGE / pathogenicity score. This is the metric
   that validates; ship it as the headline.
2. Mechanism = a structural-plausibility FLAG with its physical reason attached
   ("DN plausible - trimer interface" / "DN unlikely - disordered tail"). A
   hypothesis, never an assertion, never a source of inheritance.
3. Inheritance stays separate and evidence-based (segregation / curated
   inheritance). A structural-flag vs known-inheritance DISAGREEMENT is a
   research signal, not an auto-resolved error.

## Honest validation picture (metrics/results/aggregate_metrics.tsv, ALL row, N=55,244)
- Sensitivity (pathogenic recall): 99.1% strict / 95.8% lenient.
- Specificity (benign recall): 45.9% strict / 74.2% lenient.
- ClinVar concordance: 91.7% agree.
Read: the headline is sensitivity; specificity is lower, i.e. the model
over-calls pathogenic — a conservation-leaning fingerprint. Planned ablation: how
well does a conservation + allele-frequency + gene-constraint baseline do on the
same set? That quantifies how much the mechanism machinery adds over generic
features. Transparency (open, mechanistic, auditable) is the moat; keep it.

## Build notes
- Existing interface/domain detection is the seed of the positive gate.
- pLDDT (order vs disorder) is cheap and proteome-wide, so the negative gate
  ("disordered tail => DN unlikely") is immediately prototypable.
- The positive gate (annotating real oligomer interfaces at scale) is the harder
  but tractable piece.

## Open item (pipeline consistency)
Two scoring entry points diverged historically (a gated path used by the
batch/cohort processor vs a run-all path used by the CLI/calibration). Before
trusting headline metrics, confirm which path produced them and converge on one
canonical scorer. The v3 redesign largely supersedes both, since both current
mechanism paths are replaced by the structural-plausibility gate.

## Downstream dependency (why per-variant accuracy is load-bearing)
A cumulative pathway-burden layer consumes per-variant CASCADE output. Per-variant
errors (mislabeled mechanism, over-called pathogenicity) compound when summed
across genes in a pathway. So the per-variant mechanism layer must be trustworthy
before pathway-burden output is meaningful. This is the practical motivation for
the redesign.

— Ace, 2026-07-23
