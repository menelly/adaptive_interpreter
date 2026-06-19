# AdaptiveInterpreter 2.0 — mechanism-only variant-effect predictor

**Status: early implementation** (foundation + structural analysis + first-pass functional router).
Research tooling, **not a medical device**; nothing here is clinical advice. Built *alongside* v1 —
v1 is untouched and keeps working. Nothing replaces v1 without review by the project's co-authors.

## What it is
A variant-effect engine that reasons about **mechanism** — what a variant physically does to a
protein and how that protein's system responds — instead of the three shortcuts the field (and v1)
lean on:

1. **Frequency-as-evidence** — "it's common, so benign." A protein doesn't break because its
   variant is common; frequency is a population accident.
2. **Conservation-as-mechanism** — phyloP/GERP/pLI and the meta-predictors (REVEL/CADD/
   AlphaMissense) that internalize them. A statistical shadow of mechanism, not mechanism.
3. **Binary labels over a continuous reality** — manifesting carriers, incomplete penetrance, and
   compound-het-below-threshold are the continuous surface showing through the labels.

These are **banned from the mechanism call and enforced in CI**: `mechanism_core` cannot import
`population_context`, where any frequency/conservation annotation is walled off. The guarantee is
structural, not aspirational (`tests/test_firewall.py`).

## The functional decision tree (`mechanism_core/functional_call.py`)
```
destabilize the fold / destroy a site?  (a legible "loss corpse")
├─ YES → simple LOF
└─ NO, but perturbs a functional element → ALTERED FUNCTION
     ├─ perturbs OUTPUT machinery (catalysis / binding / assembly) → DN if multimeric
     └─ perturbs the protein's OWN REGULATION (off-switch / brake)  → GAIN
   (nothing engaged → no detected perturbation)
```
**Stability is magnitude, not direction.** A perturbation in a functional region *without* a
destabilization corpse is the gain/DN basin. When the deciding property is missing, the engine
returns **`unresolved` with a stated reason rather than bluffing a sign** — because a confident
wrong answer is worse than an honest "I don't know yet."

## How it knows what it doesn't know
- **Numbering guard** (`sources/uniprot.verify_residue`): every analysis verifies residue identity
  against the gene before computing anything — a confident answer on the wrong substrate is the
  worst failure mode.
- **`unresolved` is a first-class output**, never a silent fallback to a banned proxy.
- **Validation is mechanism-keyed and was run blind** — `truth_set/blind_tests_2026-06-18.yaml`
  records predictions made before the key was revealed: enzymes (right for the right reasons),
  collagen (a documented wrong-axis blind spot, honestly logged), STAT1/3 (honest-unresolved on
  gain-of-function instead of confident-wrong).

## Layout
```
AIv2.0/
  mechanism_core/   schema.py · localize.py · functional_call.py   (NEVER imports population_context)
  sources/          structure.py (burial/charge/pLDDT) · alphafold.py · uniprot.py
  population_context/  WALLED OFF: frequency/conservation, sealed-panel only
  truth_set/        mechanism-keyed validation (incl. the blind tests)
  tests/            import firewall · banned-word guard · schema smoke
  analyze_variant.py   end-to-end CLI         feasibility_probe.py   Step-0 go/no-go
  run_tests.py
```

## Run
```
python3 run_tests.py
python3 analyze_variant.py STAT3 P40763 R382W
```

## Known gaps (stated, not hidden)
- No ΔΔG engine yet → buried-core magnitude is `unresolved`.
- No multimer/assembly-interface ingestion yet → DN-vs-GOF and collagen-assembly calls are
  `unresolved` (the deciding property is the interface, which a monomer cannot provide).
- Burial does not yet distinguish fold-core from functional-cleft packing.

These are the next builds; until they land, the engine says so.
