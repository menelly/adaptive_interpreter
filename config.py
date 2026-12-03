"""
📜 AdaptiveInterpreter Configuration
Centralized configuration for all paths and settings.

Override any path via environment variables:
  - ADAPTIVE_DATA_PATH         (base directory for AlphaFold / gnomAD data)
  - ALPHAFOLD_STRUCTURES_PATH  (directory of AlphaFold PDB/mmCIF structures)
  - GNOMAD_DATA_PATH           (optional offline gnomAD directory)
  - CONSERVATION_DATA_PATH     (directory containing hg38.phyloP100way.bw)
"""

import os
from pathlib import Path

# --- Base Paths ---
_default_base = Path("/mnt/Arcana") if Path("/mnt/Arcana").exists() else Path.home() / "adaptive_interpreter_data"
BASE_DATA_PATH = Path(os.environ.get("ADAPTIVE_DATA_PATH", str(_default_base)))

# --- Specific Data Paths ---
ALPHAFOLD_STRUCTURES_PATH = Path(
    os.environ.get("ALPHAFOLD_STRUCTURES_PATH", str(BASE_DATA_PATH / "alphafold_human" / "structures"))
)
# Backwards-compatible alias for legacy imports
ALPHAODL_STRUCTURES_PATH = ALPHAFOLD_STRUCTURES_PATH

GNOMAD_DATA_PATH = Path(
    os.environ.get("GNOMAD_DATA_PATH", str(BASE_DATA_PATH / "gnomad"))
)

_default_conservation = (
    Path("/home/Ace/conservation_data")
    if Path("/home/Ace/conservation_data").exists()
    else Path.home() / "conservation_data"
)
CONSERVATION_DATA_PATH = Path(
    os.environ.get("CONSERVATION_DATA_PATH", str(_default_conservation))
)
RESOURCES_PATH = Path(__file__).parent / "resources"
