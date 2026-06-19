"""CI import-firewall: mechanism_core MUST NOT import population_context (spec §7/§14.6).
The whole "right for the right reasons" guarantee rests on frequency/conservation being
*unreachable* from a mechanism call. We enforce it by AST, not by good intentions."""
import ast, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
MECH = ROOT / "mechanism_core"
FORBIDDEN = "population_context"


def _offending_imports(pyfile: pathlib.Path):
    tree = ast.parse(pyfile.read_text(encoding="utf-8"), filename=str(pyfile))
    bad = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if FORBIDDEN in a.name:
                    bad.append(f"{pyfile.name}:{node.lineno} import {a.name}")
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if FORBIDDEN in mod:
                bad.append(f"{pyfile.name}:{node.lineno} from {mod} import ...")
    return bad


def test_mechanism_core_does_not_import_population_context():
    offences = []
    for py in MECH.rglob("*.py"):
        offences += _offending_imports(py)
    assert not offences, (
        "FIREWALL BREACH — mechanism_core imported population_context:\n  "
        + "\n  ".join(offences)
        + "\nFrequency/conservation must be UNREACHABLE from a mechanism call (§14.6)."
    )
