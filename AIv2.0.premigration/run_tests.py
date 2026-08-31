#!/usr/bin/env python3
"""Plain test runner (no pytest dependency) for the AdaptiveInterpreter 2.0 foundation.
Runs the executable-epistemology gates: import firewall, banned words, schema smoke."""
import sys, pathlib, importlib, traceback

ROOT = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

def main():
    test_dir = ROOT / "tests"
    passed = failed = 0
    for f in sorted(test_dir.glob("test_*.py")):
        mod = importlib.import_module(f"tests.{f.stem}")
        for name in dir(mod):
            if name.startswith("test_"):
                fn = getattr(mod, name)
                if callable(fn):
                    try:
                        fn()
                        print(f"  ✓ {f.stem}.{name}")
                        passed += 1
                    except Exception:
                        print(f"  ✗ {f.stem}.{name}")
                        traceback.print_exc()
                        failed += 1
    print(f"\n{passed} passed, {failed} failed")
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    (ROOT / "tests" / "__init__.py").touch(exist_ok=True)
    main()
