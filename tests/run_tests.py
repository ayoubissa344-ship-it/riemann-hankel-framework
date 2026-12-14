"""Dependency-free runner (pytest also works): python tests/run_tests.py"""
import os, sys, time, traceback
sys.path.insert(0, os.path.dirname(__file__))
import test_rhh, test_certificate, test_repro_consistency
fails = 0
for mod in (test_rhh, test_certificate, test_repro_consistency):
    for name in sorted(n for n in dir(mod) if n.startswith("test_")):
        t = time.time()
        try:
            getattr(mod, name)()
            print("PASS %-44s %.1fs" % (mod.__name__ + "." + name, time.time() - t))
        except Exception:
            fails += 1
            print("FAIL", mod.__name__, name); traceback.print_exc()
print("\n%s" % ("ALL TESTS PASSED" if not fails else "%d FAILED" % fails))
sys.exit(1 if fails else 0)
