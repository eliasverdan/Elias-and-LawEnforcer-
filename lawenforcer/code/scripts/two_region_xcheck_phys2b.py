"""xcheck physics part 2, runner.  two_region_xcheck_phys2.py run1 (section D) stopped with NameError: the module
does not define TS.  This runner supplies TS = (0.3, 1, 3) to that module (unchanged) and runs its sections.
Run:  python two_region_xcheck_phys2b.py [D|E]
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
import two_region_xcheck_phys2 as p2

if __name__ == "__main__":
    p2.TS = (0.3, 1.0, 3.0)
    which = sys.argv[1] if len(sys.argv) > 1 else "DE"
    np.set_printoptions(linewidth=170)
    if "D" in which:
        p2.sec_D()
    if "E" in which:
        p2.sec_E()
