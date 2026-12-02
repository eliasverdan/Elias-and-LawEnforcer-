_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, time
sys.path.insert(0, str(_REPO / "code/studies/bidoublet_tilt_2026-10/working"))
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import mpmath as mp
import bt_tilt as bt
# timing probe only, at a point off the frozen grid; the value is not used
for name in ("P1", "P2a", "P3a", "P3b"):
    for md in (8, 6):
        t = time.time()
        mp.mp.dps = 30
        cls, kind, spec = bt.QUAD_REGS[name]
        with mp.workdps(30):
            pass
        v = bt.D_quad(name, 0.003, 0.0007, 0.5)
        print(name, "maxdegree(script)=8" if md == 8 else "", f"{time.time()-t:.2f} s", mp.nstr(v[0], 8), mp.nstr(v[1], 3), flush=True)
        break
