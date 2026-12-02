# Probe of the rewritten quadrature at OFF-GRID points only (values not used in the test): speed, agreement with the
# closed forms (P1 hard cutoff, P3a = E_3), and dps-30 vs dps-40 stability for the other regulators.
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, time
sys.path.insert(0, str(_REPO / "code/studies/bidoublet_tilt_2026-10/working"))
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import mpmath as mp
import bt_tilt as bt
mp.mp.dps = 30
pts = [(0.0, 3e-9, 0.5), (0.0, 7e-4, 0.93), (2.3e-3, 7e-4, 0.5), (1.7e3, 2.1e-2, 0.5), (3.0, 0.61, 0.97), (0.31, 0.61, 0.5)]
for (a, s, x2) in pts:
    t = time.time(); v, e = bt.D_quad("P1", a, s, x2); c = bt.D_closed(bt.g_P1, a, s, x2)
    t1 = time.time() - t
    t = time.time(); v3, e3 = bt.D_quad("P3a", a, s, x2); c3 = bt.D_closed(bt.g_P3a, a, s, x2)
    t3 = time.time() - t
    print(f"(a,s,x2)=({a},{s},{x2}) P1 rel {float(abs(v-c)/abs(c)):.1e} [{t1:.2f}s]  P3a rel {float(abs(v3-c3)/abs(c3)):.1e} [{t3:.2f}s]", flush=True)
for name in ("P2a", "P2b", "P2c", "P3b", "P3c", "P5", "N1", "N2"):
    worst, tt = 0.0, 0.0
    for (a, s, x2) in pts:
        t = time.time(); v, e = bt.D_quad(name, a, s, x2); tt += time.time() - t
        v40, e40 = bt.D_quad(name, a, s, x2, dps=40)
        worst = max(worst, float(abs(v - v40) / abs(v40)))
    print(f"{name}: max rel diff dps30 vs dps40 {worst:.1e}; mean time {tt/len(pts):.2f} s", flush=True)
