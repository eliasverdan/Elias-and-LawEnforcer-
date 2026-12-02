"""xcheck: corrected exact scalar-step evaluator (v2) + re-run of the C2 table and of the commuting-channel check of
C4 cases (a), (b).

Why v2: scalar_exact_heat in two_region_xcheck_engine.py (v1) selects the branch of k = sqrt(m^2 - E) with an
imaginary regulator -i 1e-40.  When one mass is zero there is a half-bound state (a pole at the branch point
E = 0); tanh-sinh then samples E ~ 1e-30 and picks up an uncontrolled fraction of that pole on top of the explicit
+1/2 (run1 logs: 5e-6 error for m = 0 -> 1, O(1) error for m = 0 -> 10).  v2 uses the exact boundary values
k = sqrt(m^2 - E) (E < m^2), k = -i sqrt(E - m^2) (E > m^2) with no regulator, so the pole is counted once, by the
explicit half-residue.  The contour engine itself is unaffected (it agrees with finite differences to 1e-9).
Run:  python two_region_xcheck_scalar.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
import mpmath as mpm
from two_region_xcheck_engine import *

def _k(m, E):
    d = m*m - E
    return mpm.sqrt(d) if d >= 0 else -1j*mpm.sqrt(-d)

def scalar_exact_heat_v2(m1, m2, t, g=None):
    """exact 2-component 1D interface trace of a scalar Dirac mass step m1 -> m2:
    sum over bound states + half-bound states (1/2 each) - 1/4 per threshold pole and block
    + (1/pi) Int Im T_1(E + i0) g(E) dE."""
    mpm.mp.dps = 30
    m1 = mpm.mpf(m1); m2 = mpm.mpf(m2); t = mpm.mpf(t)
    if g is None:
        g = lambda E: mpm.e**(-t*E)
    a2, b2 = sorted([m1*m1, m2*m2])
    total = mpm.mpf(0)
    for s in (+1, -1):
        def ImT(E):
            k1 = _k(m1, E); k2 = _k(m2, E)
            val = (1/(2*k1) + 1/(2*k2))/(k1 + k2 + s*(m2 - m1))
            return mpm.im(val)*g(E)/mpm.pi
        pts = [a2, b2] if b2 > a2 else [a2]
        total += mpm.quad(ImT, pts + [mpm.inf])
        total += -(g(m1*m1) + g(m2*m2))/4
    if m1*m2 < 0:
        total += g(0)                       # Jackiw-Rebbi zero mode
    elif m1*m2 == 0 and m1 != m2:
        total += g(0)/2                     # half-bound state at the massless threshold
    return float(total)

if __name__ == "__main__":
    TS = (0.3, 1.0, 3.0)
    print("C2 table with the v2 exact evaluator (contour engine: parabola b=1, nb=10)")
    worst = 0.0
    for (m1, m2) in ((0.5, 1.5), (1.2, 0.3), (1.0, -1.0), (-0.7, 2.0), (0.3, -2.5), (0.0, 1.0), (0.0, 10.0), (1.0, 11.0), (2.0, 0.0)):
        obj = Interface(np.array([[0, m1], [m1, 0]], complex), np.array([[0, m2], [m2, 0]], complex))
        for t in TS:
            a = heat_parabola(obj, t)[0][0]; ex = 2*scalar_exact_heat_v2(m1, m2, t)
            r = abs(a - ex)/abs(ex); worst = max(worst, r)
            print(f"  m1={m1:5.2f} m2={m2:6.2f} t={t}: contour {a: .13f}   exact(v2) {ex: .13f}   rel {r:.1e}")
    print(f"  C2 worst relative deviation (v2): {worst:.1e} -> {'PASS' if worst < 1e-4 else 'FAIL'} (tolerance 1e-4)")

    print("\nC4 (a), (b): commuting cases, joint eigenchannels summed with the v2 exact evaluator (M = 10, t = 1)")
    s2 = 1/np.sqrt(2)
    for name, H in (("(a) cone rank one", composite(cone_X(1, 0))), ("(b) cone max spread", composite(cone_X(s2, s2)))):
        Din = DE(np.zeros((2, 2)), H); Dout = Din + 10.0*P_A
        Z = Din + np.pi*Dout
        e, U = np.linalg.eigh(Z)
        a = np.real(np.diag(dag(U) @ Din @ U)); b = np.real(np.diag(dag(U) @ Dout @ U))
        tot = 0.0; chans = []
        for m1, m2 in zip(a, b):
            m1 = 0.0 if abs(m1) < 1e-12 else float(np.round(m1, 14)); m2 = 0.0 if abs(m2) < 1e-12 else float(np.round(m2, 14))
            if abs(m1 - m2) < 1e-14:
                continue
            chans.append((round(m1, 6), round(m2, 6)))
            tot += scalar_exact_heat_v2(m1, m2, 1.0)
        eng = heat_parabola(Interface(Din, Dout), 1.0)[0][0]
        from collections import Counter
        print(f"  {name}: channels (m_in -> m_out) x multiplicity: {dict(Counter(chans))}")
        print(f"     exact channel sum {tot:.13f}   32x32 contour engine {eng:.13f}   rel {abs(tot - eng)/abs(eng):.1e}")
