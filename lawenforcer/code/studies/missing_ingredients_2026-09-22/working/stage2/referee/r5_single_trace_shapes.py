"""P4 referee R2: is 'for ANY single trace on the cone, eta > 0 <=> alpha < 0' (P1 headline 5) true?
Test single traces tr(M M^dag)^2 of PS-covariant LINEAR maps M(H) = H + c P6(H) (a fermion whose Yukawa couples to the
(10,1,3) and (6,1,1) parts of H with different strengths), on random cone points; fit (alpha, eta, kappa)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
exec(open('r1_cone_casimir.py', encoding='utf-8').read().split("single = lambda")[0])   # reuse my own helpers (composite, P6, fit3)
for c in (1.0, 0.0, -0.5, -1.0, -1.5, -2.0, -3.0):
    f = lambda H, c=c: np.real(np.trace(np.linalg.matrix_power((H + c*P6(H)).conj().T@(H + c*P6(H)), 2)))
    co, r = fit3(f)
    a, e, k = co
    # fixed-norm preference on delta = d/z^2 in [0, 1/4]: rank one (delta=0) is the global min iff f(delta) > f(0) on (0,1/4]
    ds = np.linspace(1e-4, 0.25, 2001); vals = a + e*ds + k*ds**2
    print("M = H + (%5.2f) P6 H : (alpha, eta, kappa) = %s resid %.1e ; rank one global fixed-norm min: %s" % (c, np.round(co, 6), r, bool(np.all(vals > a))))
