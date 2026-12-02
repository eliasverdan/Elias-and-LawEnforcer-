"""P4 referee: the last in-class loophole of the f0 lock.
Can a cutoff F (with F(0) = f0 > 0) make the flat constant-field spectral potential prefer the RANK-ONE (SM-preserving)
Majorana spectrum at the Majorana scale, WITHOUT making the gauge kinetic form factor negative (a gauge ghost)?

(a) Potential: Tr F(D^2/L^2) ~ sum_i G(m_i), G(m) = int_m^oo (v-m) F(v) dv, G'' = F (checked in r3).
    Li preference at total scale M (fixed Tr D_F^2):  dV(M) = [G(M) + 3 G(0)] - 4 G(M/4) < 0  (rank one vs 4-fold spread).
(b) Gauge two-point form factor of Tr F(D_A^2/L^2) for a Dirac operator (Barvinsky-Vilkovisky non-local heat kernel):
    Tr e^{-s D^2} gauge part ~ int F_mn(-p) [ f_U(s p^2) tr U^2 + f_Omega(s p^2) tr Omega^2 ] F_mn(p),
    f(x) = int_0^1 e^{-xi(1-xi)x} dxi, f_U = f/2, f_Omega = (1-f)/(2x).  For Dirac (spin trace 4): per F^2 the U-part is +1 and the
    Omega-part -1/3 at x = 0 (total +2/3, P1 S-a), so h(x) = f(x) - 4 f_Omega(x).
    Superposing heat kernels, F(u) = int phi(t) e^{-t u} dt, gives the F-only formula (q = p^2/L^2, w = xi(1-xi) q):
        pi(q) = int_0^1 dxi [ F(w) - (2/q) int_0^w F(v) dv ],   pi(0) = (2/3) F(0).
    CHECK: for F = e^{-u} pi(q) must equal h(q) computed directly.
(c) gravity signs: f2 = int F (Einstein-Hilbert, needs > 0), f4 = int u F.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.integrate import quad

def f_(x):
    return quad(lambda xi: np.exp(-xi*(1-xi)*x), 0, 1, limit=200)[0]
def h_(x):
    if x < 1e-8: return 2/3
    return f_(x) - 4*(1 - f_(x))/(2*x)
def pi_of(F, q, umax=np.inf):
    if q < 1e-14: return (2/3)*F(0.0)
    def integrand(xi):
        w = xi*(1-xi)*q
        IF = quad(F, 0, w, limit=200)[0]
        return F(w) - (2/q)*IF
    return quad(integrand, 0, 1, limit=200)[0]
def Iinf(g, a, pts):
    """int_a^oo g, split at break points (quad cannot combine inf with points)"""
    pts = sorted(p for p in pts if p > a)
    edges = [a] + pts + [max(pts[-1] if pts else a, 1.0)*50]
    tot = sum(quad(g, edges[i], edges[i+1], limit=400)[0] for i in range(len(edges)-1))
    return tot + quad(g, edges[-1], np.inf, limit=400)[0]
def G_of(F, m, scale):
    return Iinf(lambda v: (v - m)*F(v), m, [1e-5, 1e-4, 3e-4, 1e-3, scale, 10*scale])
def dV(F, M, scale):
    return (G_of(F, M, scale) + 3*G_of(F, 0.0, scale)) - 4*G_of(F, M/4, scale)

# CHECK (b)
F0 = lambda u: np.exp(-u)
print("CHECK pi(q) (F-only formula) vs h(q) (direct BV) for F = e^-u:")
for q in (0.0, 0.1, 1.0, 10.0, 100.0):
    print("   q = %-6g pi = %.8f  h = %.8f" % (q, pi_of(F0, q), h_(q)))
print("   h positive and decreasing on a grid:", all(h_(x) > 0 for x in np.logspace(-3, 3, 40)), all(np.diff([h_(x) for x in np.logspace(-3, 3, 40)]) < 0))

M = 3e-4   # (m_R/Lambda)^2 with Lambda/m_R = 57
print("\nMajorana scale M = (m_R/Lambda)^2 = %.1e ; dV < 0 means rank one (SM-preserving) preferred" % M)
fams = []
for u0 in (1e-5, 5e-5, 1e-4):
    for u1 in (3e-4, 1e-3, 1e-2, 1.0):
        fams.append(("(1-u/%g) exp(-u/%g)" % (u0, u1), (lambda u, u0=u0, u1=u1: (1 - u/u0)*np.exp(-u/u1)), u1))
# a narrow negative dip on top of a healthy cutoff: e^-u - A exp(-(u-c)^2/(2 s^2))
for A, c, s in ((3.0, 2e-4, 1e-4), (10.0, 2e-4, 1e-4), (3.0, 1.5e-4, 5e-5)):
    fams.append(("e^-u - %g exp(-(u-%g)^2/2(%g)^2)" % (A, c, s), (lambda u, A=A, c=c, s=s: np.exp(-u) - A*np.exp(-(u - c)**2/(2*s*s))), 1.0))
print("%-44s %11s %11s %9s | gauge form factor pi(q)/pi(0) at q/M = 0.5, 1, 2, 4, 8, 16, 64 | min" % ("F(u)", "f2=intF", "f4", "dV(M)"))
qs = [0.5, 1, 2, 4, 8, 16, 64]
for name, F, sc in fams:
    f2 = Iinf(F, 0.0, [1e-5, 1e-4, 1e-3, sc, 10*sc])
    f4 = Iinf(lambda u: u*F(u), 0.0, [1e-5, 1e-4, 1e-3, sc, 10*sc])
    d = dV(F, M, sc)
    p0 = pi_of(F, 0.0); pis = [pi_of(F, r*M)/p0 for r in qs]
    print("%-44s %11.3e %11.3e %9.2e | %s | %.3f" % (name, f2, f4, d, " ".join("%7.3f" % x for x in pis), min(pis)))
print("\nReading: a row with dV < 0 (Li at the Majorana scale) AND all pi > 0 would be a counterexample to the all-orders f0 lock.")
print("DONE")
