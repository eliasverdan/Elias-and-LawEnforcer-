"""
Auditor F, check F4: the exact flat-space spectral-action density for constant finite fields
(RS lem:density l.1621, prop:notree l.1647; RA prop:no-tree-vacuum).
 1. Spectrum of D(p)^2 for D = gamma^mu p_mu (x) 1 + gamma5 (x) D_F built as an explicit matrix:
    p^2 + mu_i, each 4 times (spin factor). Control: D = gamma.p (x) 1 + 1 (x) D_F must fail.
 2. Density by direct radial 4D quadrature vs (Lambda^4/4pi^2) sum F(mu/Lambda^2), several cutoffs.
    Controls: 1/(8 pi^2) normalisation or spin factor 2 must fail.
 3. Monotonicity along rays for f >= 0 at random (phi, H); control: a sign-changing cutoff that is not monotone.
 4. Truncation: stationary point s* = f2/f0; exact slopes at s* (RA: -0.368, -0.186, -0.222).
 5. Compact support: beyond sup supp f the density is flat (stationary points exist above the cutoff).
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import erfc
rng = np.random.default_rng(5)
OUT = []
def rep(s): print(s); OUT.append(s)
# finite model (RS sec:finitegeom), one family
def pidx(I, s): return 4*I + s
T = np.zeros((16, 8))
for I in range(4):
    for a in range(2):
        T[pidx(I, 2+a), 2*I + a] = 1.0
def D_E(phi, H):
    A = np.kron(np.eye(4), np.block([[np.zeros((2,2)), phi],[phi.conj().T, np.zeros((2,2))]]))
    M = T @ H @ T.T
    return np.block([[A, M],[M.conj().T, np.conj(A)]])
def rc(*s): return rng.normal(size=s) + 1j*rng.normal(size=s)
phi = 0.3*rc(2,2); H = 0.4*rc(8,8); H = H + H.T
DF = D_E(phi, H)
mu = np.linalg.eigvalsh(DF@DF)
# 1. explicit spectrum
s0 = np.eye(2); s1 = np.array([[0,1],[1,0]],complex); s2 = np.array([[0,-1j],[1j,0]]); s3 = np.diag([1.,-1]).astype(complex)
g = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s2, s0)]
g5 = g[0]@g[1]@g[2]@g[3]
g5 = g5 if np.linalg.norm(g5@g5 - np.eye(4)) < 1e-12 else 1j*g5
p = rng.normal(size=4)
Dp = sum(p[m]*np.kron(g[m], np.eye(32)) for m in range(4)) + np.kron(g5, DF)
ev = np.sort(np.linalg.eigvalsh(Dp@Dp))
pred = np.sort(np.repeat(p@p + mu, 4))
rep(f"[{'PASS' if np.allclose(ev, pred, atol=1e-9) else 'FAIL'}] spec D(p)^2 = p^2 + spec D_F^2, each x4 (gamma5 (x) D_F)")
Dc = sum(p[m]*np.kron(g[m], np.eye(32)) for m in range(4)) + np.kron(np.eye(4), DF)
evc = np.sort(np.linalg.eigvalsh(Dc@Dc))
rep(f"[{'PASS' if not np.allclose(evc, pred, atol=1e-6) else 'FAIL'}] control: 1 (x) D_F instead of gamma5 (x) D_F breaks it (max dev {np.max(np.abs(evc-pred)):.3f})")
# 2. density
cutoffs = {
  "exp": (lambda v: np.exp(-v), np.inf),
  "gauss": (lambda v: np.exp(-v*v), np.inf),
  "rational(1+v)^-3": (lambda v: (1+v)**-3, np.inf),
  "sharp": (lambda v: 1.0*(v < 1.0), 1.0),
  "smooth-compact": (lambda v: (1 - v)**3*(v < 1.0), 1.0),
}
def F_of(f, top, m):
    if top == np.inf:
        return quad(lambda v: (v - m)*f(v), m, np.inf, limit=400)[0]
    if m >= top: return 0.0
    return quad(lambda v: (v - m)*f(v), m, top, limit=400)[0]
Lam = 1.7
ok = True
for name, (f, top) in cutoffs.items():
    exact = Lam**4/(4*np.pi**2)*sum(F_of(f, top, x/Lam**2) for x in mu)
    # direct: int d^4p/(2pi)^4 4 sum f((p^2+mu)/L^2) = (2 pi^2/(2pi)^4) int p^3 dp ...
    def integrand(P):
        return P**3*sum(f((P*P + x)/Lam**2) for x in mu)
    if top == np.inf:
        direct = 4*2*np.pi**2/(2*np.pi)**4*quad(integrand, 0, np.inf, limit=800)[0]
    else:
        # integrate piecewise between the kinks P = sqrt(top*Lam^2 - mu) of the compactly supported cutoff
        kinks = sorted(set([0.0] + [np.sqrt(top*Lam**2 - x) for x in mu if top*Lam**2 - x > 0]))
        direct = 4*2*np.pi**2/(2*np.pi)**4*sum(quad(integrand, a, b, limit=400, epsabs=1e-13, epsrel=1e-12)[0] for a, b in zip(kinks[:-1], kinks[1:]))
    good = abs(direct - exact) < 1e-6*abs(exact)
    ok &= good
    wrong1 = Lam**4/(8*np.pi**2)*sum(F_of(f, top, x/Lam**2) for x in mu)
    rep(f"   {name:18s}: direct {direct:.10f}  formula {exact:.10f}  {'ok' if good else 'MISMATCH'};  control 1/(8pi^2): {'rejected' if abs(direct-wrong1) > 1e-3*abs(exact) else 'NOT rejected'}")
rep(f"[{'PASS' if ok else 'FAIL'}] density = (Lambda^4/4pi^2) sum_mu F(mu/Lambda^2), F(m) = int_m^inf (v-m) f(v) dv")
# 3. monotonicity along rays (f >= 0) and control with sign-changing cutoff
def dens(f, top, t, DF):
    lam = np.linalg.eigvalsh(DF@DF)
    return sum(F_of(f, top, t*t*x) for x in lam)
okm = True
for trial in range(6):
    ph = 0.5*rc(2,2); Hh = 0.5*rc(8,8); Hh = Hh + Hh.T
    D = D_E(ph, Hh)
    for name in ("exp", "rational(1+v)^-3", "smooth-compact"):
        f, top = cutoffs[name]
        ts = np.linspace(0.05, 3.0, 40)
        vals = np.array([dens(f, top, t, D) for t in ts])
        okm &= np.all(np.diff(vals) <= 1e-12)
rep(f"[{'PASS' if okm else 'FAIL'}] exact density non-increasing along rays t D_F for f >= 0 (random phi, H; 3 cutoffs)")
fsc = lambda v: np.exp(-v)*np.cos(3*v)        # admissible sign-changing cutoff
ts = np.linspace(0.05, 3.0, 60)
vals = np.array([dens(fsc, np.inf, t, DF) for t in ts])
rep(f"[{'PASS' if np.any(np.diff(vals) > 1e-9) else 'FAIL'}] control: sign-changing f = e^-v cos 3v is not monotone along the ray")
# 4. truncation stationary points and exact slopes
for name, f, f0, f2 in (("exp", lambda v: np.exp(-v), 1.0, 1.0),
                        ("gauss", lambda v: np.exp(-v*v), 1.0, np.sqrt(np.pi)/2),
                        ("rational(1+v)^-3", lambda v: (1+v)**-3, 1.0, 0.5)):
    s = f2/f0
    slope = -quad(f, s, np.inf)[0]
    rep(f"   {name:18s}: s* = f2/f0 = {s:.3f}, exact F'(s*) = {slope:.3f}")
rep("   record RA prop:no-tree-vacuum: -0.368, -0.186, -0.222 at s* = 1.000, 0.886, 0.500")
# c2, c4 from the Taylor expansion of the density: (L^4/4pi^2)[f4 - f2 s + f0 s^2/2]
rep("   Taylor: (L^4/4pi^2) sum [f4 - f2 mu/L^2 + f0 mu^2/(2L^4)] => c2 = f2 L^2/(4 pi^2) = 4 f2 L^2/(16 pi^2), c4 = f0/(8 pi^2) = 2 f0/(16 pi^2)")
# 5. compact support: flat beyond the cutoff
f, top = cutoffs["smooth-compact"]
lam = np.linalg.eigvalsh(DF@DF); lmin = np.min(lam[lam > 1e-9])
tbig = 1.05*np.sqrt(top/lmin)
d1 = dens(f, top, tbig, DF); d2 = dens(f, top, 1.3*tbig, DF)
rep(f"[{'PASS' if abs(d1-d2) < 1e-14 else 'FAIL'}] compact f: density constant (= {d1:.3e}) once every nonzero t^2 mu exceeds sup supp f  -> stationary points exist above the cutoff")
with open(__file__.replace('.py','_output.txt'), 'w') as fh:
    fh.write("\n".join(OUT) + "\n")
