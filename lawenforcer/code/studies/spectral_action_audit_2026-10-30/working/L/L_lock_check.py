"""
Auditor L, 30 Oct 2026.  Independent numerical test of RS prop:schur and thm:lock (claims L1, L2).
Written from the auditor's own derivation; uses no record script.

Conventions (auditor's derivation, agree with RS lem:density):
  density per unit volume = Lambda^4/(4 pi^2) * sum_{mu in spec D_F^2} F(mu/Lambda^2),
  F(m) = int_m^inf (v-m) f(v) dv,  F'' = f,  F'(0) = -int_0^inf f = -f2.
  pi_f(q) = 4 int_0^1 xi(1-xi) f(xi(1-xi) q) dxi  =  int_0^1 (1-t^2) f(q(1-t^2)/4) dt.
Lambda = 1 throughout.

Sections
  S1  lem:density spectrum for phi = 0 (and control phi != 0) on the record's D_E(phi,H) (RS l.1150).
  S2  Takagi values on the composite cone H(X)_{(Ia),(Jb)} = X_{Ja} X_{Ib}: (x^2, y^2, xy, xy).
  S3  random cutoffs (positive, completely monotone, non-monotone positive, sign-changing,
      damped-oscillating, compact C^2 bumps): D = V(M,0..0) - V(m'), three ways
      (direct; kernel int f K; lock int mu pi_f(4s)), mu >= 0, and the implication
      D < 0  =>  pi_f < 0 somewhere on (0, 4M].
  S4  controls that must fail: pi_f(2s) in place of pi_f(4s); a rank-two "top" spectrum
      (the Abel weight goes negative and a ghost-free cutoff reverses the order).
  S5  Dirac (bidoublet) blocks ON: full spec D_E(phi,H)^2, rank-one vs cone spread at equal
      ||H|| and equal phi.  Does the lock survive?  Scaling with |phi|/m_R.
  S6  three families on one product line, H = h (x) Y.
  S7  unconstrained minimisation on the phi = 0 arena and the bound V >= N min F with phi on.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss

rng = np.random.default_rng(3010)
GL8 = leggauss(8)
GLT = leggauss(1500)   # for pi_f in the t-variable

# ============================================================== cutoff objects
class Cutoff:
    """sum of atoms; each atom provides f(u) and F(m) exactly"""
    def __init__(self, atoms, label):
        self.atoms = atoms; self.label = label
    def f(self, u):
        u = np.asarray(u, float); out = np.zeros_like(u)
        for a in self.atoms:
            out = out + a.f(u)
        return out
    def F(self, m):
        m = np.asarray(m, float); out = np.zeros_like(m)
        for a in self.atoms:
            out = out + a.F(m)
        return out
    def pi(self, q):
        q = np.atleast_1d(np.asarray(q, float))
        t = 0.5 * (GLT[0] + 1.0); w = 0.5 * GLT[1]
        arg = np.outer(q, (1 - t * t) / 4.0)
        return (self.f(arg) * (1 - t * t)) @ w
    def breakpoints(self):
        b = []
        for a in self.atoms:
            b += a.breaks()
        return b

class Exp:
    def __init__(self, c, tau): self.c, self.tau = c, tau
    def f(self, u): return self.c * np.exp(-self.tau * u)
    def F(self, m): return self.c * np.exp(-self.tau * m) / self.tau ** 2
    def breaks(self): return []

class DampOsc:
    def __init__(self, c, a, om, ph): self.c, self.a, self.om, self.ph = c, a, om, ph
    def f(self, u): return self.c * np.exp(-self.a * u) * np.cos(self.om * u + self.ph)
    def F(self, m):
        z = self.a - 1j * self.om
        return np.real(self.c * np.exp(1j * self.ph) * np.exp(-z * m) / z ** 2)
    def breaks(self): return []

class Power:
    def __init__(self, c, s, n): self.c, self.s, self.n = c, s, n
    def f(self, u): return self.c * (1 + u / self.s) ** (-self.n)
    def F(self, m): return self.c * self.s ** 2 * (1 + m / self.s) ** (2 - self.n) / ((self.n - 1) * (self.n - 2))
    def breaks(self): return []

class Bump:
    """c (1-x^2)^3 on |x|<1, x = (u-u0)/w : a C^2 compactly supported atom"""
    def __init__(self, c, u0, w): self.c, self.u0, self.w = c, u0, w
    def f(self, u):
        x = (np.asarray(u, float) - self.u0) / self.w
        return np.where(np.abs(x) < 1, self.c * (1 - x * x) ** 3, 0.0)
    def F(self, m):
        m_arr = np.asarray(m, float); flat = np.atleast_1d(m_arr).ravel()
        hi = self.u0 + self.w
        lo = np.maximum(flat, self.u0 - self.w)
        ok = lo < hi
        half = 0.5 * (hi - lo)[:, None]; mid = 0.5 * (hi + lo)[:, None]
        xs = half * GL8[0][None, :] + mid
        vals = np.sum(GL8[1][None, :] * (xs - flat[:, None]) * self.f(xs), axis=1) * half[:, 0]
        vals = np.where(ok, vals, 0.0)
        return vals.reshape(m_arr.shape)
    def breaks(self): return [self.u0 - self.w, self.u0 + self.w]

def random_cutoff(kind):
    if kind == "cm-positive":
        atoms = [Exp(abs(rng.normal()) + 0.05, 10 ** rng.uniform(-0.7, 1.3)) for _ in range(rng.integers(1, 4))]
        if rng.random() < 0.5:
            atoms.append(Power(abs(rng.normal()) + 0.05, 10 ** rng.uniform(-0.5, 0.5), rng.uniform(2.5, 5)))
    elif kind == "nonmono-positive":
        atoms = [Exp(0.05 + 0.2 * rng.random(), 1.0)]
        for _ in range(rng.integers(1, 4)):
            atoms.append(Bump(abs(rng.normal()) + 0.1, rng.uniform(0.0, 2.0), 10 ** rng.uniform(-1.5, -0.2)))
    elif kind == "exp-signchg":
        atoms = [Exp(rng.normal(), 10 ** rng.uniform(-0.7, 1.5)) for _ in range(rng.integers(2, 5))]
    elif kind == "damped-osc":
        atoms = [DampOsc(1.0, 10 ** rng.uniform(-0.6, 0.7), rng.uniform(0, 40), rng.uniform(0, 2 * np.pi))]
        if rng.random() < 0.5:
            atoms.append(Exp(rng.normal(), 10 ** rng.uniform(-0.5, 1)))
    elif kind == "bump-signchg":
        atoms = [Bump(rng.normal(), rng.uniform(0.0, 1.5), 10 ** rng.uniform(-1.5, -0.2)) for _ in range(rng.integers(2, 5))]
        atoms.append(Exp(rng.normal() * 0.3, 1.0))
    return Cutoff(atoms, kind)

# ============================================================== kernel, Abel weight, lock integral
def V8(C, m):
    m = np.asarray(m, float)
    return float(np.sum(C.F(m)))

def K_of_u(u, top, mp):
    """K(u) = sum (top_i - u)_+ - sum (mp_k - u)_+  (top = rank-one (M,0..0) in thm:lock)"""
    u = np.atleast_1d(np.asarray(u, float)).ravel()
    top = np.asarray(top, float); mp = np.asarray(mp, float)
    return np.clip(top[None, :] - u[:, None], 0, None).sum(1) - np.clip(mp[None, :] - u[:, None], 0, None).sum(1)

def abel_mu(s, top, mp):
    """mu(s) = s^{3/2} g(s), g = -(1/pi) int_s^Mx R'(u)(u-s)^{-1/2} du, R = 2K/u.
       Between breakpoints K(u) = alpha - beta u, so R' = -2 alpha/u^2 (alpha = intercept).
       s^{3/2} int u^{-2}(u-s)^{-1/2} du has antiderivative sqrt(s(u-s))/u + arctan(sqrt((u-s)/s))."""
    top = np.asarray(top, float); mp = np.asarray(mp, float)
    s = np.atleast_1d(np.asarray(s, float)).ravel()
    Mx = max(top.max(), mp.max())
    bps = np.unique(np.concatenate([[0.0, Mx], top[top > 0], mp[mp > 0]]))
    bps = bps[bps <= Mx]
    def Gs(u, s):
        d = np.maximum(u - s, 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            val = np.sqrt(s * d) / u + np.arctan(np.sqrt(d / s))
        return np.where(u > 0, val, 0.0)
    tot = np.zeros_like(s)
    for j in range(len(bps) - 1):
        a, b = bps[j], bps[j + 1]
        mid = 0.5 * (a + b)
        alpha = np.sum(top[top > mid]) - np.sum(mp[mp > mid])
        if alpha == 0.0:
            continue
        lo = np.maximum(a, s)
        contrib = alpha * (Gs(np.full_like(s, b), s) - Gs(lo, s))
        tot += np.where(b > s, contrib, 0.0)
    return 2.0 / np.pi * tot

def int_fK(C, top, mp, n=400):
    top = np.asarray(top, float); mp = np.asarray(mp, float)
    Mx = max(top.max(), mp.max())
    bps = np.unique(np.concatenate([[0.0, Mx], top[top > 0], mp[mp > 0],
                                    [b for b in C.breakpoints() if 0 < b < Mx]]))
    x, w = leggauss(n); tot = 0.0
    for a, b in zip(bps[:-1], bps[1:]):
        us = 0.5 * (b - a) * x + 0.5 * (a + b)
        tot += 0.5 * (b - a) * np.sum(w * C.f(us) * K_of_u(us, top, mp))
    return tot

def int_mu_pi(C, top, mp, scale=4.0, n=200):
    top = np.asarray(top, float); mp = np.asarray(mp, float)
    Mx = max(top.max(), mp.max())
    bps = np.unique(np.concatenate([[0.0, Mx], top[top > 0], mp[mp > 0]]))
    x, w = leggauss(n); tot = 0.0
    for a, b in zip(bps[:-1], bps[1:]):
        # mu has square-root behaviour at breakpoints: use s = a + (b-a) * ((1+x)/2)^2 near a ... simple: split in two
        for (aa, bb) in ((a, 0.5 * (a + b)), (0.5 * (a + b), b)):
            ss = 0.5 * (bb - aa) * x + 0.5 * (aa + bb)
            tot += 0.5 * (bb - aa) * np.sum(w * abel_mu(ss, top, mp) * C.pi(scale * ss))
    return tot

def abel_identity_residual(top, mp, nu=6):
    """check K(u) = int_u^Mx mu(s) k_{4s}(u) ds,  k_{4s}(u) = (u/2) s^{-3/2} (s-u)^{-1/2}"""
    top = np.asarray(top, float); mp = np.asarray(mp, float)
    Mx = max(top.max(), mp.max())
    x, w = leggauss(400); worst = 0.0
    for u in rng.uniform(0.02, 0.98, nu) * Mx:
        T = np.sqrt(Mx - u)
        ts = 0.5 * T * (x + 1); ws = 0.5 * T * w
        s = u + ts ** 2
        val = u * np.sum(ws * abel_mu(s, top, mp) * s ** -1.5)
        Ku = K_of_u(u, top, mp)[0]
        worst = max(worst, abs(val - Ku) / max(abs(Ku), 1e-14 * Mx))
    return worst

# ============================================================== record's finite Dirac operator
def DE(phi, H):
    """RS l.1150: D_E = [[A, M],[M^dag, conj A]], A = 1_4 (x) [[0,phi],[phi^dag,0]], M = T H T^T"""
    blk = np.zeros((4, 4), complex); blk[0:2, 2:4] = phi; blk[2:4, 0:2] = phi.conj().T
    A = np.kron(np.eye(4), blk)
    T = np.zeros((16, 8))
    for I in range(4):
        for a in range(2):
            T[4 * I + 2 + a, 2 * I + a] = 1.0
    Mm = T @ H @ T.T
    return np.block([[A, Mm], [Mm.conj().T, A.conj()]])

def H_of_X(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2 * I + a, 2 * J + b] = X[J, a] * X[I, b]
    return H

def takagi(H):
    return np.sort(np.linalg.svd(H, compute_uv=False))[::-1]

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# ============================================================== S1
P("=" * 100); P("S1  lem:density: phi = 0 spectrum of D_E^2 = Takagi^2 twice + 16 zeros"); P("=" * 100)
worst = 0.0
for _ in range(20):
    Hr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hr = Hr + Hr.T
    ev = np.sort(np.linalg.eigvalsh(DE(np.zeros((2, 2)), Hr)) ** 2)
    sig = takagi(Hr)
    pred = np.sort(np.concatenate([sig ** 2, sig ** 2, np.zeros(16)]))
    worst = max(worst, np.max(np.abs(ev - pred)) / np.max(pred))
P("phi = 0  : max rel. deviation over 20 random H  = %.2e" % worst)
phi = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
ev = np.sort(np.linalg.eigvalsh(DE(phi, Hr)) ** 2)
pred = np.sort(np.concatenate([sig ** 2, sig ** 2, np.zeros(16)]))
P("control phi != 0: deviation = %.2e (must be O(1): the Takagi formula fails with the bidoublet on)" % (np.max(np.abs(ev - pred)) / np.max(pred)))
# trace additivity used for the equal-norm comparison with phi on
P("Tr D_E^2 = 16 tr(phi phi^dag) + 2 tr(H H^dag)? dev = %.2e" % abs(np.trace(DE(phi, Hr) @ DE(phi, Hr)).real
  - 16 * np.trace(phi @ phi.conj().T).real - 2 * np.trace(Hr @ Hr.conj().T).real))

# ============================================================== S2
P(""); P("=" * 100); P("S2  composite cone Takagi values (x^2, y^2, xy, xy), norm z^2"); P("=" * 100)
worst = 0.0
for _ in range(20):
    X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    s = np.linalg.svd(X, compute_uv=False); x, y = s[0], s[1]
    tk = takagi(H_of_X(X))
    pred = np.sort(np.array([x * x, y * y, x * y, x * y, 0, 0, 0, 0]))[::-1]
    worst = max(worst, np.max(np.abs(tk - pred)) / tk[0])
P("max rel. deviation over 20 random X: %.2e" % worst)
X1 = np.zeros((4, 2), complex); X1[3, 0] = 1.3
P("rank-one X (nu_R line): Takagi =", np.round(takagi(H_of_X(X1)), 12), " (one nonzero = x^2 = %.4f)" % (1.3 ** 2))

# ============================================================== S3
P(""); P("=" * 100); P("S3  random-cutoff scan, phi = 0: identity, mu >= 0, implication"); P("=" * 100)
kinds = ["cm-positive", "nonmono-positive", "exp-signchg", "damped-osc", "bump-signchg"]
stats = {k: dict(n=0, pref=0, pref_noghost=0, id_dev=0.0, mu_min=np.inf, ker_dev=0.0) for k in kinds}
n_identity = 0
for kind in kinds:
    for icut in range(30):
        C = random_cutoff(kind)
        for icmp in range(8):
            M = 10 ** rng.uniform(-3, 0.3)
            if rng.random() < 0.5:   # cone spread
                r = rng.uniform(0.02, 1.0); x2 = 1 / (1 + r * r); y2 = r * r / (1 + r * r)   # x^2 + y^2 = 1
                mp = np.array([x2 * x2, y2 * y2, x2 * y2, x2 * y2, 0, 0, 0, 0]) * M
            else:                    # linear-field spread, random support
                kk = rng.integers(2, 9); w = rng.dirichlet(np.ones(kk) * rng.uniform(0.2, 3))
                mp = np.zeros(8); mp[:kk] = w * M
            top = np.zeros(8); top[0] = M
            Dd = V8(C, top) - V8(C, mp)
            st = stats[kind]; st["n"] += 1
            # kernel form
            Dk = int_fK(C, top, mp)
            st["ker_dev"] = max(st["ker_dev"], abs(Dk - Dd) / max(abs(Dd), 1e-13 * M * M))
            # mu >= 0 on a grid
            sg = np.linspace(0, M, 60)[1:-1]
            st["mu_min"] = min(st["mu_min"], float(np.min(abel_mu(sg, top, mp)) / M))
            # full lock identity on a subset (expensive)
            if icmp < 2:
                Dl = int_mu_pi(C, top, mp)
                st["id_dev"] = max(st["id_dev"], abs(Dl - Dk) / max(abs(Dk), 1e-13 * M * M)); n_identity += 1
            if Dd < 0:
                st["pref"] += 1
                qs = np.concatenate([np.linspace(0, 4 * M, 800), 4 * M * np.logspace(-6, 0, 400)])
                if np.min(C.pi(qs)) >= 0:
                    st["pref_noghost"] += 1
P("kernel dev = |int f K - D_direct|/|D| (D_direct loses digits by cancellation when F(0) >> D); lock-id dev = |int mu pi_f(4s) - int f K|/|int f K|")
P("%-18s %5s %9s %14s %12s %12s %12s" % ("cutoff class", "cases", "D<0(r1)", "D<0 & no ghost", "kernel dev", "lock-id dev", "min mu/M"))
for k in kinds:
    st = stats[k]
    P("%-18s %5d %9d %14d %12.2e %12.2e %12.2e" % (k, st["n"], st["pref"], st["pref_noghost"], st["ker_dev"], st["id_dev"], st["mu_min"]))
P("lock identity evaluated in %d cases" % n_identity)
res_abel = max(abel_identity_residual(np.r_[M0, np.zeros(7)], mp0) for M0, mp0 in
               [(1.0, np.array([.5, .3, .2, 0, 0, 0, 0, 0])), (0.01, np.array([.0025, .0025, .0025, .0025, 0, 0, 0, 0])),
                (2.0, np.array([1.2, .4, .4, 0, 0, 0, 0, 0]))])
P("Abel identity K(u) = int mu k_4s: worst rel. residual = %.2e" % res_abel)

# ============================================================== S4 controls
P(""); P("=" * 100); P("S4  controls that must fail"); P("=" * 100)
C = Cutoff([Exp(1.0, 1.0), DampOsc(0.7, 0.5, 9.0, 0.3)], "ctrl")
M = 0.8; top = np.r_[M, np.zeros(7)]; mp = np.array([0.4, 0.2, 0.1, 0.1, 0, 0, 0, 0])
Dd = V8(C, top) - V8(C, mp)
P("(c1) D direct = %.10e ; lock with pi_f(4s) = %.10e ; with pi_f(2s) = %.10e (control must differ)"
  % (Dd, int_mu_pi(C, top, mp, 4.0), int_mu_pi(C, top, mp, 2.0)))
# (c2) non-rank-one top: (M/2, M/2, 0, ...) vs (M/4 x 4)  and  a rank-3 'three family' top
for top2, mp2, lab in [(np.r_[0.5, 0.5, np.zeros(6)], np.r_[0.7, 0.1, 0.1, 0.1, np.zeros(4)], "top (1/2,1/2) vs (0.7,0.1,0.1,0.1)"),
                      (np.r_[0.6, 0.25, 0.15, np.zeros(5)], np.r_[0.45, 0.4, 0.15, np.zeros(5)], "top (0.6,0.25,0.15) vs (0.45,0.4,0.15)")]:
    # majorisation check
    a = np.sort(top2)[::-1]; b = np.sort(mp2)[::-1]
    maj = np.all(np.cumsum(a) >= np.cumsum(b) - 1e-15)
    sg = np.linspace(0, max(top2.max(), mp2.max()), 400)[1:-1]
    mu = abel_mu(sg, top2, mp2)
    P("(c2) %s : top majorises spread: %s ; Abel weight min = %.4e (negative => lock form fails)" % (lab, maj, mu.min()))
# explicit ghost-free cutoff that prefers the non-rank-one top: f >= 0 can never; need sign change with pi_f >= 0
top2 = np.r_[0.5, 0.5, np.zeros(6)]; mp2 = np.r_[0.7, 0.1, 0.1, 0.1, np.zeros(4)]
P("     a = (0.5,0.5,0..) does NOT majorise b = (0.7,0.1,0.1,0.1): a Schur-convex V can go either way; search a")
P("     positive cutoff with V(a) < V(b) (no ghost: f >= 0 => pi_f > 0):")
best = None
for u0 in np.linspace(0.05, 0.69, 65):
    Cb = Cutoff([Exp(1e-3, 1.0), Bump(1.0, u0, 0.04)], "b")
    d = V8(Cb, top2) - V8(Cb, mp2)
    if best is None or d < best[0]:
        best = (d, u0)
P("     best bump centre u0 = %.3f : V(a) - V(b) = %.4e  (negative: a positive cutoff prefers the non-majorising top)" % (best[1], best[0]))
a3 = np.r_[0.6, 0.25, 0.15, np.zeros(5)]; b3 = np.r_[0.45, 0.4, 0.15, np.zeros(5)]
found = None
for big in [5, 10, 20, 40, 80]:
    Cg = Cutoff([Bump(big, 0.10, 0.14), Bump(-1.0, 0.425, 0.17)], "g")
    d = V8(Cg, a3) - V8(Cg, b3)
    pmin = Cg.pi(np.linspace(0, 4 * 0.6, 3000)).min()
    P("     a=(0.6,0.25,0.15) majorises b=(0.45,0.4,0.15); cutoff %g*bump(0.10,0.14) - bump(0.425,0.17): V(a)-V(b) = %+.4e, min pi_f on [0,4*0.6] = %+.4e" % (big, d, pmin))
    if d < 0 and pmin >= 0 and found is None:
        found = big
P("     ghost-free sign-changing cutoff preferring a majorising NON-rank-one top found: %s" % ("YES (weight %g)" % found if found else "no"))
P("     -> the lock needs the rank-one top; for n families the SM vacuum is rank n in the 8n Takagi variable,")
P("        so the lock must be applied family by family (S6), not to the 8n-vector.")
P("     -> the check distinguishes rank-one tops (lock holds) from non-rank-one ones (lock form fails).")

# ============================================================== S5 Dirac blocks on
P(""); P("=" * 100); P("S5  bidoublet ON: full spec D_E(phi,H)^2; rank-one vs cone spread, equal ||H||, equal phi"); P("=" * 100)
def spectra(phi, z, r):
    """rank-one X = sqrt(z) e_4 e_up^T; spread X = x e_4 e_up^T + y e_1 e_dn^T, x^2+y^2 = z, y/x = r"""
    X1 = np.zeros((4, 2), complex); X1[3, 0] = np.sqrt(z)
    x = np.sqrt(z / (1 + r * r)); y = r * x
    X2 = np.zeros((4, 2), complex); X2[3, 0] = x; X2[0, 1] = y
    e1 = np.linalg.eigvalsh(DE(phi, H_of_X(X1))) ** 2
    e2 = np.linalg.eigvalsh(DE(phi, H_of_X(X2))) ** 2
    return np.sort(e1), np.sort(e2)

def wfun(t, e1, e2):
    t = np.atleast_1d(t)
    return np.array([np.sum(np.clip(e1 - x, 0, None)) - np.sum(np.clip(e2 - x, 0, None)) for x in t])

z = 1.0   # Majorana Takagi value (m_R/Lambda)^2 = z, i.e. M = z
for lab, phi0 in [("quaternion (unitary) phi", np.array([[1, 0], [0, 1]], complex)),
                  ("random M2(C) phi", (lambda q: q / np.linalg.norm(q, 2))(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))))]:
    P("-- %s, spread ratio y/x = 1" % lab)
    P("   %10s %14s %14s %12s %10s" % ("|phi|/m_R", "min w(t)", "max w(t)", "-min/max", "trace dev"))
    rows = []
    for rat in [1.0, 0.5, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001]:
        phi = rat * np.sqrt(z) * phi0
        e1, e2 = spectra(phi, z, 1.0)
        bps = np.unique(np.concatenate([e1, e2]))
        tt = np.unique(np.concatenate([bps, 0.5 * (bps[:-1] + bps[1:])]))
        w = wfun(tt, e1, e2)
        rows.append((rat, w.min(), w.max()))
        P("   %10.4f %14.4e %14.4e %12.4e %10.1e" % (rat, w.min(), w.max(), -w.min() / w.max(), abs(e1.sum() - e2.sum())))
    r_ = np.array([r[0] for r in rows if r[1] < 0]); q_ = np.array([-r[1] / r[2] for r in rows if r[1] < 0])
    if len(r_) >= 3:
        sl = np.polyfit(np.log(r_[-4:]), np.log(q_[-4:]), 1)[0]
        P("   fitted power: (-min w / max w) ~ (|phi|/m_R)^%.2f  (small-ratio end)" % sl)
# explicit positive-cutoff counterexample with phi on
phi = 0.3 * np.eye(2, dtype=complex)
e1, e2 = spectra(phi, z, 1.0)
bps = np.unique(np.concatenate([e1, e2])); tt = np.linspace(0, bps.max(), 20001); w = wfun(tt, e1, e2)
tmin = tt[np.argmin(w)]
P("-- explicit counterexample: phi = 0.3 m_R * 1, z = 1, cone spread y = x; w(t) min %.4e at t = %.4f" % (w.min(), tmin))
neg = tt[w < 0]
P("   w < 0 on t in [%.4f, %.4f]" % (neg.min(), neg.max()))
for eps in [1e-1, 1e-2, 1e-3]:
    Cb = Cutoff([Exp(eps, 1.0), Bump(1.0, 0.5 * (neg.min() + neg.max()), 0.45 * (neg.max() - neg.min()))], "pos")
    d = np.sum(Cb.F(e1)) - np.sum(Cb.F(e2))
    qs = np.linspace(0, 4 * bps.max(), 2000)
    P("   f = %.0e e^-u + C^2 bump (f > 0 everywhere): V(rank one) - V(spread) = %+.4e ; min pi_f on [0,4M] = %.3e ; f(0) = %.3e"
      % (eps, d, Cb.pi(qs).min(), Cb.f(np.array([0.0]))[0]))
# the same cutoff with phi = 0 must respect the lock
e10, e20 = spectra(np.zeros((2, 2)), z, 1.0)
P("   same cutoffs with phi = 0: V(r1) - V(sp) =", ["%+.3e" % (np.sum(Cutoff([Exp(eps, 1.0), Bump(1.0, 0.5 * (neg.min() + neg.max()), 0.45 * (neg.max() - neg.min()))], 'p').F(e10))
      - np.sum(Cutoff([Exp(eps, 1.0), Bump(1.0, 0.5 * (neg.min() + neg.max()), 0.45 * (neg.max() - neg.min()))], 'p').F(e20))) for eps in [1e-1, 1e-2, 1e-3]],
  " (all >= 0, as the lock requires)")
# typical smooth cutoffs, physical-ish hierarchy: is any reversal seen?
P("-- smooth random cutoffs (cm-positive, nonmono-positive with bumps of width >= 0.03), phi/m_R = 0.01, M = 1e-2:")
cnt = 0; rev = 0
for kind in ["cm-positive", "nonmono-positive"]:
    for _ in range(100):
        C = random_cutoff(kind)
        zz = 1e-2
        e1, e2 = spectra(0.01 * np.sqrt(zz) * np.eye(2, dtype=complex), zz, rng.uniform(0.1, 1))
        d = np.sum(C.F(e1)) - np.sum(C.F(e2)); cnt += 1; rev += (d < 0)
P("   %d cutoffs, reversals (V(r1) < V(sp)) = %d" % (cnt, rev))

# ============================================================== S6 three families
P(""); P("=" * 100); P("S6  three families on one product line, H = h (x) Y"); P("=" * 100)
worst_id = 0.0; mu_min = np.inf; n_pref = 0; n_pref_ng = 0; ncase = 0
for _ in range(60):
    C = random_cutoff(rng.choice(kinds))
    Y = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Y = Y + Y.T
    psi = takagi(Y); psi = psi / psi.max() * np.sqrt(10 ** rng.uniform(-2, 0.2))
    r = rng.uniform(0.05, 1); x2 = 1 / (1 + r * r); y2 = r * r / (1 + r * r)
    tau_sp = np.array([x2 * x2, y2 * y2, x2 * y2, x2 * y2, 0, 0, 0, 0])
    Vsm = sum(V8(C, np.r_[p ** 2, np.zeros(7)]) for p in psi)
    Vsp = sum(V8(C, p ** 2 * tau_sp) for p in psi)
    D = Vsm - Vsp
    Dl = sum(int_mu_pi(C, np.r_[p ** 2, np.zeros(7)], p ** 2 * tau_sp, n=80) for p in psi)
    worst_id = max(worst_id, abs(D - Dl) / max(abs(D), 1e-12)); ncase += 1
    for p in psi:
        mu_min = min(mu_min, abel_mu(np.linspace(0, p ** 2, 30)[1:-1], np.r_[p ** 2, np.zeros(7)], p ** 2 * tau_sp).min())
    if D < 0:
        n_pref += 1
        Mx = psi.max() ** 2
        if C.pi(np.linspace(0, 4 * Mx, 1500)).min() >= 0:
            n_pref_ng += 1
P("cases %d ; per-family lock identity worst rel. dev %.2e ; min mu %.2e ; SM preferred %d ; preferred & no ghost %d"
  % (ncase, worst_id, mu_min, n_pref, n_pref_ng))
# full 24-dim Takagi variable: SM vacuum (psi_i^2, 0...) is rank 3, not rank one
P("in the 24-dim Takagi variable the 3-family SM vacuum has rank 3 (one per family); thm:lock's rank-one top is per family.")

# ============================================================== S7 unconstrained minimisation
P(""); P("=" * 100); P("S7  unconstrained minimisation, phi = 0 arena; and V >= 32 min F with phi on"); P("=" * 100)
grid = np.concatenate([[0.0], np.logspace(-4, 1.2, 1200)])
a_g = np.sqrt(grid[::6]); A_, B_ = np.meshgrid(a_g, a_g, indexing="ij")   # m on cone = (a^2, b^2, ab, ab, 0^4)
def selects_rank_one(Gfun):
    """R1 = min over a>0, b=0 ; S = symmetric point ; Sp = min over a>0, b>0.  Rank one uniquely selected iff R1 < min(S, Sp)."""
    G = Gfun(A_, B_)
    S = G[0, 0]; R1 = G[1:, 0].min(); Sp = G[1:, 1:].min()
    return R1 < min(S, Sp) - 1e-12 * max(1.0, abs(S)), R1 - min(S, Sp)
def lin_selects_rank_one(Ffun):
    Fg = Ffun(grid); F0 = Fg[0]
    R1 = (Fg[1:] + 7 * F0).min(); S = 8 * F0
    # best configuration with >= 2 nonzero entries: m = (t, t', ...) ; separable => 2 entries at argmin over t>0
    Sp = 2 * Fg[1:].min() + 6 * F0
    return R1 < min(S, Sp) - 1e-12 * max(1.0, abs(S)), R1 - min(S, Sp)
n_sel = 0; ncut = 0; worst = np.inf
for _ in range(200):
    C = random_cutoff(rng.choice(kinds)); ncut += 1
    F0 = float(C.F(np.array([0.0]))[0])
    s1, g1 = selects_rank_one(lambda A, B: C.F(A ** 2) + C.F(B ** 2) + 2 * C.F(A * B) + 4 * F0)
    s2, g2 = lin_selects_rank_one(C.F)
    n_sel += (s1 or s2); worst = min(worst, g1, g2)
P("random cutoffs %d (all five classes): unconstrained minimum uniquely rank one (cone or linear field) in %d cases" % (ncut, n_sel))
P("min over cutoffs of [best rank-one - min(symmetric point, best spread)] = %+.3e (>= 0: rank one never strictly best)" % worst)
# control: a concentration-rewarding functional must be detected
ctrl = lambda A, B: ((A + B) ** 2 - 1) ** 2 + 0.1 * (A + B + 2 * np.sqrt(A * B))
s_c, g_c = selects_rank_one(ctrl)
P("control (((a+b)^2-1)^2 + 0.1(a+b+2 sqrt(ab)), concave in the spread): uniquely rank one? %s (gap %+.3e) -> %s"
  % (s_c, g_c, "control detected as it should" if s_c else "CONTROL NOT DETECTED"))
P("with phi on: V = sum of 32 terms F(mu_i) >= 32 min F, attained by H = 0, phi = c*unitary (all mu_i = c^2);")
phi = 0.7 * np.array([[0.6, 0.8], [-0.8, 0.6]], complex)
ev = np.linalg.eigvalsh(DE(phi, np.zeros((8, 8)))) ** 2
P("   check: H = 0, phi = 0.7*rotation: spec D_E^2 all equal to 0.49? max dev %.2e" % np.max(np.abs(ev - 0.49)))

open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
