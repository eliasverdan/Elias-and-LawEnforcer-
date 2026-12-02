"""S3 (the lock paper): independent numerical checks of the statements proved in the paper.

Written for S3 on 13 Nov 2026; uses no record script.  Lambda = 1 throughout.
Cutoffs are admissible: finite sums f(u) = sum_j c_j exp(-tau_j u), Re tau_j > 0, real on [0, inf)
(complex tau_j come in conjugate pairs), so F, f1, pi_f and pi_H have closed forms.

  C1  Lemma 3.2 (homogeneous density): (4/16pi^2) F(mu) against a direct 4D momentum integral of 4 f(p^2 + mu).
  C2  Proposition 3.3 and Remark 3.4: f >= 0 gives a non-increasing ray; the admissible sign-changing
      f = 3 e^{-2u} - e^{-u} has a radial minimum at m* = ln(3/2).
  C3  Theorem 4.4 (lock identity) with the explicit Abel weight of the proof, for random spectra and cutoffs;
      mu >= 0; and the implication "rank one preferred => pi_f < 0 on (0, 4M]".
  C4  Theorem 6.3 (Majorana kinetic identity).
  C5  Lemma 6.1 (second variation): the two momentum integrals of its proof,
      int d^4k/(2pi)^4 f'^[1](k^2, (k+p)^2) = pi_H(q)/16pi^2 and int d^4k/(2pi)^4 f'(k^2) = -f2/16pi^2,
      by direct quadrature, against controls that must fail.
  C6  Theorem 6.4 (partner lock), constant fields: the Hessian of sum_k F(sigma_k^2) + g(tr HH^dag) at a stationary
      rank-one point, along random partner directions, equals -2 int_0^M f; the Goldstone/U(8) directions are flat;
      and Gamma_P(q) = q pi_H(q) - 2 int_0^M f is negative somewhere on [0, 4M) for every random cutoff.
  C7  Proposition 5.1 (shapes): single trace (1,-4,4), double trace (1,0,0), colour and weak partial traces (1,-2,0)
      on random cone points; and Corollary 6.5: the cone's shape directions map into the u_R e_R partner entries.
Run: python s3_checks.py  (writes s3_checks_output.txt)
"""
import os
import numpy as np
from scipy import integrate

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def say(s=""):
    print(s); OUT.append(s)

rng = np.random.default_rng(20261113)
GLX, GLW = np.polynomial.legendre.leggauss(400)
XI = 0.5 * (GLX + 1); WXI = 0.5 * GLW          # Gauss-Legendre on [0, 1]

class Cut:
    def __init__(self, c, tau, label):
        self.c = np.asarray(c, complex); self.tau = np.asarray(tau, complex); self.label = label
    def f(self, u):
        u = np.asarray(u, float)[..., None]
        return np.real(np.sum(self.c * np.exp(-self.tau * u), axis=-1))
    def fp(self, u):   # f'
        u = np.asarray(u, float)[..., None]
        return np.real(np.sum(-self.tau * self.c * np.exp(-self.tau * u), axis=-1))
    def F(self, m):    # int_m^inf (v - m) f(v) dv
        m = np.asarray(m, float)[..., None]
        return np.real(np.sum(self.c * np.exp(-self.tau * m) / self.tau**2, axis=-1))
    def f1(self, m):   # int_m^inf f
        m = np.asarray(m, float)[..., None]
        return np.real(np.sum(self.c * np.exp(-self.tau * m) / self.tau, axis=-1))
    def int0(self, M): # int_0^M f
        return float(self.f1(0.0) - self.f1(M))
    def pif(self, q):  # 4 int_0^1 xi(1-xi) f(xi(1-xi) q) dxi
        w = XI * (1 - XI)
        return float(np.sum(WXI * 4 * w * self.f(w * q)))
    def piH(self, q):  # int_0^1 f(xi(1-xi) q) dxi
        w = XI * (1 - XI)
        return float(np.sum(WXI * self.f(w * q)))

def random_cut(kind):
    if kind == "exp-signchg":
        n = rng.integers(2, 4)
        tau = rng.uniform(0.3, 30.0, n); c = rng.normal(0, 1, n)
        return Cut(c, tau, kind)
    if kind == "damped-cos":
        a = rng.uniform(0.3, 5.0); b = rng.uniform(1.0, 60.0); A = rng.uniform(0.2, 3.0)
        # e^{-u} + A e^{-a u} cos(b u)
        return Cut([1.0, A / 2, A / 2], [1.0, a + 1j * b, a - 1j * b], kind)
    if kind == "positive":
        n = rng.integers(1, 4)
        return Cut(rng.uniform(0.1, 1.0, n), rng.uniform(0.3, 10.0, n), kind)
    raise ValueError(kind)

# ------------------------------------------------------------------ C1
say("=" * 100); say("C1  Lemma 3.2: density (4/16pi^2) F(mu) against the 4D momentum integral of 4 f(p^2 + mu)"); say("=" * 100)
worst = 0.0
for cut in [Cut([1.0], [1.0], "e^-u"), Cut([3.0, -1.0], [2.0, 1.0], "3e^-2u - e^-u"),
            Cut([1.0, 0.5, 0.5], [1.0, 1 + 3j, 1 - 3j], "e^-u (1 + cos 3u)")]:
    for mu in (0.0, 0.1, 1.0, 3.0):
        direct = integrate.quad(lambda p: 4 * cut.f(p * p + mu) * 2 * np.pi**2 * p**3 / (2 * np.pi)**4, 0, np.inf, limit=400)[0]
        closed = 4 / (16 * np.pi**2) * float(cut.F(mu))
        dev = abs(direct - closed) / max(abs(closed), 1e-300); worst = max(worst, dev)
        say(f"   {cut.label:22s} mu = {mu:4.1f}: direct {direct:+.12e}  closed {closed:+.12e}  rel.dev {dev:.1e}")
say(f"[{'PASS' if worst < 1e-8 else 'FAIL'}] C1 worst relative deviation {worst:.1e}")

# ------------------------------------------------------------------ C2
say(); say("=" * 100); say("C2  Proposition 3.3 / Remark 3.4: radial behaviour"); say("=" * 100)
ok = True
for _ in range(50):
    cut = random_cut("positive")
    t = np.linspace(0.0, 6.0, 601)
    vals = cut.F(t)
    ok &= bool(np.all(np.diff(vals) <= 1e-15))
say(f"   50 positive cutoffs: F non-increasing on [0, 6]: {ok}")
cut = Cut([3.0, -1.0], [2.0, 1.0], "3e^-2u - e^-u")
m = np.linspace(0.0, 3.0, 300001); Fm = cut.F(m); i = int(np.argmin(Fm))
say(f"   f = 3e^-2u - e^-u: f(0) = {float(cut.f(0.0)):.3f}, f2 = int f = {float(cut.f1(0.0)):.3f}; argmin F = {m[i]:.5f} against ln(3/2) = {np.log(1.5):.5f}")
ok2 = abs(m[i] - np.log(1.5)) < 1e-4 and float(cut.f(0.0)) > 0 and float(cut.f1(0.0)) > 0
say(f"[{'PASS' if ok and ok2 else 'FAIL'}] C2")

# ------------------------------------------------------------------ C3
say(); say("=" * 100); say("C3  Theorem 4.4: V(M,0,..) - V(m') = int_0^M mu(s) pi_f(4s) ds with the proof's Abel weight"); say("=" * 100)
def abel_weight(M, mp, s):
    """mu(s) = s^{3/2} omega(s), omega(s) = -(1/pi) int_s^M R'(u) (u-s)^{-1/2} du, R'(u) = -2 A(u)/u^2."""
    mp = np.asarray(mp, float)
    def A(u): return M - np.sum(mp[mp > u])
    brk = sorted(set([x for x in mp if s < x < M]))
    edges = [s] + brk + [M]
    tot = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        Aab = A(0.5 * (a + b))      # constant on (a, b)
        if Aab == 0: continue
        # int_a^b 2 Aab / u^2 (u - s)^{-1/2} du, substitution u = s + w^2
        val = integrate.quad(lambda w: 2 * Aab / (s + w * w)**2 * 2, np.sqrt(a - s), np.sqrt(b - s), limit=200)[0]
        tot += val
    return s**1.5 * tot / np.pi
nid = 0; worst = 0.0; mumin = np.inf; npref = 0; nviol = 0
for trial in range(60):
    M = float(10 ** rng.uniform(-4, -0.5))
    k = rng.integers(2, 9)
    w = rng.dirichlet(np.ones(k)); mp = M * np.sort(w)[::-1]
    cut = random_cut(["exp-signchg", "damped-cos"][trial % 2])
    lhs = float(cut.F(M) + 7 * cut.F(0.0) - (np.sum(cut.F(mp)) + (8 - k) * cut.F(0.0)))
    sn, sw = np.polynomial.legendre.leggauss(60)
    pts = sorted(set([0.0] + list(mp) + [M]))
    rhs = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-15: continue
        # mu has a sqrt(b - s) term below each break point b: substitute s = b - (b - a) t^2
        tt = 0.5 * (sn + 1); ss = b - (b - a) * tt**2; ww = 0.5 * sw * 2 * (b - a) * tt
        for s_, w_ in zip(ss, ww):
            mu = abel_weight(M, mp, s_); mumin = min(mumin, mu / M)
            rhs += w_ * mu * cut.pif(4 * s_)
    dev = abs(lhs - rhs) / max(abs(lhs), 1e-14 * M * M); worst = max(worst, dev); nid += 1
    if lhs < 0:
        npref += 1
        pm = min(cut.pif(q) for q in np.linspace(1e-9, 4 * M, 400))
        if pm >= 0: nviol += 1
say(f"   {nid} cases: worst relative deviation of the identity {worst:.1e}; min mu/M on the nodes {mumin:.2e} (>= 0)")
say(f"   rank-one preferred in {npref}; of these with pi_f >= 0 on (0, 4M]: {nviol}")
# control: replace pi_f(4s) by pi_f(2s)
cut = Cut([3.0, -1.0], [2.0, 1.0], "c"); M = 0.3; mp = np.array([0.15, 0.1, 0.05])
lhs = float(cut.F(M) + 7 * cut.F(0.0) - np.sum(cut.F(mp)) - 5 * cut.F(0.0))
sn, sw = np.polynomial.legendre.leggauss(200)
rhs2 = 0.0
for a, b in zip([0.0, 0.05, 0.1, 0.15], [0.05, 0.1, 0.15, 0.3]):
    ss = 0.5 * (b - a) * (sn + 1) + a; ww = 0.5 * (b - a) * sw
    rhs2 += sum(w_ * abel_weight(M, mp, s_) * cut.pif(2 * s_) for s_, w_ in zip(ss, ww))
say(f"   control (pi_f(2s) in place of pi_f(4s)): lhs {lhs:+.6e} against {rhs2:+.6e} (must differ)")
okc = abs(lhs - rhs2) > 1e-3 * abs(lhs)
say(f"[{'PASS' if worst < 1e-6 and mumin >= -1e-12 and nviol == 0 and okc else 'FAIL'}] C3")

# ------------------------------------------------------------------ C4
say(); say("=" * 100); say("C4  Theorem 6.3: int_0^M f = (2/pi) int_0^M sqrt(s/(M-s)) pi_H(4s) ds"); say("=" * 100)
worst = 0.0
tn, tw = np.polynomial.legendre.leggauss(400)
for trial in range(100):
    M = float(10 ** rng.uniform(-6, -0.5))
    cut = random_cut(["exp-signchg", "damped-cos"][trial % 2])
    # s = M sin^2(theta): sqrt(s/(M-s)) ds = 2 M sin^2(theta) dtheta
    th = 0.25 * np.pi * (tn + 1); wth = 0.25 * np.pi * tw
    rhs = (2 / np.pi) * sum(w_ * 2 * M * np.sin(t_)**2 * cut.piH(4 * M * np.sin(t_)**2) for t_, w_ in zip(th, wth))
    lhs = cut.int0(M)
    dev = abs(lhs - rhs) / (M * max(abs(cut.c).sum(), 1e-300)); worst = max(worst, dev)
say(f"   100 cutoffs, M in [1e-6, 0.3]: worst |lhs - rhs| / (M sum|c|) = {worst:.1e}")
say(f"[{'PASS' if worst < 1e-10 else 'FAIL'}] C4")

# ------------------------------------------------------------------ C5
say(); say("=" * 100); say("C5  Lemma 6.1: the momentum integrals of the second variation"); say("=" * 100)
def dd(cut, a, b):
    if abs(a - b) < 1e-10 * max(1.0, abs(a)):
        h = 1e-6 * max(1.0, abs(a)); return float((cut.fp(a + h) - cut.fp(a - h)) / (2 * h))
    return float((cut.fp(a) - cut.fp(b)) / (a - b))
def bubble(cut, p):
    def inner(k):
        g = lambda th: dd(cut, k * k, k * k + 2 * k * p * np.cos(th) + p * p) * np.sin(th)**2
        return integrate.quad(g, 0, np.pi, limit=200)[0] * 4 * np.pi * k**3
    return integrate.quad(inner, 0, np.inf, limit=200)[0] / (2 * np.pi)**4
worst = 0.0; ctrl = 0.0
for cut in [Cut([1.0], [1.0], "e^-u"), Cut([3.0, -1.0], [2.0, 1.0], "3e^-2u - e^-u"),
            Cut([1.0, 0.5, 0.5], [1.0, 1 + 3j, 1 - 3j], "e^-u (1 + cos 3u)")]:
    for p in (0.3, 1.0, 2.5):
        q = p * p
        lhs = 16 * np.pi**2 * bubble(cut, p); rhs = cut.piH(q)
        dev = abs(lhs - rhs) / abs(rhs); worst = max(worst, dev)
        ctrl = max(ctrl, abs(lhs - cut.pif(q)) / abs(rhs))      # pi_f in place of pi_H must fail
        say(f"   {cut.label:22s} q = {q:5.2f}: 16pi^2 x bubble {lhs:+.10e}  pi_H {rhs:+.10e}  rel.dev {dev:.1e}")
    tad = 16 * np.pi**2 * integrate.quad(lambda k: float(cut.fp(k * k)) * 2 * np.pi**2 * k**3 / (2 * np.pi)**4, 0, np.inf, limit=400)[0]
    say(f"   {cut.label:22s} tadpole 16pi^2 int f'(k^2) = {tad:+.10e} against -f2 = {-float(cut.f1(0.0)):+.10e}")
    worst = max(worst, abs(tad + float(cut.f1(0.0))) / abs(float(cut.f1(0.0))))
say(f"   control (pi_f in place of pi_H): max relative mismatch {ctrl:.2f} (must be O(1))")
say(f"[{'PASS' if worst < 1e-6 and ctrl > 0.1 else 'FAIL'}] C5 worst relative deviation {worst:.1e}")

# ------------------------------------------------------------------ C6
say(); say("=" * 100); say("C6  Theorem 6.4: partner Hessian at a stationary rank-one point; Gamma_P negative on [0, 4M)"); say("=" * 100)
def takagi_sq(H):
    return np.linalg.svd(H, compute_uv=False)**2
def Vtot(cut, H, gp):
    m = takagi_sq(H)
    return float(np.sum(cut.F(m))) + gp * float(np.sum(m))
worst = 0.0; flat = 0.0
for trial in range(20):
    M = float(10 ** rng.uniform(-3, -0.5))
    cut = random_cut(["exp-signchg", "damped-cos"][trial % 2])
    gp = float(cut.f1(M))                       # linear radius-holding term: stationarity F'(M) + g' = 0
    H0 = np.zeros((8, 8), complex); H0[0, 0] = np.sqrt(M)
    # random partner direction: complex symmetric, supported on the 7x7 block orthogonal to e_0, unit Frobenius norm
    S = rng.normal(size=(7, 7)) + 1j * rng.normal(size=(7, 7)); S = S + S.T
    P = np.zeros((8, 8), complex); P[1:, 1:] = S; P /= np.linalg.norm(P)
    eps = 1e-3 * np.sqrt(M)
    d2 = (Vtot(cut, H0 + eps * P, gp) - 2 * Vtot(cut, H0, gp) + Vtot(cut, H0 - eps * P, gp)) / eps**2
    pred = -2 * cut.int0(M)
    worst = max(worst, abs(d2 - pred) / max(abs(pred), 1e-12))
    # a non-PS U(8) / Goldstone direction z e0^T + e0 z^T with z orthogonal to e0: flat
    z = rng.normal(size=7) + 1j * rng.normal(size=7)
    G = np.zeros((8, 8), complex); G[0, 1:] = z; G[1:, 0] = z; G /= np.linalg.norm(G)
    # move along the U(8) orbit to second order: H(t) = U(t) H0 U(t)^T, U = exp(t A), A anti-Hermitian
    A = np.zeros((8, 8), complex); A[1:, 0] = z; A[0, 1:] = -np.conj(z); A /= np.linalg.norm(A)
    from scipy.linalg import expm
    t = 1e-2
    dorb = (Vtot(cut, expm(t * A) @ H0 @ expm(t * A).T, gp) - Vtot(cut, H0, gp)) / t**2
    flat = max(flat, abs(dorb))
say(f"   20 cutoffs: Hessian along partner directions against -2 int_0^M f: worst rel.dev {worst:.1e}")
say(f"   U(8)-orbit directions: max |second difference| {flat:.1e} (flat)")
neg_all = True; zero_ok = True; n_li = 0
for trial in range(200):
    M = float(10 ** rng.uniform(-6, -0.5))
    cut = random_cut(["exp-signchg", "damped-cos"][trial % 2])
    I0 = cut.int0(M)
    qs = np.concatenate([np.linspace(0, 4 * M, 800, endpoint=False), 4 * M * np.logspace(-8, -3, 50)])
    G = np.array([q * cut.piH(q) - 2 * I0 for q in qs])
    neg_all &= bool(np.min(G) < 0)
    if I0 < 0:
        n_li += 1
        zero_ok &= bool(G[0] > 0 and np.min(G) < 0)
say(f"   200 cutoffs: Gamma_P < 0 somewhere on [0, 4M) in every case: {neg_all}; locally rank-one-preferring ({n_li}): "
    f"Gamma_P(0) > 0 and a zero in (0, 4M) in every case: {zero_ok}")
say(f"[{'PASS' if worst < 1e-4 and flat < 1e-6 and neg_all and zero_ok else 'FAIL'}] C6")

# ------------------------------------------------------------------ C7
say(); say("=" * 100); say("C7  Proposition 5.1 and Corollary 6.5 on the composite cone"); say("=" * 100)
def cone_H(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2 * I + a, 2 * J + b] = X[J, a] * X[I, b]
    return H
rows = []; rhs = {"single": [], "double": [], "colour": [], "weak": []}
for _ in range(40):
    X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    H = cone_H(X); Q = X.conj().T @ X
    z = float(np.real(np.trace(Q))); d = float(np.real(np.linalg.det(Q)))
    G = H @ H.conj().T
    G4 = G.reshape(4, 2, 4, 2)
    TrC = np.einsum("iaib->ab", G4); TrW = np.einsum("iaja->ij", G4)
    rows.append([z**4, z * z * d, d * d])
    rhs["single"].append(np.real(np.trace(G @ G))); rhs["double"].append(np.real(np.trace(G))**2)
    rhs["colour"].append(np.real(np.trace(TrC @ TrC))); rhs["weak"].append(np.real(np.trace(TrW @ TrW)))
A_ = np.array(rows)
okshape = True
for key, expect in (("single", (1, -4, 4)), ("double", (1, 0, 0)), ("colour", (1, -2, 0)), ("weak", (1, -2, 0))):
    sol, res, *_ = np.linalg.lstsq(A_, np.array(rhs[key]), rcond=None)
    r = np.linalg.norm(A_ @ sol - np.array(rhs[key])) / np.linalg.norm(rhs[key])
    okshape &= bool(np.allclose(sol, expect, atol=1e-8) and r < 1e-12)
    say(f"   {key:7s} trace shape (z^4, z^2 d, d^2) = {np.round(sol, 10)}  expected {expect}  residual {r:.1e}")
# Corollary 6.5: at X0 = x e_4 e_0^T (nu_R line; colour index 3 here, weak index 0), dX = e_I e_1^T, I != 4
x = 0.7; X0 = np.zeros((4, 2), complex); X0[3, 0] = x
maxoff = 0.0; okmap = True
for I in range(3):
    dX = np.zeros((4, 2), complex); dX[I, 1] = 1.0
    dH = cone_H(X0 + 1e-6 * dX) - cone_H(X0 - 1e-6 * dX); dH /= 2e-6
    nz = np.argwhere(np.abs(dH) > 1e-9)
    idx = sorted(set(tuple(sorted(t)) for t in nz.tolist()))
    # expected: the entry pairing (colour I, weak 0) with (colour 4, weak 1), value x; the nu_R index 2*3+0 = 6 not involved
    okmap &= (idx == [tuple(sorted((2 * I + 0, 2 * 3 + 1)))]) and abs(abs(dH[2 * I, 7]) - x) < 1e-8
say(f"   cone shape directions e_I e_1^T (I = 1,2,3) map onto the single partner entry (I, weak 0)-(4, weak 1) with factor x: {okmap}")
say(f"[{'PASS' if okshape and okmap else 'FAIL'}] C7")

open(os.path.join(HERE, "s3_checks_output.txt"), "w", encoding="utf-8").write("\n".join(OUT) + "\n")
