# fh1_curv.py : H1, the curvature of (F, |det g|^s G_lam), n = 4, Lorentzian.  Output: out_fh1.txt
# EXPECTED (written before the first run; hand derivation: g = tau g^, |det g^| = 1 gives the cone
#   eps dr^2 + r^2 (s^2/|1+4lam|) tr((g^^-1 dg^)^2), eps = sign(1+4lam), r ~ tau^(2s)):
#  C1 chart Riemann (no formula used) = Rsym + kappa (A^ ^ B^) at a random Lorentzian g, kappa = -s^2/(1+4 lam),
#     A^ = traceless part; the trace (homothety) direction is in the nullity and the image is G-orthogonal to it.
#  C2 the same identity exactly in s, lam (sympy, Nomizu formula at eta).
#  C3 the curvature operator on Lambda^2 m = so(V,G) is diagonal on the Lorentz components 9 + 6 + 30 with
#     eigenvalues 0 (9 = m0 ^ 1), kappa - 3/4 (6 = Lorentz image), kappa (30).  [-3/4 from Ric_N = -tr.]
#  C4 Ricci = (8 kappa - 1) G on m0, 0 on the trace direction; Einstein iff Ricci-flat iff kappa = 1/8,
#     s^2 = -(1+4lam)/8 (lam = -1/2: s = 0.3536; NOT s = 1/2).  Never flat, never constant curvature, never
#     conformally flat; the Weyl tensor is the same for all s (conformal class fixed by lam).  kappa = 3/4
#     (lam = -1/2: s^2 = 3/4) kills the Lorentz component of the curvature operator.  |Riem|^2 =
#     4 (6 (kappa-3/4)^2 + 30 kappa^2) != 0, so for s != 0 the space is not homogeneous (homotheties rescale it).
#  C5 holonomy: s = 0: 6 (Lorentz image).  s != 0: curvature at one point generates so(m0) = 36; with one covariant
#     derivative (or Nomizu closure) 45 = so(6,4) (so(7,3) for lam > -1/4), also at kappa = 1/8 and 3/4.
#  C6 observer polarisation: k = so(V+) + so(V-) is NOT a sum of Lorentz components, but the Cartan involution
#     theta = Ad(R_pol), R_pol = (observer's time reflection) o (reflection of the trace direction), COMMUTES with
#     the curvature operator, for every observer (both factors are symmetries of the curvature tensor); the
#     curvature operator lies in the Lorentz commutant of so(6,4) (dimension 5; 3 with parity), P_k does not.
#     k meets 9, 6, 30 in 3, 3, 15.  The first covariant derivative of R does not respect the grading.  The Lorentz
#     conjugates of k span all 45.  So nothing singles out k.
#  C7 the metric connection with torsion t (A ^ 1) has the SAME curvature tensor as the Levi-Civita connection of
#     |det g|^s G_lam for t = s / (2 (1+4lam)): kappa_t = -4 t^2 (1+4lam); same holonomy.
import numpy as np
import sympy as sp
from fhcommon import *

out = open('out_fh1.txt', 'w')


def P(*a):
    print(*a)
    print(*a, file=out)
    out.flush()


rng = np.random.default_rng(5)
eta = np.diag([1.0, -1.0, -1.0, -1.0])
n = 4

# ---------------- C1 chart check at a random Lorentzian point ----------------
pert = rng.normal(size=(4, 4))
g = eta + 0.12 * (pert + pert.T)
assert np.sum(np.linalg.eigvalsh(g) > 0) == 1
for lam, s in [(-0.5, 0.5), (-0.5, 0.0), (0.2, -0.3), (-0.5, 1 / np.sqrt(8)), (-1.0, 0.8)]:
    F = Fibre(g, lam)
    Rc = riemann_from_gamma(lambda y: christoffel(*chart_metric_and_d(y, n, lam, s)), F.vec(g))
    E = np.eye(10)
    Rf = np.zeros((10, 10, 10, 10))
    for i in range(10):
        for j in range(10):
            Rf[:, :, i, j] = F.Rformula(E[i], E[j], s)
    nul = np.abs(np.einsum('lkij,i->lkj', Rc, F.unit)).max()
    img = np.abs(np.einsum('l,lkij->kij', F.GM @ F.unit, Rc)).max()
    P('C1 lam=%+.2f s=%+.4f kappa=%+.4f : |chart-formula| = %.1e  |chart| = %.2f  nullity(g) %.1e  image _|_ g %.1e'
      % (lam, s, F.kappa(s), np.abs(Rc - Rf).max(), np.abs(Rc).max(), nul, img))

# ---------------- C2 exact identity in s, lam ----------------
s_, l_ = sp.symbols('s lam')
etaS = sp.diag(1, -1, -1, -1)
SBs = []
IDX = [(i, j) for i in range(4) for j in range(i, 4)]
for (i, j) in IDX:
    m = sp.zeros(4, 4)
    m[i, j] = 1
    m[j, i] = 1
    SBs.append(m)
As = [etaS * m for m in SBs]


def svec(A):  # coordinates of A = eta h
    h = etaS * A
    return sp.Matrix([h[i, j] for (i, j) in IDX])


def sop(f):
    return sp.Matrix.hstack(*[svec(f(A)) for A in As])


def sG(A, B):
    return (A * B).trace() + l_ * A.trace() * B.trace()


GMs = sp.Matrix(10, 10, lambda i, j: sG(As[i], As[j]))
one = sp.eye(4)
unit = svec(one)
trv = sp.Matrix([[A.trace() for A in As]])


def sLam(i):
    a = sp.zeros(10, 1)
    a[i] = 1
    return (s_ / 2) * (As[i].trace() * sp.eye(10) + a * trv - unit * (GMs.row(i)) / (1 + 4 * l_))


def sRsym(i, j):
    C = As[i] * As[j] - As[j] * As[i]
    return -sp.Rational(1, 4) * sop(lambda A: C * A - A * C)


def straceless(i):
    a = sp.zeros(10, 1)
    a[i] = 1
    return a - (As[i].trace() / 4) * unit


def swedge(a, b):
    return a * (GMs * b).T - b * (GMs * a).T


kap = -s_ ** 2 / (1 + 4 * l_)
Lams = [sLam(i) for i in range(10)]
worst = 0
for i in range(10):
    for j in range(i + 1, 10):
        Rn = Lams[i] * Lams[j] - Lams[j] * Lams[i] + sRsym(i, j)
        Rf = sRsym(i, j) + kap * swedge(straceless(i), straceless(j))
        d = (Rn - Rf).applyfunc(sp.simplify)
        if d != sp.zeros(10, 10):
            worst += 1
P('C2 exact (sympy, symbols s, lam): number of basis pairs with Nomizu R != Rsym + kappa (A^ ^ B^), kappa = -s^2/(1+4lam):', worst)

# ---------------- C3 Lorentz decomposition of so(V,G) and the curvature operator ----------------
lam = -0.5
F = Fibre(eta, lam)
E = np.eye(10)
pairs = [(i, j) for i in range(10) for j in range(i + 1, 10)]
WB = np.array([F.wedge(E[i], E[j]).ravel() for (i, j) in pairs]).T  # 100 x 45


def coords(X):
    c, res, *_ = np.linalg.lstsq(WB, X.ravel(), rcond=None)
    assert np.linalg.norm(WB @ c - X.ravel()) < 1e-8 * max(1, np.linalg.norm(X)), 'not in so(V,G)'
    return c


def curv_op(Rfun):
    return np.array([coords(Rfun(E[i], E[j])) for (i, j) in pairs]).T


def Ad_op(M):  # X -> M X M^-1 on so(V)
    Mi = np.linalg.inv(M)
    return np.array([coords(M @ WB[:, k].reshape(10, 10) @ Mi) for k in range(45)]).T


def ad_op(M):
    return np.array([coords(M @ WB[:, k].reshape(10, 10) - WB[:, k].reshape(10, 10) @ M) for k in range(45)]).T


LG = lorentz_gens(eta)  # order: (0,1),(0,2),(0,3) boosts ; (1,2),(1,3),(2,3) rotations
rhoL = [F.ad(X) for X in LG]
adL = [ad_op(r) for r in rhoL]
Cas = adL[0] @ adL[0] + adL[1] @ adL[1] + adL[2] @ adL[2] - adL[3] @ adL[3] - adL[4] @ adL[4] - adL[5] @ adL[5]
w, v = np.linalg.eig(Cas)
w = np.real(w)
vals = sorted(set(np.round(w, 6)))
P('C3 Lorentz Casimir on so(6,4): eigenvalue: multiplicity', {float(x): int(np.sum(np.abs(w - x) < 1e-5)) for x in vals})
comp = {}
for x in vals:
    mult = int(np.sum(np.abs(w - x) < 1e-5))
    # projector as polynomial in Cas
    Pj = np.eye(45)
    for y in vals:
        if y != x:
            Pj = Pj @ (Cas - y * np.eye(45)) / (x - y)
    comp[mult] = Pj
for sval in [0.0, 0.5, 1 / np.sqrt(8), np.sqrt(0.75), 1.0]:
    Rop = curv_op(lambda a, b: F.R(a, b, sval))
    line = []
    for mult in (9, 6, 30):
        Pj = comp[mult]
        blk = Rop @ Pj
        ev = np.trace(blk) / mult
        line.append('%d: %+.6f (resid %.1e)' % (mult, ev, np.abs(blk - ev * Pj).max()))
    P('C3 lam=-1/2 s=%.4f kappa=%.4f curvature operator on components  ' % (sval, F.kappa(sval)) + ' ; '.join(line))
Rop0 = curv_op(lambda a, b: F.Rsym(a, b))
P('C3 symmetric-space part: Rop^2 + (3/4) Rop = 0 residual %.1e ; rank %d ; image = Lorentz image: %s'
  % (np.abs(Rop0 @ Rop0 + 0.75 * Rop0).max(), np.linalg.matrix_rank(Rop0, 1e-9),
     dim_span([WB @ c for c in Rop0.T] + rhoL) == 6))
# which component is which
m0u = [F.wedge(F.traceless(E[i]), F.unit) for i in range(10)]
P('C3 the 9 is m0 ^ 1:', np.abs(comp[9] @ np.array([coords(x) for x in m0u]).T - np.array([coords(x) for x in m0u]).T).max() < 1e-9,
  '; the 6 is the Lorentz image:', np.abs(comp[6] @ np.array([coords(x) for x in rhoL]).T - np.array([coords(x) for x in rhoL]).T).max() < 1e-9)

# ---------------- C4 Ricci, Weyl, invariants, special values ----------------
def ricci(F, Rfun):
    Ric = np.zeros((10, 10))
    Rm = [[Rfun(E[i], E[j]) for j in range(10)] for i in range(10)]
    for b in range(10):
        for c in range(10):
            Ric[b, c] = sum(Rm[a][b][a, c] for a in range(10))
    return Ric, Rm


def weyl_op(F, Rfun):
    Ric, Rm = ricci(F, Rfun)
    Gi = np.linalg.inv(F.GM)
    scal = np.trace(Gi @ Ric)
    Sch = (Gi @ Ric - scal / 18.0 * np.eye(10)) / 8.0  # Schouten endomorphism, n = 10
    W = lambda a, b: Rfun(a, b) - F.wedge(Sch @ a, b) - F.wedge(a, Sch @ b)
    return Ric, scal, W


for lam, sval in [(-0.5, 0.0), (-0.5, 0.5), (-0.5, 1 / np.sqrt(8)), (-0.5, np.sqrt(0.75)), (0.3, 0.5), (-1.0, np.sqrt(3.0 / 8))]:
    Fl = Fibre(eta, lam)
    Rfun = lambda a, b: Fl.R(a, b, sval)
    Ric, scal, W = weyl_op(Fl, Rfun)
    k = Fl.kappa(sval)
    P0 = np.eye(10) - np.outer(Fl.unit, Fl.GM @ Fl.unit) / (Fl.unit @ Fl.GM @ Fl.unit)
    RicExp = (8 * k - 1) * (P0.T @ Fl.GM @ P0)
    Wop = np.array([np.linalg.lstsq(np.array([Fl.wedge(E[i], E[j]).ravel() for (i, j) in pairs]).T, W(E[i], E[j]).ravel(), rcond=None)[0] for (i, j) in pairs]).T
    Rop = np.array([np.linalg.lstsq(np.array([Fl.wedge(E[i], E[j]).ravel() for (i, j) in pairs]).T, Rfun(E[i], E[j]).ravel(), rcond=None)[0] for (i, j) in pairs]).T
    wev = np.sort(np.real(np.linalg.eigvals(Wop)))
    wvals = sorted(set(np.round(wev, 5)))
    P('C4 lam=%+.2f s=%.4f kappa=%+.4f : |Ric - (8k-1) G|m0| = %.1e ; scal = %+.4f (9(8k-1) = %+.4f) ; |Riem|^2 = %.4f (formula %.4f)'
      % (lam, sval, k, np.abs(Ric - RicExp).max(), scal, 9 * (8 * k - 1), 4 * np.trace(Rop @ Rop), 4 * (6 * (k - .75) ** 2 + 30 * k * k)))
    P('     Weyl operator eigenvalues: multiplicity', {float(x): int(np.sum(np.abs(wev - x) < 1e-4)) for x in wvals}, ' |Weyl|^2 = %.4f' % (4 * np.trace(Wop @ Wop)))
    if lam == -0.5 and sval == 0.0:
        W_ref = [[W(E[i], E[j]) for j in range(10)] for i in range(10)]
    if lam == -0.5 and sval != 0.0:
        P('     Weyl (1,3) tensor equal to that of s = 0: %.1e' % max(np.abs(W(E[i], E[j]) - W_ref[i][j]).max() for i in range(10) for j in range(10)))

# ---------------- C5 holonomy ----------------
def hol(Fl, sval, label):
    Rs = [Fl.R(E[i], E[j], sval) for (i, j) in pairs]
    Ls = [Fl.Lam(E[c], sval) for c in range(10)]
    d_pt = dim_span(Rs)
    d_cl, _ = lie_closure(Rs)
    dR = []
    for c in range(10):
        for (i, j) in pairs:
            dR.append(Ls[c] @ Fl.R(E[i], E[j], sval) - Fl.R(E[i], E[j], sval) @ Ls[c]
                      - Fl.R(Ls[c] @ E[i], E[j], sval) - Fl.R(E[i], Ls[c] @ E[j], sval))
    d1 = dim_span(Rs + dR) if np.abs(np.array(dR)).max() > 1e-12 else d_pt
    d1c, _ = lie_closure(Rs + dR) if np.abs(np.array(dR)).max() > 1e-12 else (d_cl, None)
    dN, basis = lie_closure(Rs, derivs=Ls)
    # Killing form signature of the closure
    B = np.array([b.ravel() for b in basis])
    def cf(X):
        return np.linalg.lstsq(B.T, X.ravel(), rcond=None)[0]
    adm = [np.array([cf(b1 @ b2 - b2 @ b1) for b2 in basis]).T for b1 in basis]
    Kf = np.array([[np.trace(x @ y) for y in adm] for x in adm])
    ev = np.linalg.eigvalsh(Kf)
    P('C5 %-34s span R at point %2d ; Lie closure of R %2d ; span(R, nabla R) %2d ; closure(R, nabla R) %2d ; Nomizu closure %2d ; Killing (neg,0,pos) = (%d,%d,%d)'
      % (label, d_pt, d_cl, d1, d1c, dN, np.sum(ev < -1e-7), np.sum(np.abs(ev) < 1e-7), np.sum(ev > 1e-7)))


hol(Fibre(eta, -0.5), 0.0, 'lam=-1/2 s=0')
hol(Fibre(eta, -0.5), 0.5, 'lam=-1/2 s=1/2 (DeWitt)')
hol(Fibre(eta, -0.5), 1 / np.sqrt(8), 'lam=-1/2 s=8^-1/2 (Ricci-flat)')
hol(Fibre(eta, -0.5), np.sqrt(0.75), 'lam=-1/2 s=(3/4)^1/2 (kappa=3/4)')
hol(Fibre(eta, -0.5), -0.23, 'lam=-1/2 s=-0.23')
hol(Fibre(eta, -1.0), 0.5, 'lam=-1 s=1/2')
hol(Fibre(eta, 0.3), 0.5, 'lam=+0.3 s=1/2 (signature (7,3))')

# ---------------- C6 the observer's polarisation ----------------
F = Fibre(eta, -0.5)


def hm(entries):
    h = np.zeros((4, 4))
    for (i, j), val in entries.items():
        h[i, j] = val
        h[j, i] = val
    return F.vec(h)


def polarisation(Lmat):
    """V+ and V- of the observer u = Lmat applied to d_t (h -> L^T h L pulled back); returns R_pol"""
    Vp = [hm({(1, 2): 1}), hm({(1, 3): 1}), hm({(2, 3): 1}), hm({(1, 1): 1, (2, 2): -1}),
          hm({(1, 1): 1, (2, 2): 1, (3, 3): -2}), hm({(0, 0): 1, (1, 1): 1 / 3, (2, 2): 1 / 3, (3, 3): 1 / 3})]
    Vm = [hm({(0, 1): 1}), hm({(0, 2): 1}), hm({(0, 3): 1}), F.vec(eta)]
    Li = np.linalg.inv(Lmat)
    tf = lambda v: F.vec(Li.T @ F.mat(v) @ Li)
    Vp = [tf(v) for v in Vp]
    Vm = [tf(v) for v in Vm]
    B = np.array(Vp + Vm).T
    Rp = B @ np.diag([1] * 6 + [-1] * 4) @ np.linalg.inv(B)
    return Vp, Vm, Rp


Vp, Vm, Rpol = polarisation(np.eye(4))
Gp = np.array([[a @ F.GM @ b for b in Vp] for a in Vp])
Gm_ = np.array([[a @ F.GM @ b for b in Vm] for a in Vm])
Gx = np.array([[a @ F.GM @ b for b in Vm] for a in Vp])
P('C6 polarisation: G on V+ positive: %s ; on V- negative: %s ; V+ _|_ V-: %.1e ; R_pol in O(V,G): %.1e'
  % (np.all(np.linalg.eigvalsh(Gp) > 0), np.all(np.linalg.eigvalsh(Gm_) < 0), np.abs(Gx).max(), np.abs(Rpol.T @ F.GM @ Rpol - F.GM).max()))
theta = Ad_op(Rpol)
Pk = (np.eye(45) + theta) / 2
Pp = (np.eye(45) - theta) / 2
P('C6 dim k = %d, dim p = %d' % (round(np.trace(Pk)), round(np.trace(Pp))))
for mult in (9, 6, 30):
    Pj = comp[mult]
    P('C6 Lorentz component %2d : [theta, P_comp] = %.1e ; dim(k ^ comp) = %d ; dim(p ^ comp) = %d'
      % (mult, np.abs(theta @ Pj - Pj @ theta).max(), round(np.trace(Pk @ Pj)), round(np.trace(Pp @ Pj))))
for sval in [0.0, 0.5, 1.0]:
    Rop = curv_op(lambda a, b: F.R(a, b, sval))
    P('C6 s=%.2f : |[theta, curvature operator]| = %.1e ; |P_p Rop P_k| = %.1e ; rank(P_k Rop P_k) = %d ; rank(P_p Rop P_p) = %d'
      % (sval, np.abs(theta @ Rop - Rop @ theta).max(), np.abs(Pp @ Rop @ Pk).max(),
         np.linalg.matrix_rank(Pk @ Rop @ Pk, 1e-9), np.linalg.matrix_rank(Pp @ Rop @ Pp, 1e-9)))
# time reflection and trace reflection
Tref = F.op_from_A(lambda A: np.diag([-1.0, 1, 1, 1]) @ A @ np.diag([-1.0, 1, 1, 1]))
sig = np.eye(10) - 2 * np.outer(F.unit, F.GM @ F.unit) / (F.unit @ F.GM @ F.unit)
P('C6 R_pol = (time reflection) o (trace reflection): %.1e' % np.abs(Rpol - Tref @ sig).max())
# a boosted observer
def boost(rap, axis):
    X = np.zeros((4, 4))
    X[0, axis] = X[axis, 0] = rap
    w_, v_ = np.linalg.eigh(X)
    return v_ @ np.diag(np.exp(w_)) @ v_.T


_, _, Rpol2 = polarisation(boost(0.7, 1))
theta2 = Ad_op(Rpol2)
Rop = curv_op(lambda a, b: F.R(a, b, 0.5))
P('C6 boosted observer: R_pol\' in O(V,G) %.1e ; |[theta\', Rop]| = %.1e ; |theta\' - theta| = %.2f ; dim(k ^ k\') = %d'
  % (np.abs(Rpol2.T @ F.GM @ Rpol2 - F.GM).max(), np.abs(theta2 @ Rop - Rop @ theta2).max(), np.abs(theta2 - theta).max(),
     45 - np.linalg.matrix_rank(np.vstack([np.eye(45) - theta, np.eye(45) - theta2]), 1e-9)))
# span of Lorentz conjugates of k
kb = [v_ for v_ in np.linalg.svd(Pk)[0][:, :21].T]
allk = []
for trial in range(6):
    X = sum(rng.normal() * L for L in LG)
    w_, v_ = np.linalg.eig(X)
    Lm = np.real(v_ @ np.diag(np.exp(w_)) @ np.linalg.inv(v_))
    _, _, Rp_ = polarisation(Lm)
    th_ = Ad_op(Rp_)
    allk += list(np.linalg.svd((np.eye(45) + th_) / 2)[0][:, :21].T)
P('C6 span of k over 6 random observers: dim', dim_span(allk), '; intersection of the k\'s: dim',
  45 - np.linalg.matrix_rank(np.vstack([np.eye(45) - Ad_op(polarisation(boost(r_, ax))[2]) for r_, ax in [(0, 1), (0.5, 1), (0.6, 2), (0.4, 3)]]), 1e-9))
# Lorentz commutant on so(6,4)
rows = []
I45 = np.eye(45)
for a in adL:
    rows.append(np.kron(I45, a) - np.kron(a.T, I45))
Mbig = np.vstack(rows)
sv = np.linalg.svd(Mbig, compute_uv=False)
P('C6 dim of the commutant of SO_0(1,3) in End(so(6,4)):', int(np.sum(sv < 1e-8 * sv[0])))
Par = Ad_op(F.op_from_A(lambda A: np.diag([1.0, -1, -1, -1]) @ A @ np.diag([1.0, -1, -1, -1])))
u_, s2, vt = np.linalg.svd(Mbig)
null = vt[-int(np.sum(sv < 1e-8 * sv[0])):]
# parity-invariant part of the commutant  (vec convention: column-stacking)
inv = []
for vv in null:
    M_ = vv.reshape(45, 45).T
    inv.append((M_ + Par @ M_ @ np.linalg.inv(Par)) / 2)
P('C6 dim of the commutant of O(1,3) (with parity):', dim_span(inv),
  '; P_k in the SO_0 commutant: %s (max |[P_k, ad L]| = %.2f)' % (max(np.abs(Pk @ a - a @ Pk).max() for a in adL) < 1e-9, max(np.abs(Pk @ a - a @ Pk).max() for a in adL)))
# grading of nabla R
sval = 0.5
Ls = [F.Lam(E[c], sval) for c in range(10)]
viol = 0.0
tot = 0.0
bas = Vp + Vm
grade = [0] * 6 + [1] * 4
for c in range(10):
    Lc = F.Lam(bas[c], sval)
    for i in range(10):
        for j in range(i + 1, 10):
            D = (Lc @ F.R(bas[i], bas[j], sval) - F.R(bas[i], bas[j], sval) @ Lc
                 - F.R(Lc @ bas[i], bas[j], sval) - F.R(bas[i], Lc @ bas[j], sval))
            cD = coords(D)
            par = (grade[c] + grade[i] + grade[j]) % 2
            wrong = Pp @ cD if par == 0 else Pk @ cD
            viol = max(viol, np.abs(wrong).max())
            tot = max(tot, np.abs(cD).max())
P('C6 s=1/2: (nabla_C R)(A,B) for A,B,C in V+/V-: largest component in the WRONG parity class %.3f (largest overall %.3f)' % (viol, tot))
img = [F.R(E[i], E[j], 0.5) for (i, j) in pairs]
Bimg = span_basis([coords(x) for x in img])
P('C6 image of the curvature at the point (s=1/2): dim %d ; its part in k: dim %d ; = so(m0): %s'
  % (Bimg.shape[0], round(np.trace(Pk @ Bimg.T @ Bimg)), np.abs(np.array([x @ F.unit for x in img])).max() < 1e-12))

# ---------------- C7 the metric connection with torsion ----------------
for lam, sval in [(-0.5, 0.5), (-0.5, 1.0), (0.3, 0.7)]:
    Fl = Fibre(eta, lam)
    t = sval / (2 * (1 + 4 * lam))
    Lt = [t * Fl.wedge(E[c], Fl.unit) for c in range(10)]
    dmax = 0
    tors = 0
    for (i, j) in pairs:
        Rt = Lt[i] @ Lt[j] - Lt[j] @ Lt[i] + Fl.Rsym(E[i], E[j])
        dmax = max(dmax, np.abs(Rt - Fl.R(E[i], E[j], sval)).max())
        tors = max(tors, np.abs(Lt[i] @ E[j] - Lt[j] @ E[i]).max())
    dN, _ = lie_closure([Lt[i] @ Lt[j] - Lt[j] @ Lt[i] + Fl.Rsym(E[i], E[j]) for (i, j) in pairs], derivs=Lt)
    P('C7 lam=%+.2f t=%+.4f (s=%.2f): |R_torsion - R_LC(densitised)| = %.1e ; kappa_t = -4 t^2 (1+4lam) = %+.4f ; torsion nonzero: %s ; holonomy dim %d'
      % (lam, t, sval, dmax, -4 * t * t * (1 + 4 * lam), tors > 1e-9, dN))
out.close()
