# rf2_algebra.py  (referee FH, items 1 (operator), 2 (holonomy), 3 (k and the curvature), 6 (Pontryagin))
# All curvature data come from the CHART code (rfcommon) at g = eta; the closed formula is not used.
# EXPECTATION, written before the first run:
#  A1  Curvature operator Q: so(V) -> so(V), a^b -> R(a,b), preserves 9 = V_0^g, 6 = Lorentz image, 30 = rest, with
#      eigenvalues 0, kappa-3/4, kappa.  It is symmetric for the trace form.
#  A2  Trace-form (Killing) signature (compact, noncompact) of the components: 9 -> (3,6), 6 -> (3,3), 30 -> (15,15).
#      So NO sign of Q or of <Q.,.> separates compact from noncompact directions.
#  A3  [theta_u, Q] = 0 for the observer u = d_t and for a boosted one; k_u meets 9, 6, 30 in 3, 3, 15.
#      Q on k_u: 0 (x3), kappa-3/4 (x3), kappa (x15); on p_u: 0 (x6), kappa-3/4 (x3), kappa (x15).
#  A4  span R at a point: 6 (s=0), 36 (s != 0, 30 at kappa=3/4); with nabla R: 45; inside so(V,G) (dim 45), hence
#      EQUAL to so(6,4): a 45-dimensional subalgebra of a 45-dimensional algebra.  Killing signature (21 neg, 24 pos).
#      A parabolic so(6,3) |x R^9 cannot occur: it is not a subalgebra of so(6,4).
#  A5  point values of R meet k_u in 18; the 3 missing = shift ^ g = so(V_-)/so(3); nabla R supplies them.
#  A6  Sectional curvature: no definite sign on (+,+), (-,-) or (+,-) planes: for traceless a, b
#      K = kappa + (1/4) tr([A,B]^2)/(|a|^2|b|^2 - (a.b)^2), and tr([A,B]^2) takes both signs in every class.
#  A7  First Pontryagin form tr(R^R) = 0 identically (hand proof: Bianchi + Jacobi).
#  A8  Commutant of the Lorentz image on so(6,4): 5 for SO_0(1,3), 3 with parity/time reflection.
import numpy as np, itertools
from rfcommon import *

np.set_printoptions(linewidth=160, precision=4, suppress=True)
lam = -0.5
x0 = vec(ETA)


def onb(lam, L=None):
    """G-orthonormal basis adapted to the observer u (u = L applied to d_t; L in SO_0(1,3)); rows = coordinates."""
    B = []
    def sym(i, j):
        H = np.zeros((4, 4)); H[i, j] += 1; H[j, i] += 1; return H
    Vp = [np.diag([0, 1., -1, 0]), sym(1, 2), sym(1, 3), sym(2, 3), np.diag([0, 1., 1, -2]), np.diag([1, 1 / 3, 1 / 3, 1 / 3])]
    Vm = [sym(0, 1), sym(0, 2), sym(0, 3), ETA.copy()]
    out = []
    for H in Vp + Vm:
        if L is not None:
            Li = np.linalg.inv(L)
            H = Li.T @ H @ Li
        n = Gform(ETA, H, H, lam)
        out.append(vec(H) / np.sqrt(abs(n)))
    return np.array(out)       # 10 x 10, rows = basis vectors in chart coordinates


def boost(rap, axis=1):
    L = np.eye(4)
    L[0, 0] = L[axis, axis] = np.cosh(rap)
    L[0, axis] = L[axis, 0] = np.sinh(rap)
    return L


Bs = onb(lam)                                # rows e_I
Gc = np.array([[Gform(ETA, E[a], E[b], lam) for b in range(10)] for a in range(10)])
sig = np.diag(Bs @ Gc @ Bs.T).round(12)
print("signs of the orthonormal basis:", sig)
assert np.allclose(Bs @ Gc @ Bs.T, np.diag(sig))
S = np.diag(sig)
Binv = np.linalg.inv(Bs)                     # coordinates -> o.n. components: v_I = v_a Binv[a,I]

pairs = list(itertools.combinations(range(10), 2))


def wedge(I, J):
    """(e_I ^ e_J) w = G(e_J,w) e_I - G(e_I,w) e_J in the o.n. basis (matrix acting on components)."""
    X = np.zeros((10, 10))
    X[I, J] = sig[J]
    X[J, I] = -sig[I]
    return X


WB = np.array([wedge(I, J) for (I, J) in pairs])       # basis of so(V,G), 45
WBflat = WB.reshape(45, 100)


def coords(X):
    c, res, rk, sv = np.linalg.lstsq(WBflat.T, X.reshape(100), rcond=None)
    assert np.abs(WBflat.T @ c - X.reshape(100)).max() < 1e-6, "not in so(V,G)"
    return c


def to_onb_R(R):
    # R[a,b,c,d] coordinate -> o.n.: R^I_JKL
    return np.einsum('aI,abcd,Jb,Kc,Ld->IJKL', Binv, R, Bs, Bs, Bs)


def lorentz_ops():
    ops = []
    gens = []
    for (i, j) in itertools.combinations(range(4), 2):
        Xm = np.zeros((4, 4)); Xm[i, j] = 1.0
        Xm[j, i] = -ETA[i, i] * ETA[j, j]                    # eta-antisymmetric: eta X + X^T eta = 0
        assert np.allclose(ETA @ Xm + Xm.T @ ETA, 0)
        gens.append(Xm)
        op = np.zeros((10, 10))
        for J in range(10):
            H = mat(Bs[J])
            op[:, J] = vec(-(Xm.T @ H + H @ Xm)) @ Binv
        ops.append(op)
    return gens, np.array(ops)


gens, Lops = lorentz_ops()
Lc = np.array([coords(o) for o in Lops])                  # 6 x 45
kill = lambda X, Y: np.trace(X @ Y)                        # trace form; Killing form of so(10) = 8 x this
K45 = np.array([[kill(a, b) for b in WB] for a in WB])     # Gram of the basis, trace form
# components
gI = 9                                                     # index of the conformal mode e_g in the o.n. basis
nine = np.array([coords(wedge(I, gI)) for I in range(9)])
six = Lc
# 30 = trace-form orthogonal complement of 9+6
A15 = np.vstack([nine, six])
u_, s_, vt = np.linalg.svd(A15 @ K45)
thirty = vt[15:]
print("dims: nine", np.linalg.matrix_rank(nine), "six", np.linalg.matrix_rank(six), "thirty", thirty.shape[0],
      " total rank", np.linalg.matrix_rank(np.vstack([nine, six, thirty])))


def signature(Sub):
    Gm = Sub @ K45 @ Sub.T
    ev = np.linalg.eigvalsh((Gm + Gm.T) / 2)
    return int((ev < -1e-9).sum()), int((ev > 1e-9).sum()), int((abs(ev) <= 1e-9).sum())


print("A2 trace-form signature (negative = compact, positive = noncompact, null):")
for nm, Sub in [("9", nine), ("6", six), ("30", thirty), ("all 45", np.eye(45))]:
    print(f"   component {nm}: {signature(Sub)}")

# polarisation involution and k, p
Rpol = np.diag([1.] * 6 + [-1.] * 4)
theta = np.array([coords(Rpol @ X @ Rpol) for X in WB]).T     # 45x45: theta acting on coordinates (columns)
kproj = (np.eye(45) + theta) / 2
pproj = (np.eye(45) - theta) / 2
print("dim k, p:", np.linalg.matrix_rank(kproj), np.linalg.matrix_rank(pproj))


def inter_dim(Sub, proj):
    # dimension of Sub (rows span) intersected with image of proj
    Pm = np.eye(45) - proj
    return Sub.shape[0] - np.linalg.matrix_rank(Sub @ Pm.T, tol=1e-8)


print("A3 k_u meets 9, 6, 30 in:", [inter_dim(Sb, kproj) for Sb in (nine, six, thirty)],
      "  p_u meets them in:", [inter_dim(Sb, pproj) for Sb in (nine, six, thirty)])

# boosted observer
Lb = boost(0.7, 1) @ boost(-0.4, 3)
Bs2 = onb(lam, Lb)
Tm = Bs2 @ Binv                 # e'_I = sum_J Tm[I,J] e_J
Rpol2 = Tm.T @ Rpol @ np.linalg.inv(Tm.T)
theta2 = np.array([coords(Rpol2 @ X @ np.linalg.inv(Rpol2)) for X in WB]).T
kproj2 = (np.eye(45) + theta2) / 2
print("   k_u cap k_u' (boosted observer) dimension:",
      45 - np.linalg.matrix_rank(np.vstack([np.eye(45) - kproj, np.eye(45) - kproj2]), tol=1e-8))

# A8 commutant
adL = []
for o in Lops:
    adL.append(np.array([coords(o @ X - X @ o) for X in WB]).T)
adL = np.array(adL)
rows = []
I45 = np.eye(45)
for a in adL:
    rows.append(np.kron(I45, a) - np.kron(a.T, I45))
Cm = np.vstack(rows)
sv = np.linalg.svd(Cm, compute_uv=False)
print("A8 commutant of SO_0(1,3) on so(6,4): dimension", int((sv < 1e-9).sum()))
Tref = np.diag([-1., 1, 1, 1])                             # time reflection on spacetime
opT = np.zeros((10, 10))
for J in range(10):
    opT[:, J] = vec(Tref.T @ mat(Bs[J]) @ Tref) @ Binv
AdT = np.array([coords(opT @ X @ opT) for X in WB]).T
rowsT = [np.kron(I45, AdT) - np.kron(AdT.T, I45)]
sv = np.linalg.svd(np.vstack(rows + rowsT), compute_uv=False)
print("   with time reflection added: dimension", int((sv < 1e-9).sum()))
sigma = np.diag([1.] * 9 + [-1.])                          # reflection of the trace direction
print("   R_pol = T_u o sigma:", np.abs(Rpol - opT @ sigma).max())

for s in [0.0, 0.5, 8 ** -0.5, np.sqrt(0.75), 1.0]:
    kap = -s * s / (1 + 4 * lam)
    print(f"\n===== s = {s:.4f}, lam = {lam}, kappa = {kap:.4f} =====")
    R = to_onb_R(riemann(x0, s, lam))
    # operators R(e_K,e_L) and the curvature operator
    Rc = np.array([coords(R[:, :, K, L]) for (K, L) in pairs])      # 45 x 45: row (K,L) -> coords of R(e_K,e_L)
    Q = Rc.T                                                        # Q acting on coordinate columns
    print("A1 Q symmetric for the trace form:", np.abs(K45 @ Q - (K45 @ Q).T).max())
    for nm, Sub in [("9", nine), ("6", six), ("30", thirty)]:
        # Q restricted: Sub rows -> Q Sub^T ; express in Sub
        img = (Q @ Sub.T).T
        coef, *_ = np.linalg.lstsq(Sub.T, img.T, rcond=None)
        resid = np.abs(Sub.T @ coef - img.T).max()
        ev = np.linalg.eigvals(coef)
        print(f"   Q on {nm}: invariant (resid {resid:.1e}); eigenvalues min {ev.real.min():+.6f} max {ev.real.max():+.6f}"
              f"  (expected {dict([('9', 0.0), ('6', kap - 0.75), ('30', kap)])[nm]:+.6f})")
    print("A3 |[theta_u, Q]| =", f"{np.abs(theta @ Q - Q @ theta).max():.1e}", "  boosted observer:",
          f"{np.abs(theta2 @ Q - Q @ theta2).max():.1e}")
    for nm, proj in [("k_u", kproj), ("p_u", pproj)]:
        u2, s2, v2 = np.linalg.svd(proj)
        basis = u2[:, :int((s2 > 1e-9).sum())]
        Qr = np.linalg.pinv(basis) @ Q @ basis
        ev = np.sort(np.linalg.eigvals(Qr).real)
        vals, counts = np.unique(ev.round(6), return_counts=True)
        print(f"   Q on {nm}: eigenvalues", dict(zip(vals.tolist(), counts.tolist())))
    # holonomy
    rk0, _ = rank(Rc)
    DR = nabla_riemann(x0, s, lam)
    DRo = np.einsum('Ee,aI,eabcd,Jb,Kc,Ld->EIJKL', Bs, Binv, DR, Bs, Bs, Bs)
    Dc = np.array([coords(DRo[Ei, :, :, K, L]) for Ei in range(10) for (K, L) in pairs])
    rk1, sv1 = rank(np.vstack([Rc, Dc]), tol=1e-5)
    print(f"A4 span R at the point: {rk0};  with first covariant derivative: {rk1}  (singular values 45th/1st "
          f"{sv1[min(44, len(sv1) - 1)] / sv1[0]:.2e}, 46th: {'n/a (only 45 columns)'})")
    # Lie closure of point values
    def closure(C):
        u2, s2, v2 = np.linalg.svd(C, full_matrices=False)
        basis = v2[:int((s2 > 1e-6 * s2[0]).sum())]
        while True:
            mats = [np.einsum('i,ijk->jk', b, WB) for b in basis]
            new = [coords(a @ b - b @ a) for a, b in itertools.combinations(mats, 2)]
            allv = np.vstack([basis] + [np.array(new)]) if new else basis
            u2, s2, v2 = np.linalg.svd(allv, full_matrices=False)
            nb = v2[:int((s2 > 1e-6 * s2[0]).sum())]
            if nb.shape[0] == basis.shape[0]:
                return nb
            basis = nb
    if rk0 > 0:
        cl = closure(Rc)
        print(f"   Lie closure of the point values: {cl.shape[0]}; trace-form signature {signature(cl)};"
              f" meets k_u in {inter_dim(cl, kproj)}")
        # which k directions are missing
        if cl.shape[0] == 36:
            # complement of cl in k
            u2, s2, v2 = np.linalg.svd(kproj)
            kb = u2[:, :21].T
            # shift ^ g
            sg = np.array([coords(wedge(I, gI)) for I in (6, 7, 8)])
            Pcl = cl.T @ np.linalg.pinv(cl.T)
            print("   shift^g in k_u:", np.abs((np.eye(45) - kproj) @ sg.T).max() < 1e-12,
                  "; shift^g orthogonal (trace form) to the point values:", np.abs(cl @ K45 @ sg.T).max() < 1e-8,
                  "; rank(point values + shift^g) meets k in",
                  inter_dim(np.vstack([cl, sg]), kproj))
            # does nabla R contain shift ^ g?
            u3, s3, v3 = np.linalg.svd(Dc, full_matrices=False)
            Db = v3[:int((s3 > 1e-5 * s3[0]).sum())]
            print(f"   span of nabla R values: {Db.shape[0]}; contains shift^g:",
                  np.linalg.matrix_rank(np.vstack([Db, sg]), tol=1e-5) == Db.shape[0],
                  "; nabla R is theta-sigma odd, i.e. lies in the component 9:",
                  np.linalg.matrix_rank(np.vstack([nine, Db]), tol=1e-5) == 9)
    if rk1 == 45:
        # Killing form of the span (=so(V,G)): computed from structure constants in the R, nabla R basis itself
        allv = np.vstack([Rc, Dc])
        u2, s2, v2 = np.linalg.svd(allv, full_matrices=False)
        hb = v2[:45]
        mats = [np.einsum('i,ijk->jk', b, WB) for b in hb]
        ad = np.zeros((45, 45, 45))
        for i, a in enumerate(mats):
            for j, b in enumerate(mats):
                ad[i, :, j] = np.linalg.lstsq(hb.T, coords(a @ b - b @ a), rcond=None)[0]
        Kf = np.einsum('ijk,lkj->il', ad, ad)
        ev = np.linalg.eigvalsh((Kf + Kf.T) / 2)
        print(f"   Killing form of the 45-dim algebra: (neg, pos, zero) = ({(ev < -1e-6).sum()}, {(ev > 1e-6).sum()},"
              f" {(abs(ev) <= 1e-6).sum()})  -> nondegenerate, semisimple; = so(6,4) (it IS so(V,G) by dimension)")

    # A6 sectional curvature by causal type of the plane
    rng = np.random.default_rng(7)
    Rl = np.einsum('IM,MJKL->IJKL', S, R)                 # R_IJKL
    def sect(a, b):
        num = np.einsum('I,J,K,L,IJKL->', a, b, a, b, Rl)   # G(R(a,b)b,a)
        den = (a @ S @ a) * (b @ S @ b) - (a @ S @ b) ** 2
        return num / den
    res = {}
    for typ in ["++ (in V_0)", "-- (in V_0)", "+- (in V_0)", "++ obs (both in V_+ of u)", "-- obs (both in V_-)", "-- with g"]:
        vals = []
        for _ in range(4000):
            if typ.startswith("++ obs"):
                a = np.r_[rng.standard_normal(6), np.zeros(4)]; b = np.r_[rng.standard_normal(6), np.zeros(4)]
            elif typ.startswith("-- obs"):
                a = np.r_[np.zeros(6), rng.standard_normal(4)]; b = np.r_[np.zeros(6), rng.standard_normal(4)]
            else:
                # random Lorentz-rotated... use random vectors in V_0 (or V) and filter by type of the plane
                a = rng.standard_normal(10); b = rng.standard_normal(10)
                if "V_0" in typ:
                    a[9] = 0; b[9] = 0
                # boost-mix to avoid observer adaptation
                gram = np.array([[a @ S @ a, a @ S @ b], [a @ S @ b, b @ S @ b]])
                ev = np.linalg.eigvalsh(gram)
                t = "++" if ev.min() > 0 else ("--" if ev.max() < 0 else "+-")
                if t != typ[:2]:
                    continue
            vals.append(sect(a, b))
        if vals:
            res[typ] = (min(vals), max(vals), len(vals))
    for k_, v_ in res.items():
        print(f"A6 sectional curvature, planes {k_:28s}: min {v_[0]:+9.4f}  max {v_[1]:+9.4f}  (n={v_[2]})")

    # A7 first Pontryagin form
    if s in (0.0, 0.5):
        mx = 0.0
        for (a, b, c, d) in itertools.combinations(range(10), 4):
            v = (np.trace(R[:, :, a, b] @ R[:, :, c, d]) - np.trace(R[:, :, a, c] @ R[:, :, b, d])
                 + np.trace(R[:, :, a, d] @ R[:, :, b, c]))
            mx = max(mx, abs(v))
        print(f"A7 max |tr(R^R)| over 210 quadruples: {mx:.1e}")
