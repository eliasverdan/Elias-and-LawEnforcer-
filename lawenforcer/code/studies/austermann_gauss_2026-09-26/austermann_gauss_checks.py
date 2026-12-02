#!/usr/bin/env python3
"""
austermann_gauss_checks.py  (2026-09-26)

Checks of the Gauss-equation dynamics in S. Austermann,
  "Pati-Salam gauge unification from the Lorentzian DeWitt metric",
  Phys. Lett. B 877 (2026) 140447, section 4, eq. (6),
and in his Zenodo Paper 3 (v1 doi:10.5281/zenodo.18860691,
v8 doi:10.5281/zenodo.20451939; sources in literature/austermann_2026/),
evaluated on the metric his Prop. 3.1 ("Second fundamental form invariants")
actually uses: the tautological ("chimeric") metric on Y = Met(X) over a flat
base with the trivial horizontal distribution,

    G_Y(x, S) = S_{mu nu} dx^mu dx^nu + G_lam(S)(dS, dS),
    G_lam(S)(h, k) = tr(S^-1 h S^-1 k) + lam tr(S^-1 h) tr(S^-1 k),

lam = -1/2 in the corpus convention (= Austermann's "- 1/2 tr tr").
The trivial section is x -> (x, S0) with S0 = delta (Euclidean base, his
Paper 3 setting) or S0 = eta = diag(-1,1,1,1) (Lorentzian base).

EXPECTATIONS, written into this file before its first run (hand derivations):
 E1  |II|^2 = 2 and |H|^2 = -1 at the Euclidean trivial section
     (reproduces his Prop. 3.1; a check that we compute the same objects).
 E2  Gauss sign.  The leaf {S = S0} is flat, so R_X = 0.  The standard Gauss
     equation R_X = R_Y^tan + |H|^2 - |II|^2 predicts R_Y^tan = |II|^2 - |H|^2
     (= +3 Euclidean).  His printed decomposition
     R_Y = R_X + |H|^2 - |II|^2 + 2 Ric_mixed + R_perp needs R_Y^tan = -3.
     KILL of this expectation: R_Y^tan = |H|^2 - |II|^2.
 E3  The fibres {x = const} are totally geodesic, so the vertical block of R_Y
     is the fibre scalar curvature R_F = -9 for both base signatures
     (corpus S06 / script 515), not -36 (his Paper 3, Euclidean) or -30
     (his Paper 3 v8 quoting "Paper 8", Lorentzian).
 E4  The normal connection of the trivial section is flat, R_perp = 0, and the
     Ricci equation holds with the ambient curvature R_Y(u,v,xi,eta) cancelling
     the shape-operator commutators exactly.  His "[A_m, A_n] != 0 for 24 of
     45 pairs, sum |[A_m,A_n]|^2 = 9/8" is then reproduced as ambient
     curvature, with no normal field strength at all.
 E5  Killing vectors K_a(S) = a^T S + S a of the isotropy algebra vanish at the
     section.  The Kaluza-Klein kinetic metric h_ab = G(K_a, K_b)(S0) therefore
     has the isotropy algebra (so(4) resp. so(1,3), dim 6) as its kernel: under
     the section condition he adopts, his o(4) Yang-Mills coefficient is zero.
     On the complementary 10 generators h_ab has the DeWitt inertia
     ((9,1) Euclidean, (6,4) Lorentzian).
 E6  His second-order form tr(ad_a^T G ad_b) equals 6 delta on Euclidean o(4)
     (reproduces his Prop. 5.1).  The invariant analogue on so(1,3),
     tr(G^-1 M_a^T G M_b), is indefinite with inertia (3,3).
 E7  The rotation image rho(so(3)) acts on the negative-norm 4-plane V- as the
     diagonal su(2) of su(2)_L + su(2)_R: equal self-dual and anti-self-dual
     parts.  The Lorentz SU(2)s are not Pati-Salam's L and R.
 E8  sigma_2 structure.  (a) |H|^2 - |II|^2 = sum_alpha eps_alpha
     [(tr A_alpha)^2 - tr A_alpha^2] = sum_alpha eps_alpha 2 sigma_2(A_alpha).
     (b) For complex symmetric 8x8 H: t^2 - q = 2 sigma_2(H H^dag)
     = 2 sum |2x2 minors of H|^2 (Cauchy-Binet), t = tr HH^dag, q = tr (HH^dag)^2.
     (c) V = 2 c4 q + kG (t^2 - q) has rank one as its unique fixed-t minimum
     iff kG > 2 c4.
 E9  The tautological mean curvature of the trivial section is proportional to
     S0 itself (the conformal direction) and has negative DeWitt norm in both
     signatures.

numpy only; runs in seconds.
"""

import itertools
import numpy as np

np.set_printoptions(precision=6, suppress=True, linewidth=120)
LAM = -0.5
PASS = FAIL = 0


def check(label, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {label}" + (f"   {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {label}" + (f"   {detail}" if detail else ""))
    return cond


def inertia(M, tol=1e-9):
    w = np.linalg.eigvalsh((M + M.T) / 2)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())


# ---------------------------------------------------------------------------
# Basis of Sym^2(R^4), orthonormal for tr(hk) (Austermann's basis)
# ---------------------------------------------------------------------------
PAIRS = [(i, j) for i in range(4) for j in range(i, 4)]
BASIS = []
for (i, j) in PAIRS:
    E = np.zeros((4, 4))
    if i == j:
        E[i, i] = 1.0
    else:
        E[i, j] = E[j, i] = 1.0 / np.sqrt(2)
    BASIS.append(E)
BASIS = np.array(BASIS)            # (10, 4, 4)
NV = 10
NH = 4
N = NH + NV


def coords(M):
    """Coordinates of a symmetric matrix in BASIS (tr-orthonormal)."""
    return np.array([np.trace(E @ M) for E in BASIS])


def dewitt(S, lam=LAM):
    W = np.linalg.inv(S)
    G = np.zeros((NV, NV))
    for m in range(NV):
        for n in range(NV):
            G[m, n] = (np.trace(W @ BASIS[m] @ W @ BASIS[n])
                       + lam * np.trace(W @ BASIS[m]) * np.trace(W @ BASIS[n]))
    return G


# ---------------------------------------------------------------------------
# The 14D tautological metric and its fibre derivatives at y = 0, analytically
# ---------------------------------------------------------------------------
def metric_jets(S0, lam=LAM):
    """G, dG[c,a,b] = d_c G_ab, ddG[c,d,a,b] at the point (x, S0).
    Only fibre coordinates (indices 4..13) carry dependence."""
    W = np.linalg.inv(S0)
    dW = np.array([-W @ E @ W for E in BASIS])                       # (10,4,4)
    ddW = np.array([[W @ BASIS[k] @ W @ BASIS[l] @ W + W @ BASIS[l] @ W @ BASIS[k] @ W
                     for l in range(NV)] for k in range(NV)])       # (10,10,4,4)
    G = np.zeros((N, N))
    G[:NH, :NH] = S0
    G[NH:, NH:] = dewitt(S0, lam)
    dG = np.zeros((N, N, N))
    ddG = np.zeros((N, N, N, N))
    tr = np.trace
    for k in range(NV):
        # horizontal block: d_k S_{mu nu} = (e_k)_{mu nu}; second derivatives 0
        dG[NH + k, :NH, :NH] = BASIS[k]
        for m in range(NV):
            for n in range(NV):
                em, en = BASIS[m], BASIS[n]
                dG[NH + k, NH + m, NH + n] = (
                    tr(dW[k] @ em @ W @ en) + tr(W @ em @ dW[k] @ en)
                    + lam * (tr(dW[k] @ em) * tr(W @ en) + tr(W @ em) * tr(dW[k] @ en)))
    for k in range(NV):
        for l in range(NV):
            for m in range(NV):
                for n in range(NV):
                    em, en = BASIS[m], BASIS[n]
                    ddG[NH + k, NH + l, NH + m, NH + n] = (
                        tr(ddW[k, l] @ em @ W @ en) + tr(dW[k] @ em @ dW[l] @ en)
                        + tr(dW[l] @ em @ dW[k] @ en) + tr(W @ em @ ddW[k, l] @ en)
                        + lam * (tr(ddW[k, l] @ em) * tr(W @ en)
                                 + tr(dW[k] @ em) * tr(dW[l] @ en)
                                 + tr(dW[l] @ em) * tr(dW[k] @ en)
                                 + tr(W @ em) * tr(ddW[k, l] @ en)))
    return G, dG, ddG


def riemann_from_jets(G, dG, ddG):
    """R^a_{bcd} = d_c Gam^a_{db} - d_d Gam^a_{cb} + Gam^a_{ce} Gam^e_{db}
    - Gam^a_{de} Gam^e_{cb}  (R(X,Y)Z = [nabla_X, nabla_Y]Z - nabla_[X,Y] Z)."""
    Gi = np.linalg.inv(G)
    n = G.shape[0]
    # Gamma_{a,bc}: dG[c,a,b] = d_c G_ab ;  G1[a,b,c] = 1/2 (d_b G_ac + d_c G_ab - d_a G_bc)
    G1 = 0.5 * (dG.transpose(1, 0, 2) + dG.transpose(1, 2, 0) - dG)
    Gam = np.einsum('ad,dbc->abc', Gi, G1)
    # d_e Gamma_{a,bc}
    dG1 = 0.5 * (ddG.transpose(0, 2, 1, 3) + ddG.transpose(0, 2, 3, 1) - ddG)
    # ddG[e,c,a,b] = d_e d_c G_ab ; dG1[e,a,b,c] = 1/2 (d_e d_b G_ac + d_e d_c G_ab - d_e d_a G_bc)
    dGi = -np.einsum('af,efg,gd->ead', Gi, dG, Gi)
    dGam = np.einsum('ead,dbc->eabc', dGi, G1) + np.einsum('ad,edbc->eabc', Gi, dG1)
    # R^a_{bcd}
    R = (np.einsum('cadb->abcd', dGam) - np.einsum('dacb->abcd', dGam)
         + np.einsum('ace,edb->abcd', Gam, Gam) - np.einsum('ade,ecb->abcd', Gam, Gam))
    return R, Gam, Gi


def riemann_fd(metric_fn, z0, h=1e-4):
    """Finite-difference jets of an arbitrary metric function, then Riemann."""
    n = len(z0)
    G = metric_fn(z0)
    dG = np.zeros((n, n, n))
    ddG = np.zeros((n, n, n, n))
    I = np.eye(n)
    for c in range(n):
        dG[c] = (metric_fn(z0 + h * I[c]) - metric_fn(z0 - h * I[c])) / (2 * h)
    for c in range(n):
        for d in range(c, n):
            v = (metric_fn(z0 + h * I[c] + h * I[d]) - metric_fn(z0 + h * I[c] - h * I[d])
                 - metric_fn(z0 - h * I[c] + h * I[d]) + metric_fn(z0 - h * I[c] - h * I[d])) / (4 * h * h)
            ddG[c, d] = ddG[d, c] = v
    return riemann_from_jets(G, dG, ddG)


def block_contractions(R, Gi, H_idx, V_idx):
    """C(A,B) = sum_{a in A} sum_{b,d in B} G^{bd} R^a_{bad}; R_Y = sum_{A,B} C(A,B)."""
    out = {}
    for An, A in (('H', H_idx), ('V', V_idx)):
        for Bn, B in (('H', H_idx), ('V', V_idx)):
            s = 0.0
            for a in A:
                for b in B:
                    for d in B:
                        s += Gi[b, d] * R[a, b, a, d]
            out[An + Bn] = s
    return out


# ---------------------------------------------------------------------------
print("=" * 78)
print("AUSTERMANN GAUSS-EQUATION CHECKS (tautological metric on Met(X), flat base)")
print("=" * 78)

# sign-convention anchor: round 2-sphere of radius 2 has R = +2/r^2 = +0.5
print("\n[0] curvature-sign anchor")
def sphere(z, r=2.0):
    th = z[0]
    return np.diag([r * r, (r * np.sin(th)) ** 2])
Rs, _, Gis = riemann_fd(sphere, np.array([0.9, 0.3]))
Rsph = np.einsum('bd,abad->', Gis, Rs)
check("round S^2 (r=2) has scalar curvature +1/2 in this convention", abs(Rsph - 0.5) < 1e-5, f"R = {Rsph:.7f}")

results = {}
for label, S0 in (("Euclidean S0 = delta", np.eye(4)),
                  ("Lorentzian S0 = eta = diag(-1,1,1,1)", np.diag([-1.0, 1, 1, 1]))):
    print("\n" + "-" * 78)
    print(label)
    print("-" * 78)
    G, dG, ddG = metric_jets(S0)
    R, Gam, Gi = riemann_from_jets(G, dG, ddG)
    H_idx, V_idx = list(range(NH)), list(range(NH, N))

    # finite-difference cross-check of the analytic jets
    def metric_fn(z):
        y = z[NH:]
        S = S0 + np.einsum('m,mij->ij', y, BASIS)
        M = np.zeros((N, N))
        M[:NH, :NH] = S
        M[NH:, NH:] = dewitt(S)
        return M
    Rfd, _, _ = riemann_fd(metric_fn, np.zeros(N))
    check("analytic Riemann agrees with finite differences", np.max(abs(R - Rfd)) < 1e-5,
          f"max |dR| = {np.max(abs(R - Rfd)):.2e}")

    # second fundamental form of the section x -> (x, S0)
    II = Gam[NH:, :NH, :NH]            # II^m_{mu nu} = Gamma^m_{mu nu}
    g = S0
    gi = np.linalg.inv(g)
    Gv = G[NH:, NH:]
    II2 = np.einsum('mn,ac,bd,mab,ncd->', Gv, gi, gi, II, II)
    Hvec = np.einsum('ab,mab->m', gi, II)
    H2 = Hvec @ Gv @ Hvec
    print(f"  |II|^2 = {II2:.6f},  |H|^2 = {H2:.6f}")
    if "Euclidean" in label:
        check("E1 |II|^2 = 2, |H|^2 = -1 (his Prop. 3.1 reproduced)",
              abs(II2 - 2) < 1e-9 and abs(H2 + 1) < 1e-9)

    C = block_contractions(R, Gi, H_idx, V_idx)
    RY = sum(C.values())
    Ric_mixed = C['HV']
    print(f"  R_Y^tan = C(H,H) = {C['HH']:.6f}   C(H,V) = C(V,H) = {C['HV']:.6f} / {C['VH']:.6f}"
          f"   C(V,V) = {C['VV']:.6f}   R_Y = {RY:.6f}")
    RX = 0.0  # the leaf S = S0 is flat
    check("E2 Gauss: R_Y^tan = |II|^2 - |H|^2 (standard sign)", abs(C['HH'] - (II2 - H2)) < 1e-8,
          f"{C['HH']:.6f} vs {II2 - H2:.6f}")
    check("E2 Austermann's printed sign R_Y^tan = |H|^2 - |II|^2 FAILS",
          abs(C['HH'] - (H2 - II2)) > 1e-3, f"would need {H2 - II2:.6f}")

    # fibre totally geodesic?
    IIF = Gam[:NH, NH:, NH:]
    check("E3 fibres totally geodesic (Gamma^mu_{mn} = 0)", np.max(abs(IIF)) < 1e-12)
    check("E3 vertical block C(V,V) = R_F = -9", abs(C['VV'] + 9) < 1e-8, f"C(V,V) = {C['VV']:.6f}")

    # normal connection and Ricci equation
    NC = Gam[NH:, :NH, NH:]            # Gamma^n_{mu m}
    check("E4 normal connection coefficients vanish on the section (R_perp = 0)", np.max(abs(NC)) < 1e-12)
    # shape operators A_m (endomorphisms of T_x X): <A_xi u, v> = <II(u,v), xi>
    # for xi = e_m: (A_m)_{ab} (lowered) = G_mn II^n_ab ; as endomorphism A_m = g^-1 (lowered)
    A = np.array([gi @ np.einsum('n,nab->ab', Gv[m], II) for m in range(NV)])
    comm = np.array([[A[m] @ A[n] - A[n] @ A[m] for n in range(NV)] for m in range(NV)])
    # ambient R_Y(u,v,xi,eta) := <R(u,v) xi, eta> = G_{eta a} R^a_{xi u v}
    Rlow = np.einsum('ea,abcd->ebcd', G, R)          # R_{e b c d} = G_ea R^a_bcd
    max_res = 0.0
    for m in range(NV):
        for n in range(NV):
            for u in range(NH):
                for v in range(NH):
                    amb = Rlow[NH + n, NH + m, u, v]  # <R(u,v) e_m, e_n>
                    com = (g @ comm[m, n])[v, u]      # <[A_m, A_n] u, v>
                    max_res = max(max_res, abs(amb + com))
    check("E4 Ricci eq.: <R_Y(u,v)xi,eta> + <[A_xi,A_eta]u,v> = <R_perp(u,v)xi,eta> = 0",
          max_res < 1e-8, f"max residual {max_res:.2e}")
    if "Euclidean" in label:
        # his Prop. 4.1 uses A_m = Gamma_m, the raw mixed Christoffel matrix (components II^m)
        Araw = np.array([gi @ II[m] for m in range(NV)])
        craw = np.array([[Araw[m] @ Araw[n] - Araw[n] @ Araw[m] for n in range(NV)] for m in range(NV)])
        for name, cm in (("raw A_m = Gamma_m (his definition)", craw),
                         ("metric shape operators A_{e_m}", comm)):
            nz = [(m, n) for m in range(NV) for n in range(m + 1, NV) if np.max(abs(cm[m, n])) > 1e-12]
            ssq = sum(np.sum(cm[m, n] ** 2) for (m, n) in nz)
            span = np.array([cm[m, n].ravel() for (m, n) in nz])
            rk = np.linalg.matrix_rank(span, tol=1e-10)
            print(f"    {name}: {len(nz)} of 45 pairs non-commuting, sum |[A_m,A_n]|^2 = {ssq:.6f},"
                  f" span rank {rk}")
            if "his" in name:
                check("E4 his count reproduced: 24 of 45 pairs, sum |.|^2 = 9/8",
                      len(nz) == 24 and abs(ssq - 9 / 8) < 1e-9)
            check(f"E4 {name}: commutators span only o(4) (rank <= 6)", rk <= 6)

    # E9: mean curvature direction
    Hmat = np.einsum('m,mij->ij', Hvec, BASIS)
    c = np.trace(Hmat @ S0) / np.trace(S0 @ S0)
    check("E9 mean curvature H is proportional to S0 (conformal direction)",
          np.max(abs(Hmat - c * S0)) < 1e-12, f"H = {c:.4f} * S0")
    GH = coords(Hmat) @ Gv @ coords(Hmat)
    check("E9 ... with negative DeWitt norm", GH < 0, f"G(H,H) = {GH:.4f}")

    # E5: Kaluza-Klein kinetic metric from fibre Killing vectors at the section
    gens = []
    for i in range(4):
        for j in range(4):
            a = np.zeros((4, 4))
            a[i, j] = 1.0
            gens.append(a)
    K = np.array([coords(a.T @ S0 + S0 @ a) for a in gens])   # (16,10)
    hKK = K @ Gv @ K.T                                         # (16,16)
    # isotropy: a^T S0 + S0 a = 0
    iso_basis = []
    for i in range(4):
        for j in range(i + 1, 4):
            a = np.zeros((4, 4))
            a[i, j] = 1.0
            a = a - np.linalg.inv(S0) @ a.T @ S0  # S0-antisymmetric: a^T S0 + S0 a = 0
            iso_basis.append(a)
    iso_basis = np.array(iso_basis)
    Kiso = np.array([coords(a.T @ S0 + S0 @ a) for a in iso_basis])
    check("E5 isotropy Killing vectors vanish at the section", np.max(abs(Kiso)) < 1e-12)
    rk = np.linalg.matrix_rank(hKK, tol=1e-9)
    ev = np.linalg.eigvalsh(hKK)
    ine = inertia(hKK)
    want = (9, 1) if "Euclidean" in label else (6, 4)
    check("E5 KK kinetic metric on gl(4): rank 10, kernel = isotropy (dim 6), inertia = DeWitt",
          rk == 10 and ine[:2] == want and ine[2] == 6, f"inertia (+,-,0) = {ine}")

    # E6: Austermann's second-order form / invariant analogue on the isotropy algebra
    def rep_matrix(a):
        """matrix of h -> a^T h + h a on Sym^2 in BASIS coordinates"""
        return np.array([coords(a.T @ E + E @ a) for E in BASIS]).T
    Ms = [rep_matrix(a) for a in iso_basis]
    if "Euclidean" in label:
        def e(i, j):
            m = np.zeros((4, 4)); m[i, j] = 1; m[j, i] = -1; return m
        Lg = [0.5 * (e(0, 1) + e(2, 3)), 0.5 * (e(0, 2) - e(1, 3)), 0.5 * (e(0, 3) + e(1, 2))]
        Rg = [0.5 * (e(0, 1) - e(2, 3)), 0.5 * (e(0, 2) + e(1, 3)), 0.5 * (e(0, 3) - e(1, 2))]
        def ad(k):  # his ad_k h = [k, h]
            return np.array([coords(k @ E - E @ k) for E in BASIS]).T
        hL = np.array([[np.trace(ad(a).T @ Gv @ ad(b)) for b in Lg] for a in Lg])
        hR = np.array([[np.trace(ad(a).T @ Gv @ ad(b)) for b in Rg] for a in Rg])
        hLR = np.array([[np.trace(ad(a).T @ Gv @ ad(b)) for b in Rg] for a in Lg])
        check("E6 his h_L = h_R = 6 I_3, h_LR = 0 (Prop. 5.1 reproduced)",
              np.allclose(hL, 6 * np.eye(3)) and np.allclose(hR, 6 * np.eye(3)) and np.allclose(hLR, 0),
              f"diag hL = {np.diag(hL)}, diag hR = {np.diag(hR)}")
    else:
        Binv = np.array([[np.trace(np.linalg.inv(Gv) @ Ma.T @ Gv @ Mb) for Mb in Ms] for Ma in Ms])
        ine6 = inertia(Binv)
        check("E6 invariant isotropy form on so(1,3) is indefinite, inertia (3,3)",
              ine6[:2] == (3, 3), f"inertia (+,-,0) = {ine6}")

        # E7: rotations act on V- as the diagonal su(2)
        w, U = np.linalg.eigh(Gv)             # eigen-split relative to the tr-orthonormal basis
        Vm = U[:, w < 0]                      # 4 negative directions (observer split)
        Vp = U[:, w > 0]
        # G-orthonormal basis of V-: columns scaled so that G restricted = -1
        Vm_on = Vm / np.sqrt(-np.diag(Vm.T @ Gv @ Vm))
        rot = [a for a in iso_basis if np.allclose(a, -a.T)]   # the three rotations (spatial)
        diag_ok = len(rot) == 3
        Xps, Xms = [], []
        for a in rot:
            Ma = rep_matrix(a)
            # rotations preserve V+ and V-
            leak = np.max(abs(Vp.T @ Gv @ Ma @ Vm))
            X = -(Vm_on.T @ Gv @ Ma @ Vm_on)      # matrix of Ma on V- in the -G-orthonormal basis
            X = 0.5 * (X - X.T)
            star = np.zeros((4, 4))
            for (i, j, k, l) in itertools.permutations(range(4)):
                sgn = np.linalg.det(np.eye(4)[[i, j, k, l]])
                star[i, j] += 0.5 * sgn * X[k, l]
            Xp, Xm = 0.5 * (X + star), 0.5 * (X - star)
            Xps.append(Xp.ravel()); Xms.append(Xm.ravel())
            diag_ok &= leak < 1e-10 and abs(np.linalg.norm(Xp) - np.linalg.norm(Xm)) < 1e-10
        rkp = np.linalg.matrix_rank(np.array(Xps), tol=1e-10)
        rkm = np.linalg.matrix_rank(np.array(Xms), tol=1e-10)
        check("E7 rotations preserve V-; their image projects isomorphically onto BOTH su(2) factors"
              " (diagonal su(2))", diag_ok and rkp == 3 and rkm == 3,
              f"rank of su(2)_L parts {rkp}, of su(2)_R parts {rkm}")
    results[label] = dict(II2=II2, H2=H2, C=C, RY=RY)

# ---------------------------------------------------------------------------
print("\n" + "-" * 78)
print("E8  the sigma_2 structure of the Gauss block, and Reading A's kappa term")
print("-" * 78)
rng = np.random.default_rng(20260926)
# (a) extrinsic block = sum eps_alpha 2 sigma_2(A_alpha), Lorentzian tangent metric, (6,4) normals
g = np.diag([-1.0, 1, 1, 1]); gi = np.linalg.inv(g)
eps = np.array([1] * 6 + [-1] * 4, dtype=float)
IIr = rng.normal(size=(10, 4, 4)); IIr = IIr + IIr.transpose(0, 2, 1)
Hr = np.einsum('ab,mab->m', gi, IIr)
lhs = np.sum(eps * Hr ** 2) - np.einsum('m,ac,bd,mab,mcd->', eps, gi, gi, IIr, IIr)
Aop = np.einsum('ac,mcb->mab', gi, IIr)
rhs = sum(eps[m] * (np.trace(Aop[m]) ** 2 - np.trace(Aop[m] @ Aop[m])) for m in range(10))
check("E8a |H|^2 - |II|^2 = sum_a eps_a [(tr A_a)^2 - tr A_a^2]", abs(lhs - rhs) < 1e-9,
      f"{lhs:.6f} vs {rhs:.6f}")
# (b) Cauchy-Binet for the Majorana precursor
Hm = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)); Hm = Hm + Hm.T
GH = Hm @ Hm.conj().T
t = np.trace(GH).real; q = np.trace(GH @ GH).real
s = np.linalg.eigvalsh(GH)
sig2 = sum(s[i] * s[j] for i in range(8) for j in range(i + 1, 8))
minors = sum(abs(np.linalg.det(Hm[np.ix_([i, j], [k, l])])) ** 2
             for i in range(8) for j in range(i + 1, 8) for k in range(8) for l in range(k + 1, 8))
check("E8b t^2 - q = 2 sigma_2(HH^dag) = 2 sum |2x2 minors of H|^2",
      abs((t * t - q) - 2 * sig2) < 1e-6 * t * t and abs(sig2 - minors) < 1e-6 * t * t,
      f"t^2-q = {t*t-q:.4f}, 2 sigma_2 = {2*sig2:.4f}, 2 sum|minors|^2 = {2*minors:.4f}")
# (c) rank-one preference of 2 c4 q + kG (t^2 - q) at fixed t
c4 = 1.0
ok = True
for kG, expect_rank1 in ((0.5, False), (1.9, False), (2.1, True), (5.0, True)):
    r1 = kG * 1.0 + (2 * c4 - kG) * 1.0           # t = 1, rank one: q = 1
    worst = np.inf
    for _ in range(2000):
        sp = rng.random(8) ** rng.uniform(0.2, 6); sp /= sp.sum()
        if sp.max() > 1 - 1e-9:
            continue
        worst = min(worst, kG * 1.0 + (2 * c4 - kG) * np.sum(sp ** 2))
    ok &= ((r1 < worst) == expect_rank1)
    print(f"    kG/(2c4) = {kG/2:.2f}: V(rank one) = {r1:.4f}, min over 2000 spreads = {worst:.4f}"
          f"  -> rank one {'preferred' if r1 < worst else 'NOT preferred'}")
check("E8c rank one is the fixed-t minimum iff kG > 2 c4", ok)

# ---------------------------------------------------------------------------
print("\n" + "=" * 78)
print("SUMMARY")
print("=" * 78)
for label, r in results.items():
    C = r['C']
    print(f"  {label}:")
    print(f"     |II|^2 = {r['II2']:.4f}, |H|^2 = {r['H2']:.4f}; R_Y^tan = {C['HH']:.4f} (= |II|^2 - |H|^2),"
          f" 2 Ric_mixed = {2*C['HV']:.4f}, R_F = {C['VV']:.4f}, R_Y = {r['RY']:.4f}")
print(f"\n  {PASS} PASS, {FAIL} FAIL")
