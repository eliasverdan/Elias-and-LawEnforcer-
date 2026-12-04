"""RR3 form (a): the carrier (10,1,1) (x) R^3, in two realisations over S^3 = SO(4)/SO(3) (as O14's M1, M2):
  a1  G = SO(29) on 1 (x) R^20 + 3 (x) R^3     (R^20 = C^10 = Sym^2 C^4 realified)
  a2  G = SU(19) on 1 (x) C^10 + 3 (x) C^3
O14's frozen labels and rules, unchanged (PROTOCOL_RR3.txt s.3, s.7). Uses the copied o14_common.py.
Run: python -E rr3_form_a.py > rr3_form_a_runN_output.txt"""
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from o14_common import (FROZEN_HASH, E, Coset, Model, centraliser, comm, coords, isotypic_multiplicity, kernel_dim,
                        orthonormalise, realvec, so_basis, su_basis, unbroken_dim, weights)
from o14_big import fit, star, vmin_scale

T0 = time.time()
FAILS = []
RES = {'frozen_prefix_sha256': FROZEN_HASH, 'python': sys.executable}
rng = np.random.default_rng(20261112)


def out(s=''):
    print(s, flush=True)


def check(name, ok, detail=''):
    out(f'  [{"PASS" if ok else "FAIL"}] {name} {detail}')
    if not ok:
        FAILS.append(name)
    return ok


out(f'RR3 form (a) -- O14 frozen prefix sha256 {FROZEN_HASH}')
out(f'interpreter {sys.executable}; numpy {np.__version__}')

# ---------------------------------------------------------------- S^3 coset, as in o14_csdr / o14_big
s3 = Coset([E(4, i, j) for i in range(3) for j in range(i + 1, 3)], [E(4, a, 3) for a in range(3)], ['3'] * 3)
r, m = s3.r, s3.m
C3 = s3.casimir_on_m()
lam3 = float(np.linalg.eigvalsh((C3 + C3.T) / 2)[0])
check('S3 = SO(4)/SO(3) symmetric; Casimir of r on T = -2', s3.symmetric_defect < 1e-12 and abs(lam3 + 2) < 1e-12,
      f'(max|f_ab^c| {s3.symmetric_defect:.1e}, Casimir {lam3:.6f})')
piA = [(X + star(X)) / 2 for X in r]
cA = np.array([coords((P + star(P)) / 2, piA)[0] for P in m])
cB = np.array([coords((P - star(P)) / 2, [(X - star(X)) / 2 for X in r])[0] for P in m])
check('so(4) = su(2)+su(2): c_B = -c_A', np.allclose(cB, -cA, atol=1e-12))
ell = [X[:3, :3] for X in r]
Ta = [sum(cA[a, I] * ell[I] for I in range(3)) for a in range(3)]

# ---------------------------------------------------------------- Sym^2 C^4 = C^10 and Pati-Salam on it
SYM = []
for i in range(4):
    for j in range(i, 4):
        S = np.zeros((4, 4), complex)
        if i == j:
            S[i, i] = 1.0
        else:
            S[i, j] = S[j, i] = 1 / np.sqrt(2)
        SYM.append(S)


def c_of(S):
    """coordinates in C^10 of a symmetric 4x4 matrix, normalised to unit Frobenius norm."""
    c = np.array([np.vdot(B, S) for B in SYM])
    return c / np.linalg.norm(c)


def D10(X):
    """su(4) generator X on Sym^2 C^4: S -> X S + S X^T, as a 10x10 matrix."""
    return np.array([[np.vdot(SYM[q], X @ SYM[p] + SYM[p] @ X.T) for p in range(10)] for q in range(10)])


def realify(X):
    return np.block([[X.real, -X.imag], [X.imag, X.real]])


def rv(c):
    return np.concatenate([c.real, c.imag])


su4 = su_basis(4)
D4 = [D10(X) for X in su4]
check('SU(4) on Sym^2 C^4: anti-Hermitian, closes', all(np.allclose(D.conj().T, -D) for D in D4)
      and np.allclose(comm(D4[3], D4[7]), D10(comm(su4[3], su4[7]))))
e4 = np.eye(4)
cD = c_of(np.outer(e4[3], e4[3]))
cT = c_of(np.outer(e4[2], e4[2]) + np.outer(e4[3], e4[3]))
cS = c_of(np.eye(4))
c33 = c_of(np.outer(e4[2], e4[2]))
z_iso = np.array([1, 1j, 0]) / np.sqrt(2)
z_real = np.array([0, 0, 1], complex)
COMP = {'D5 = e4e4^T x z_iso': (cD, z_iso), 'S-invertible decuplet = e4e4^T x z_real': (cD, z_real),
        'rank-two colour T = (e3e3^T+e4e4^T) x z_iso': (cT, z_iso), 'spread = 1_4 x z_real': (cS, z_real)}
L3 = [E(3, 1, 2), E(3, 2, 0), E(3, 0, 1)]


def unitary_to(a, b):
    """a unitary U with U a = b (a, b unit vectors)."""
    def frame(x):
        Mx = np.column_stack([x] + [np.eye(len(x), dtype=complex)[:, i] for i in range(len(x))])
        q, rr_ = np.linalg.qr(Mx)
        q = q * (rr_[0, 0] / abs(rr_[0, 0]))  # first column = x exactly
        return q[:, :len(x)]
    return frame(b) @ frame(a).conj().T


def casimir_table(model, gens_a, gens_b, label):
    """joint (Casimir_a, Casimir_b) content of the scalar space under two commuting algebras acting by Ad."""
    K = model.K
    A = np.array([np.concatenate([realvec(np.asarray(x, complex)) for x in ph]) for ph in model.Phi]).T

    def ad(gen):
        cols = []
        for k in range(K):
            y = np.concatenate([realvec(np.asarray(comm(gen, x), complex)) for x in model.Phi[k]])
            c, *_ = np.linalg.lstsq(A, y, rcond=None)
            cols.append(c)
        return np.array(cols).T
    Ca = sum(ad(g) @ ad(g) for g in gens_a)
    Cb = sum(ad(g) @ ad(g) for g in gens_b)
    w, v = np.linalg.eigh((Ca + Ca.T) / 2 + np.sqrt(2) * (Cb + Cb.T) / 2)
    tab = {}
    for i in range(K):
        key = (round(float(v[:, i] @ Ca @ v[:, i]), 4), round(float(v[:, i] @ Cb @ v[:, i]), 4))
        tab[key] = tab.get(key, 0) + 1
    out(f'  {label}: (Casimir SU(4), Casimir SU(2)_R) -> number of real scalars: {dict(sorted(tab.items()))}')
    return tab


def minimise_fixed_direction(model, pB, free_idx, nstart=6):
    """min over scale s and the scalars in free_idx of V(s pB + y), pB a fixed carrier direction."""
    best = None
    nf = len(free_idx)

    def f(x):
        p = x[0] * pB
        p[free_idx] += x[1:]
        return model.V(p)

    def g(x):
        p = x[0] * pB
        p[free_idx] += x[1:]
        gr = model.grad(p)
        return np.concatenate([[gr @ pB], gr[free_idx]])
    for t in range(nstart):
        x0 = np.concatenate([[1.0 + 0.3 * rng.standard_normal()], 0.7 * rng.standard_normal(nf)])
        x0[0] = max(x0[0], 0.5)
        # run 2: the scale is bounded away from zero (s >= 0.3); in run 1 the minimiser went to B = 0 (class k = 0)
        rr_ = minimize(f, x0, jac=g, method='L-BFGS-B', bounds=[(0.3, 5.0)] + [(None, None)] * nf,
                       options={'gtol': 1e-11, 'ftol': 1e-16, 'maxiter': 20000})
        if best is None or rr_.fun < best[0]:
            best = (float(rr_.fun), float(rr_.x[0]))
    return best


# ================================================================ a1: SO(29)
out('a1 SO(29) on 1 x R^20 + 3 x R^3 (S3 only); R^20 = C^10 = (10,1,1), R^3 = (1,1,3)')
n1 = 29
rho1 = []
for l_ in ell:
    Z = np.zeros((n1, n1)); Z[20:, 20:] = np.kron(l_, np.eye(3)); rho1.append(Z)


def phiB1(Bm):
    ph = []
    for a in range(3):
        Z = np.zeros((n1, n1))
        blk = -Bm @ np.kron(np.eye(3)[a][None, :], np.eye(3))
        Z[:20, 20:] = blk
        Z[20:, :20] = -blk.T
        ph.append(Z)
    return ph


def phiY1(Y):
    ph = []
    for a in range(3):
        Z = np.zeros((n1, n1)); Z[20:, 20:] = np.kron(Ta[a], Y); ph.append(Z)
    return ph


Bb1 = []
for s in range(20):
    for j in range(3):
        Bm = np.zeros((20, 3)); Bm[s, j] = 1.0
        Bb1.append(phiB1(Bm))
Yb1 = []
for i in range(3):
    for j in range(i, 3):
        Y = np.zeros((3, 3)); Y[i, j] = Y[j, i] = 1.0 if i == j else 1 / np.sqrt(2)
        Yb1.append(phiY1(Y))
Phi1 = Bb1 + Yb1
A1 = Model(s3, rho1, Phi1, weights(s3.blocks))
check('a1 equivariance (the constraint)', A1.equivariance_defect() < 1e-12, f'(defect {A1.equivariance_defect():.1e})')
g29 = orthonormalise(so_basis(n1))
mult1, _ = isotypic_multiplicity(g29, rho1, lam3, 3)
h1 = centraliser(so_basis(n1), rho1)
check('a1 dim X = 66 = 60 (carrier B) + 6 (Y), dim H = 193 (so(20)+so(3))', abs(mult1 - 66) < 1e-9 and len(h1) == 193,
      f'(X {mult1}, H {len(h1)})')
ps1 = []
for D in D4:
    Z = np.zeros((n1, n1)); Z[:20, :20] = realify(D); ps1.append(Z)
su2R1 = []
for L in L3:
    Z = np.zeros((n1, n1)); Z[20:, 20:] = np.kron(np.eye(3), L); su2R1.append(Z)
J20 = realify(1j * np.eye(10))
Jfull = np.zeros((n1, n1)); Jfull[:20, :20] = J20
check('a1 Pati-Salam (su(4) + su(2)_R, 18 generators) lies in H; so does u(10) (J central in it)',
      all(np.allclose(comm(X, R_), 0) for X in ps1 + su2R1 + [Jfull] for R_ in rho1)
      and all(np.allclose(X.T, -X) for X in ps1 + su2R1) and all(np.allclose(comm(X, Jfull), 0) for X in ps1))
tab1 = casimir_table(A1, ps1, su2R1, 'a1 scalar content')
cas10 = [k for k, v in tab1.items() if v == 60]
n113 = sum(v for k, v in tab1.items() if abs(k[0]) < 1e-6 and abs(k[1] + 2) < 1e-6)
check('a1 carrier = one block of 60 real scalars with SU(2)_R spin 1 (the (10,1,3)); no (1,1,3) scalar',
      len(cas10) == 1 and abs(cas10[0][1] + 2) < 1e-6 and n113 == 0, f'(carrier Casimirs {cas10}, (1,1,3) count {n113})')
cub1 = A1.cubic_coefficient(rng, 200)
check('a1 no cubic term at phi = 0 (NO-EXCHANGE as frozen)', cub1 < 1e-9, f'(max ratio {cub1:.1e})')
check('a1 V(0) > 0', A1.V(np.zeros(A1.K)) > 0, f'(V(0) = {A1.V(np.zeros(A1.K)):.4f})')


def vacuum1(us, ws_pair, ws_plus, ws_minus):
    phi = [np.zeros((n1, n1)) for _ in range(3)]
    for u, w in zip(us, ws_pair):
        Q = np.zeros((n1, 4))
        for b in range(3):
            Q[20:, b] = np.kron(np.eye(3)[b], w)
        Q[:20, 3] = u
        for a in range(3):
            phi[a] += Q @ m[a] @ Q.T
    for w in ws_plus:
        for a in range(3):
            phi[a][20:, 20:] += np.kron(Ta[a], np.outer(w, w))
    for w in ws_minus:
        for a in range(3):
            phi[a][20:, 20:] -= np.kron(Ta[a], np.outer(w, w))
    return phi


def oframe(d):
    return np.linalg.qr(rng.standard_normal((d, d)))[0]


vac1 = {}
for k in range(4):
    for nplus in range(0, 4 - k):
        U20, U3 = oframe(20), oframe(3)
        phi = vacuum1([U20[:, i] for i in range(k)], [U3[:, i] for i in range(k)],
                      [U3[:, i] for i in range(k, k + nplus)], [U3[:, i] for i in range(k + nplus, 3)])
        p, res = fit(Phi1, phi)
        vac1[(k, nplus, 3 - k - nplus)] = (A1.V(p), res, unbroken_dim(h1, A1.phi(p)))
        out(f'  class k = {k} pairings, unpaired (+,-) = ({nplus},{3 - k - nplus}): V = {vac1[(k, nplus, 3 - k - nplus)][0]:.1e}, '
            f'fit residual {res:.1e}, unbroken dim {vac1[(k, nplus, 3 - k - nplus)][2]}')
check('a1 DEGENERATE: every class is a V = 0 vacuum, with different unbroken groups',
      all(v[0] < 1e-20 and v[1] < 1e-10 for v in vac1.values()) and len({v[2] for v in vac1.values()}) > 1)

cls1 = {}
for t in range(30):
    x, v, g = A1.minimise(rng.standard_normal(A1.K) * 0.5)
    sv = np.linalg.svd(x[:60].reshape(20, 3), compute_uv=False)
    key = (round(v, 9), int(np.sum(sv > 0.5)), unbroken_dim(h1, A1.phi(x)))
    cls1[key] = cls1.get(key, 0) + 1
out(f'  multistart, 30 starts (V, rank B, unbroken dim): count = {dict(sorted(cls1.items()))}')
check('a1 every multistart minimum has V = 0', all(k_[0] < 1e-9 for k_ in cls1))

# D5 and competitors
out('  a1: D5 and competitors on the carrier (c x z -> the real map e_k -> z_k c)')


def B_of(c, z):
    return np.column_stack([rv(z[k] * c) for k in range(3)])


def pB1(Bm):
    return np.concatenate([Bm.ravel(), np.zeros(6)])


free1 = np.arange(60, 66)
comp1 = {}
for name, (c, z) in COMP.items():
    Bm = B_of(c, z)
    Bm = Bm / np.linalg.norm(Bm)
    sl = vmin_scale(lambda s_: A1.V(s_ * pB1(Bm)))
    fr = minimise_fixed_direction(A1, pB1(Bm), free1)
    sv = np.round(np.linalg.svd(Bm, compute_uv=False), 4).tolist()
    comp1[name] = {'slice_Vmin': sl[0], 'free_Vmin': fr[0], 'free_scale': fr[1], 'svals': sv}
    out(f'    {name}: singular values of B {sv}; V_min over scale, Y = 0: {sl[0]:.6f}; V_min over scale >= 0.3 and Y: {fr[0]:.2e} (scale {fr[1]:.4f})')
check('a1 D5 direction completes to a V = 0 vacuum at a nonzero scale', comp1['D5 = e4e4^T x z_iso']['free_Vmin'] < 1e-12
      and comp1['D5 = e4e4^T x z_iso']['free_scale'] > 0.31)
ncomp0 = [k for k, v in comp1.items() if v['free_Vmin'] < 1e-12]
out(f'  a1: directions that complete to V = 0: {ncomp0}')

# explicit D5 vacuum and the orbit tests
e3v = np.eye(3)
phiD = vacuum1([rv(cD), rv(1j * cD)], [e3v[0], e3v[1]], [e3v[2]], [])
pD, resD = fit(Phi1, phiD)
BD = pD[:60].reshape(20, 3)
check('a1 D5 vacuum: B = c e1^T + Jc e2^T is sqrt2 x Re-map of e4e4^T x z_iso, V = 0',
      A1.V(pD) < 1e-20 and resD < 1e-10 and np.allclose(np.abs(BD), np.abs(np.sqrt(2) * B_of(cD, z_iso)), atol=1e-12)
      and (np.allclose(BD, np.sqrt(2) * B_of(cD, z_iso)) or np.allclose(BD, -np.sqrt(2) * B_of(cD, z_iso))
           or np.linalg.matrix_rank(np.column_stack([BD.ravel(), B_of(cD, z_iso).ravel(), B_of(cD, np.conj(z_iso)).ravel()]), tol=1e-9) == 2),
      f'(V {A1.V(pD):.1e})')
psall1 = ps1 + su2R1
stabD = unbroken_dim(psall1, A1.phi(pD))
KD = unbroken_dim(h1, A1.phi(pD))
kerD = kernel_dim(A1.jacobian(pD))
check('a1 A3 at the D5 vacuum: Hessian kernel = dim H - dim K', kerD == len(h1) - KD, f'(kernel {kerD}, H {len(h1)}, K {KD})')
out(f'  a1 Pati-Salam stabiliser dimension at the D5 vacuum (in su(4)+su(2)_R, 18): {stabD}')

# (i) U(10) alone: c_D -> c_T
U10 = unitary_to(cD, cT)
g_i = np.eye(n1); g_i[:20, :20] = realify(U10)
phi_i = [g_i @ x @ g_i.T for x in A1.phi(pD)]
p_i, res_i = fit(Phi1, phi_i)
phiT = vacuum1([rv(cT), rv(1j * cT)], [e3v[0], e3v[1]], [e3v[2]], [])
stab_i = unbroken_dim(psall1, phi_i)
check('a1 BLIND (i): an element of U(10) in H carries the D5 vacuum to the T-type vacuum (V = 0), another PS orbit',
      np.allclose(g_i @ g_i.T, np.eye(n1)) and all(np.allclose(comm(g_i, R_), 0) for R_ in rho1)
      and np.allclose(comm(g_i[:20, :20], J20), 0) and res_i < 1e-10 and A1.V(p_i) < 1e-20
      and max(np.max(np.abs(x - y)) for x, y in zip(phi_i, phiT)) < 1e-10 and stab_i != stabD,
      f'(V {A1.V(p_i):.1e}; PS stabiliser {stab_i} against {stabD} at D5)')
# (ii) O(20): Jc_D -> c33 (a real unit vector orthogonal to c_D and Jc_D)
a_, b_ = rv(1j * cD), rv(c33)
Rm = np.eye(20) + (np.outer(b_, a_) - np.outer(a_, b_)) - (np.outer(a_, a_) + np.outer(b_, b_))
g_ii = np.eye(n1); g_ii[:20, :20] = Rm
phi_ii = [g_ii @ x @ g_ii.T for x in A1.phi(pD)]
p_ii, res_ii = fit(Phi1, phi_ii)
stab_ii = unbroken_dim(psall1, phi_ii)
Bii = p_ii[:60].reshape(20, 3)
check('a1 BLIND (ii): a rotation in SO(20) in H carries the D5 vacuum to B = e4e4^T e1^T + e3e3^T e2^T (V = 0), another PS orbit',
      abs(a_ @ b_) < 1e-14 and np.allclose(Rm @ Rm.T, np.eye(20)) and abs(np.linalg.det(Rm) - 1) < 1e-12
      and res_ii < 1e-10 and A1.V(p_ii) < 1e-20 and stab_ii != stabD
      and np.allclose(np.abs(Bii), np.abs(np.column_stack([rv(cD), rv(c33), np.zeros(20)])), atol=1e-12),
      f'(V {A1.V(p_ii):.1e}; PS stabiliser {stab_ii} against {stabD} at D5)')

# N's Z2: order-2 twists commuting with Pati-Salam
out('  a1 on N: twists rho(z~) = diag(s1 on R^20, s2 on 3 x R^3), the even rule')
for s1, s2, name in [(1, 1, 'trivial'), (-1, -1, 'equal signs'), (-1, 1, "the family's z_PS: -1 on (10,1,1), +1 on R^3"), (1, -1, 'opposite')]:
    tau = np.diag(np.concatenate([s1 * np.ones(20), s2 * np.ones(9)]))
    evenB = sum(1 for ph in Bb1 if np.allclose(tau @ ph[0] @ tau.T, ph[0]))
    evenY = sum(1 for ph in Yb1 if np.allclose(tau @ ph[0] @ tau.T, ph[0]))
    out(f'    twist ({s1:+d},{s2:+d}) [{name}]: even carrier scalars {evenB} of 60, even Y scalars {evenY} of 6')
    RES.setdefault('a1_Z2', {})[f'{s1},{s2}'] = [evenB, evenY]
check("a1 on N: the family's twist removes the carrier (NO-CARRIER); equal signs keep everything (repeat)",
      RES['a1_Z2']['-1,1'] == [0, 6] and RES['a1_Z2']['1,1'] == [60, 6] and RES['a1_Z2']['-1,-1'] == [60, 6])
MY = Model(s3, rho1, Yb1, weights(s3.blocks))
clY = set()
for t in range(30):
    x, v, g = MY.minimise(rng.standard_normal(6) * 0.7)
    Y = sum(c * (np.eye(3)[i][:, None] * np.eye(3)[j][None, :] + np.eye(3)[j][:, None] * np.eye(3)[i][None, :]) * (0.5 if i == j else 1 / np.sqrt(2))
            for c, (i, j) in zip(x, [(i, j) for i in range(3) for j in range(i, 3)]))
    clY.add((round(v, 9), tuple(np.round(np.linalg.eigvalsh(Y), 5))))
out(f"    with the family's twist (Y only), 30 starts (V, eigenvalues of Y): {sorted(clY)}")
RES['a1'] = {'dimX': mult1, 'dimH': len(h1), 'cubic': cub1, 'classes_constructed': {str(k): list(map(float, v)) for k, v in vac1.items()},
             'multistart': {str(k): v for k, v in cls1.items()}, 'competitors': comp1, 'PS_stab_D5': stabD, 'PS_stab_T': stab_i,
             'PS_stab_ii': stab_ii, 'K_D5': KD, 'kernel_D5': kerD, 'content': {str(k): v for k, v in tab1.items()}}
out(f'  a1 done ({time.time() - T0:.0f} s)')

# ================================================================ a2: SU(19)
out('a2 SU(19) on 1 x C^10 + 3 x C^3 (S3 only); C^10 = (10,1,1), C^3 = (1,1,3) complexified')
n2_ = 19


def blk(ss, st, tt):
    Z = np.zeros((n2_, n2_), complex)
    Z[:10, :10], Z[:10, 10:], Z[10:, 10:] = ss, st, tt
    Z[10:, :10] = -st.conj().T
    return Z


z10, z109, z9 = np.zeros((10, 10)), np.zeros((10, 9)), np.zeros((9, 9))
rho2 = [blk(z10, z109, np.kron(l_, np.eye(3))) for l_ in ell]
Bb2, Yb2 = [], []
for s in range(10):
    for j in range(3):
        for c in (1.0, 1j):
            Bm = np.zeros((10, 3), complex); Bm[s, j] = c
            Bb2.append([blk(z10, -Bm @ np.kron(np.eye(3)[a][None, :], np.eye(3)), z9) for a in range(3)])
for i in range(3):
    for j in range(i, 3):
        for c in ((1.0,) if i == j else (1 / np.sqrt(2), 1j / np.sqrt(2))):
            Y = np.zeros((3, 3), complex); Y[i, j] = c; Y[j, i] = np.conj(c)
            Yb2.append([blk(z10, z109, np.kron(Ta[a], Y)) for a in range(3)])
Phi2 = Bb2 + Yb2
A2 = Model(s3, rho2, Phi2, weights(s3.blocks))
check('a2 equivariance (the constraint)', A2.equivariance_defect() < 1e-12, f'(defect {A2.equivariance_defect():.1e})')
g19 = su_basis(n2_)
mult2, _ = isotypic_multiplicity(g19, rho2, lam3, 3)
h2 = centraliser(g19, rho2)
check('a2 dim X = 69 = 60 (carrier B) + 9 (Y), dim H = 108 (s(u(10)+u(3)))', abs(mult2 - 69) < 1e-9 and len(h2) == 108,
      f'(X {mult2}, H {len(h2)})')
ps2 = [blk(D, z109, z9) for D in D4]
su2R2 = [blk(z10, z109, np.kron(np.eye(3), L)) for L in L3]
check('a2 Pati-Salam (su(4) + su(2)_R) lies in H', all(np.allclose(comm(X, R_), 0) for X in ps2 + su2R2 for R_ in rho2))
tab2 = casimir_table(A2, ps2, su2R2, 'a2 scalar content')
n113_2 = sum(v for k, v in tab2.items() if abs(k[0]) < 1e-6 and abs(k[1] + 2) < 1e-6)
check('a2 a (1,1,3) scalar is present (3 real scalars, in Y)', n113_2 == 3, f'((1,1,3) count {n113_2})')
cub2 = A2.cubic_coefficient(rng, 200)
check('a2 no cubic term at phi = 0 (NO-EXCHANGE as frozen)', cub2 < 1e-9, f'(max ratio {cub2:.1e})')


def vacuum2(us, ws_pair, ws_plus, ws_minus):
    phi = [np.zeros((n2_, n2_), complex) for _ in range(3)]
    for u, w in zip(us, ws_pair):
        Q = np.zeros((n2_, 4), complex)
        for b in range(3):
            Q[10:, b] = np.kron(np.eye(3)[b], w)
        Q[:10, 3] = u
        for a in range(3):
            phi[a] += Q @ m[a] @ Q.conj().T
    for w in ws_plus:
        for a in range(3):
            phi[a][10:, 10:] += np.kron(Ta[a], np.outer(w, w.conj()))
    for w in ws_minus:
        for a in range(3):
            phi[a][10:, 10:] -= np.kron(Ta[a], np.outer(w, w.conj()))
    return phi


def uframe(d):
    return np.linalg.qr(rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)))[0]


vac2 = {}
for k in range(4):
    for nplus in range(0, 4 - k):
        U10_, U3_ = uframe(10), uframe(3)
        phi = vacuum2([U10_[:, i] for i in range(k)], [U3_[:, i] for i in range(k)],
                      [U3_[:, i] for i in range(k, k + nplus)], [U3_[:, i] for i in range(k + nplus, 3)])
        p, res = fit(Phi2, phi)
        vac2[(k, nplus, 3 - k - nplus)] = (A2.V(p), res, unbroken_dim(h2, A2.phi(p)))
        out(f'  class k = {k} pairings, unpaired (+,-) = ({nplus},{3 - k - nplus}): V = {vac2[(k, nplus, 3 - k - nplus)][0]:.1e}, '
            f'fit residual {res:.1e}, unbroken dim {vac2[(k, nplus, 3 - k - nplus)][2]}')
check('a2 DEGENERATE: every class is a V = 0 vacuum, with different unbroken groups',
      all(v[0] < 1e-20 and v[1] < 1e-10 for v in vac2.values()) and len({v[2] for v in vac2.values()}) > 1)
cls2 = {}
for t in range(30):
    x, v, g = A2.minimise(rng.standard_normal(A2.K) * 0.5)
    Bm = x[:60].reshape(10, 3, 2)
    sv = np.linalg.svd(Bm[..., 0] + 1j * Bm[..., 1], compute_uv=False)
    key = (round(v, 9), int(np.sum(sv > 0.5)), unbroken_dim(h2, A2.phi(x)))
    cls2[key] = cls2.get(key, 0) + 1
out(f'  multistart, 30 starts (V, rank B, unbroken dim): count = {dict(sorted(cls2.items()))}')
check('a2 every multistart minimum has V = 0', all(k_[0] < 1e-9 for k_ in cls2))

out('  a2: D5 and competitors on the carrier (c x z -> B = c z^T, always rank one)')


def pB2(Bm):
    return np.concatenate([np.stack([Bm.real, Bm.imag], axis=-1).ravel(), np.zeros(9)])


free2 = np.arange(60, 69)
comp2 = {}
psall2 = ps2 + su2R2
for name, (c, z) in COMP.items():
    Bm = np.outer(c, z)
    sl = vmin_scale(lambda s_: A2.V(s_ * pB2(Bm)))
    fr = minimise_fixed_direction(A2, pB2(Bm), free2)
    others = [x for x in np.linalg.qr(np.column_stack([np.conj(z)] + [np.eye(3, dtype=complex)[:, i] for i in range(3)]))[0].T[1:3]]
    phi = vacuum2([c], [np.conj(z)], [others[0]], [others[1]])
    p, res = fit(Phi2, phi)
    Bfit = (p[:60].reshape(10, 3, 2)[..., 0] + 1j * p[:60].reshape(10, 3, 2)[..., 1])
    ali = abs(np.vdot(Bfit, Bm)) / (np.linalg.norm(Bfit) * np.linalg.norm(Bm))
    comp2[name] = {'slice_Vmin': sl[0], 'free_Vmin': fr[0], 'free_scale': fr[1], 'V_constructed': A2.V(p), 'alignment': ali,
                   'PS_stab': unbroken_dim(psall2, A2.phi(p)), 'K': unbroken_dim(h2, A2.phi(p))}
    out(f'    {name}: V_min over scale, Y = 0: {sl[0]:.6f}; V_min over scale >= 0.3 and Y: {fr[0]:.2e} (scale {fr[1]:.4f}); constructed k = 1 vacuum V = {A2.V(p):.1e} '
        f'(|<B, c z^T>| = {ali:.6f}, fit {res:.1e}); PS stabiliser {comp2[name]["PS_stab"]}, K {comp2[name]["K"]}')
check('a2 BLIND: D5 and the three competitors are rank-one V = 0 vacua (one H orbit: U(10) x U(3) moves (c, z)), '
      'with different Pati-Salam stabilisers',
      all(v['V_constructed'] < 1e-20 and abs(v['alignment'] - 1) < 1e-9 for v in comp2.values())
      and len({v['K'] for v in comp2.values()}) == 1 and len({v['PS_stab'] for v in comp2.values()}) > 1)
# explicit group element D5 -> S-invertible decuplet (U(3) on the triplet multiplicity) and D5 -> T (U(10))
zc = np.conj(z_iso)
oth = [x for x in np.linalg.qr(np.column_stack([zc] + [np.eye(3, dtype=complex)[:, i] for i in range(3)]))[0].T[1:3]]
phiD2 = vacuum2([cD], [zc], [oth[0]], [oth[1]])
U3x = unitary_to(zc, np.conj(z_real))
g2 = np.eye(n2_, dtype=complex); g2[10:, 10:] = np.kron(np.eye(3), U3x)
phiS = [g2 @ x @ g2.conj().T for x in phiD2]
pS, resS = fit(Phi2, phiS)
BS = pS[:60].reshape(10, 3, 2)[..., 0] + 1j * pS[:60].reshape(10, 3, 2)[..., 1]
g2b = np.eye(n2_, dtype=complex); g2b[:10, :10] = unitary_to(cD, cT)
phiT2 = [g2b @ x @ g2b.conj().T for x in phiD2]
pT2, resT2 = fit(Phi2, phiT2)
BT2 = pT2[:60].reshape(10, 3, 2)[..., 0] + 1j * pT2[:60].reshape(10, 3, 2)[..., 1]
al = lambda X, Y: abs(np.vdot(X, Y)) / (np.linalg.norm(X) * np.linalg.norm(Y))
check('a2 BLIND, explicit: U(3) in H carries the D5 vacuum to the S-invertible one, U(10) in H to the T one (V = 0)',
      all(np.allclose(comm(g, R_), 0) for g in (g2, g2b) for R_ in rho2) and resS < 1e-10 and resT2 < 1e-10
      and A2.V(pS) < 1e-20 and A2.V(pT2) < 1e-20 and abs(al(BS, np.outer(cD, z_real)) - 1) < 1e-9
      and abs(al(BT2, np.outer(cT, z_iso)) - 1) < 1e-9,
      f'(V {A2.V(pS):.1e}, {A2.V(pT2):.1e}; PS stabilisers {unbroken_dim(psall2, phiS)}, {unbroken_dim(psall2, phiT2)} against '
      f'{unbroken_dim(psall2, phiD2)} at D5)')
pD2, _ = fit(Phi2, phiD2)
KD2 = unbroken_dim(h2, phiD2)
kerD2 = kernel_dim(A2.jacobian(pD2))
check('a2 A3 at the D5 vacuum: Hessian kernel = dim H - dim K', kerD2 == len(h2) - KD2, f'(kernel {kerD2}, H {len(h2)}, K {KD2})')
out('  a2 on N: twists rho(z~) = diag(s1 on C^10, s2 on 3 x C^3), the even rule')
for s1, s2, name in [(1, 1, 'trivial'), (-1, -1, 'equal signs'), (-1, 1, "the family's z_PS"), (1, -1, 'opposite')]:
    tau = np.diag(np.concatenate([s1 * np.ones(10), s2 * np.ones(9)])).astype(complex)
    evenB = sum(1 for ph in Bb2 if np.allclose(tau @ ph[0] @ tau.conj().T, ph[0]))
    evenY = sum(1 for ph in Yb2 if np.allclose(tau @ ph[0] @ tau.conj().T, ph[0]))
    out(f'    twist ({s1:+d},{s2:+d}) [{name}]: even carrier scalars {evenB} of 60, even Y scalars {evenY} of 9')
    RES.setdefault('a2_Z2', {})[f'{s1},{s2}'] = [evenB, evenY]
check("a2 on N: the family's twist removes the carrier (NO-CARRIER); equal signs keep everything (repeat)",
      RES['a2_Z2']['-1,1'] == [0, 9] and RES['a2_Z2']['1,1'] == [60, 9] and RES['a2_Z2']['-1,-1'] == [60, 9])
RES['a2'] = {'dimX': mult2, 'dimH': len(h2), 'cubic': cub2, 'classes_constructed': {str(k): list(map(float, v)) for k, v in vac2.items()},
             'multistart': {str(k): v for k, v in cls2.items()}, 'competitors': comp2, 'K_D5': KD2, 'kernel_D5': kerD2,
             'content': {str(k): v for k, v in tab2.items()}}
RES['fails'] = list(FAILS)
json.dump(RES, open(os.path.join(HERE, 'rr3_form_a.json'), 'w'), indent=1, default=str)
out(f'form (a) done in {time.time() - T0:.1f} s; failures: {FAILS if FAILS else "none"}')
