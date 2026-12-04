"""RR3 form (b), part 1: CSDR over S^5/Z3 = U(3)/(U(2) x Z3), the non-symmetric presentation, with O14's embeddings
restricted from so(5) to u(2):
  b0 (control)  G = SO(7),  7 = 5 + 1 + 1          (O14's C0b)
  b1 (primary)  G = SO(13), 13 = 5 x R^2 + R^3     (O14's M3, the charge-half toy)
The constraint is solved in full (null space of the equivariance equations on Hom(m, g)); the curvature carries the
f_ab^c phi_c term; nothing symmetric-space-specific is assumed. O14's frozen labels and rules, unchanged.
Run: python -E rr3_form_b.py > rr3_form_b_runN_output.txt"""
import itertools
import json
import os
import sys
import time

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from o14_common import (FROZEN_HASH, E, Coset, Model, centraliser, comm, coords, kernel_dim, null_space, orthonormalise,
                        realvec, so_basis, unbroken_dim, weights)
from o14_big import fit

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


out(f'RR3 form (b), part 1 -- O14 frozen prefix sha256 {FROZEN_HASH}')
out(f'interpreter {sys.executable}; numpy {np.__version__}')

# ---------------------------------------------------------------- the coset u(3) = u(2) + m
e3 = np.eye(3, dtype=complex)
C_U2 = 1j * np.diag([1.0, 1.0, 0.0])                      # the centre of u(2)


def u3_coset(beta=0.0):
    r = [np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]], complex), np.array([[0, 1j, 0], [1j, 0, 0], [0, 0, 0]], complex),
         1j * np.diag([1.0, -1.0, 0.0]).astype(complex), C_U2.astype(complex)]
    m = []
    for v in (e3[0], 1j * e3[0], e3[1], 1j * e3[1]):
        m.append(np.outer(v, e3[2].conj()) - np.outer(e3[2], v.conj()))
    m.append(1j * np.outer(e3[2], e3[2]) + beta * C_U2)
    return Coset(r, m, ['5'] * 5)


def R6(X):
    """u(3) -> so(6): C^3 = R^6 in the order (Re z1, Im z1, Re z2, Im z2, Im z3, Re z3); the base point e3 is index 5."""
    full = np.block([[X.real, -X.imag], [X.imag, X.real]])
    perm = [0, 3, 1, 4, 5, 2]
    return full[np.ix_(perm, perm)]


cs = u3_coset(0.0)
s5 = Coset([E(6, i, j) for i in range(5) for j in range(i + 1, 5)], [E(6, a, 5) for a in range(5)], ['5'] * 5)
check('u(3) = u(2) + m is reductive ([u(2), m] in m, closure residual 0) and NOT symmetric (f_ab^c != 0)',
      cs.res < 1e-12 and cs.symmetric_defect > 0.1, f'(residual {cs.res:.1e}; max|f_ab^c| = {cs.symmetric_defect:.3f})')
frame = np.array([realvec(P @ e3[2]) for P in cs.m])
check('m -> T_o S^5 (X -> X e3) is an orthonormal frame of the round unit sphere', np.allclose(frame @ frame.T, np.eye(5)))
check('u(3) sits in so(6) with u(2) inside so(5): R6 is a homomorphism, R6(u(2)) fixes indices 4 and 5',
      np.allclose(R6(comm(cs.m[0], cs.m[3])), comm(R6(cs.m[0]), R6(cs.m[3])))
      and all(np.allclose(R6(X)[4:, :], 0) and np.allclose(R6(X).T, -R6(X)) for X in cs.r)
      and all(abs(np.linalg.norm(R6(P)[:5, 5]) - 1) < 1e-12 for P in cs.m))
out(f'  structure constants f_ab^c on m (nonzero entries): '
    f'{sorted({(a, b, c, round(float(cs.f_mm_m[a, b, c]), 4)) for a in range(5) for b in range(a + 1, 5) for c in range(5) if abs(cs.f_mm_m[a, b, c]) > 1e-12})}')


def solve_constraint(cos, rho, gbasis):
    """All R-equivariant linear maps m -> g: the null space of [rho_I, phi_a] - f_rm[I,a,b] phi_b = 0."""
    d, nm, nr = len(gbasis), len(cos.m), len(cos.r)
    G = np.array([realvec(np.asarray(b, complex)) for b in gbasis])
    ad = [np.array([G @ realvec(np.asarray(comm(R_, b), complex)) for b in gbasis]).T for R_ in rho]
    rows = []
    for I in range(nr):
        for a in range(nm):
            blk = np.zeros((d, nm * d))
            blk[:, a * d:(a + 1) * d] += ad[I]
            for b in range(nm):
                blk[:, b * d:(b + 1) * d] -= cos.f_rm[I, a, b] * np.eye(d)
            rows.append(blk)
    ns = null_space(np.vstack(rows))
    gb = np.array(gbasis)
    return [[np.tensordot(ns[a * d:(a + 1) * d, j], gb, axes=1) for a in range(nm)] for j in range(ns.shape[1])]


def ad_on_scalars(model, gen, group=False):
    """matrix of phi -> [gen, phi] (or gen phi gen^T if group) on the coefficient space of model.Phi."""
    A = np.array([np.concatenate([realvec(np.asarray(x, complex)) for x in ph]) for ph in model.Phi]).T
    cols, worst = [], 0.0
    for k in range(model.K):
        if group:
            y = np.concatenate([realvec(np.asarray(gen @ x @ gen.T, complex)) for x in model.Phi[k]])
        else:
            y = np.concatenate([realvec(np.asarray(comm(gen, x), complex)) for x in model.Phi[k]])
        c, *_ = np.linalg.lstsq(A, y, rcond=None)
        worst = max(worst, float(np.linalg.norm(A @ c - y)))
        cols.append(c)
    return np.array(cols).T, worst


def content(model, LR, XU, label):
    CR = sum(ad_on_scalars(model, g)[0] @ ad_on_scalars(model, g)[0] for g in LR)
    AX = ad_on_scalars(model, XU)[0]
    CX = AX @ AX
    w, v = np.linalg.eigh((CR + CR.T) / 2 + np.sqrt(2) * (CX + CX.T) / 2)
    tab = {}
    Q = np.zeros((model.K, model.K))
    for i in range(model.K):
        key = (round(float(v[:, i] @ CR @ v[:, i]), 4), round(float(v[:, i] @ CX @ v[:, i]), 4))
        tab[key] = tab.get(key, 0) + 1
        if abs(key[0] + 2) < 1e-6 and abs(key[1]) > 1e-6:
            Q += np.outer(v[:, i], v[:, i])
    out(f'  {label}: (Casimir SO(3)_R, -charge_X^2) -> number of real scalars: {dict(sorted(tab.items()))}')
    return tab, Q


def orbit_match(hbasis, phi0, phi1, nstart=6):
    """min over h = exp(sum t_i h_i) of |h phi0 h^T - phi1|; returns the residual."""
    hb = np.array(hbasis)
    best = np.inf

    def f(t):
        g = expm(np.tensordot(t, hb, axes=1))
        return sum(float(np.sum(np.abs(g @ a @ g.T - b) ** 2)) for a, b in zip(phi0, phi1))
    for s in range(nstart):
        r_ = minimize(f, rng.standard_normal(len(hbasis)) * (0.3 + s), method='BFGS', options={'gtol': 1e-11, 'maxiter': 3000})
        best = min(best, float(r_.fun))
        if best < 1e-16:
            break
    return np.sqrt(best)


# ================================================================ b0: SO(7), 7 = 5 + 1 + 1
out('b0 SO(7), 7 = 5 + 1 + 1 restricted to u(2) (control; O14 C0b in the non-symmetric presentation)')


def rho7_of(X):
    Z = np.zeros((7, 7)); Z[:5, :5] = R6(X)[:5, :5]; return Z


rho7 = [rho7_of(X) for X in cs.r]
g7 = orthonormalise(so_basis(7))
Phi7 = solve_constraint(cs, rho7, g7)
B0 = Model(cs, rho7, Phi7, weights(cs.blocks))
h7 = centraliser(so_basis(7), rho7)
check('b0 constraint solved: equivariance defect 0; dim X = 10; dim H = 4 (so(2) + so(3))',
      B0.equivariance_defect() < 1e-12 and B0.K == 10 and len(h7) == 4, f'(defect {B0.equivariance_defect():.1e}, X {B0.K}, H {len(h7)})')


def iota7(z):
    """the SO(6)-symmetric connection of C0b (phi_a = z_k E(7,a,5+k)) as a connection on u(3)/u(2)."""
    ph = []
    for P in cs.m:
        A = R6(P)
        Z = rho7_of(P) * 0.0
        Z[:5, :5] = A[:5, :5]
        for a in range(5):
            for k in range(2):
                Z += A[a, 5] * z[k] * E(7, a, 5 + k)
        ph.append(Z)
    return ph


dev7, res7 = 0.0, 0.0
for t in range(20):
    z = rng.standard_normal(2) * 1.3
    ph = iota7(z)
    res7 = max(res7, fit(Phi7, ph)[1])
    dev7 = max(dev7, abs(B0.V_phi(np.array(ph, complex)) - 20.0 * (z @ z - 1.0) ** 2))
check('b0 K1: on the SO(6)-symmetric subfamily V = 20 (|z|^2 - 1)^2, and the subfamily lies in the solved space',
      dev7 < 1e-10 and res7 < 1e-10, f'(max dev {dev7:.1e}, fit residual {res7:.1e})')
cub7 = B0.cubic_coefficient(rng, 200)
out(f'  b0 cubic coefficient at phi = 0 (max ratio over 200 directions): {cub7:.3f}; V(0) = {B0.V(np.zeros(B0.K)):.4f}')
cl7 = {}
for t in range(30):
    x, v, g = B0.minimise(rng.standard_normal(B0.K) * 0.7)
    key = (round(v, 9), unbroken_dim(h7, B0.phi(x)))
    cl7[key] = cl7.get(key, 0) + 1
out(f'  b0 multistart, 30 starts (V, unbroken dim): count = {dict(sorted(cl7.items()))}')
check('b0 every minimum has V = 0, one class', len(cl7) == 1 and list(cl7)[0][0] < 1e-9)
RES['b0'] = {'dimX': B0.K, 'dimH': len(h7), 'cubic': cub7, 'multistart': {str(k): v for k, v in cl7.items()}}

# ================================================================ b1: SO(13), 13 = 5 x R^2 + R^3
out('b1 SO(13) on 5 x R^2 + R^3 restricted to u(2) (O14 M3 in the non-symmetric presentation)')
n = 13


def rho13_of_J5(J5):
    Z = np.zeros((n, n)); Z[:5, :5] = J5; Z[5:10, 5:10] = J5; return Z


def rho13_of(X):
    return rho13_of_J5(R6(X)[:5, :5])


# O14's M3, rebuilt as in o14_csdr.py
rho13_M3 = [rho13_of_J5(J[:5, :5]) for J in s5.r]
Phi13 = [[E(n, 5 * j + a, 10 + kk) for a in range(5)] for kk in range(3) for j in range(2)]
M3 = Model(s5, rho13_M3, Phi13, weights(s5.blocks))
h13 = centraliser(so_basis(n), rho13_M3)
p_iso = np.array([1, 0, 0, 1, 0, 0], float)
check('M3 rebuilt (control): equivariance, dim H = 4, V(0) = 40, V(isotropic z) = 0, V_min(real z) = 20',
      M3.equivariance_defect() < 1e-12 and len(h13) == 4 and abs(M3.V(np.zeros(6)) - 40) < 1e-10 and M3.V(p_iso) < 1e-20
      and abs(M3.V(np.array([1, 0, 0, 0, 0, 0], float)) - 20) < 1e-10)

rho13 = [rho13_of(X) for X in cs.r]
g13 = orthonormalise(so_basis(n))
Phi = solve_constraint(cs, rho13, g13)
B1 = Model(cs, rho13, Phi, weights(cs.blocks))
hp = centraliser(so_basis(n), rho13)
check('b1 constraint solved: equivariance defect 0; dim X = 34 (M3 had 6); dim H = 14 (u(2) + so(5); M3 had 4)',
      B1.equivariance_defect() < 1e-12 and B1.K == 34 and len(hp) == 14,
      f'(defect {B1.equivariance_defect():.1e}, X {B1.K}, H {len(hp)})')
LR = [E(n, 11, 12), E(n, 12, 10), E(n, 10, 11)]
XU = sum(E(n, a, 5 + a) for a in range(5))
toy = LR + [XU]
check("toy Pati-Salam so(3)_R + u(1)_X is M3's H and lies in b1's H", all(coords(X, h13)[1] < 1e-12 for X in toy)
      and all(np.allclose(comm(X, R_), 0) for X in toy for R_ in rho13))
tab1, Qct = content(B1, LR, XU, 'b1 scalar content')
nct = sum(v for k, v in tab1.items() if abs(k[0] + 2) < 1e-6 and abs(k[1]) > 1e-6)
out(f'  b1 charged SO(3)_R triplets (the carrier type): {nct} real scalars (M3: 6)')


def iota13(p):
    """M3's connection (phi_a = sum p_k Phi13[k][a] on so(6)/so(5)) as a connection on u(3)/u(2)."""
    phM3 = M3.phi(p).real
    ph = []
    for P in cs.m:
        A = R6(P)
        Z = rho13_of_J5(A[:5, :5])
        for a in range(5):
            Z = Z + A[a, 5] * phM3[a]
        ph.append(Z)
    return ph


dev13, res13 = 0.0, 0.0
for t in range(20):
    p = rng.standard_normal(6)
    ph = iota13(p)
    res13 = max(res13, fit(Phi, ph)[1])
    dev13 = max(dev13, abs(B1.V_phi(np.array(ph, complex)) - M3.V(p)))
check("b1 K1: V_b1(iota(z)) = V_M3(z) on 20 random z, and M3's family lies in the solved space (affine, 6 of 34)",
      dev13 < 1e-10 and res13 < 1e-10, f'(max dev {dev13:.1e}, fit residual {res13:.1e})')
# K2: complement independence
csb = u3_coset(0.7)
Bb = Model(csb, rho13, Phi, weights(csb.blocks))
rc = rho13_of(C_U2)
devb = 0.0
for t in range(20):
    ph = np.array(B1.phi(rng.standard_normal(B1.K)))
    ph2 = ph.copy(); ph2[4] = ph2[4] + 0.7 * rc
    devb = max(devb, abs(B1.V_phi(ph) - Bb.V_phi(ph2)) / max(1.0, B1.V_phi(ph)))
check('b1 K2: V does not depend on the complement (beta = 0 against 0.7, same connection)', csb.res < 1e-12 and devb < 1e-12,
      f'(max relative dev {devb:.1e})')
cub1 = B1.cubic_coefficient(rng, 200)
check('b1 cubic term present at phi = 0 (the frozen NO-EXCHANGE label does not hold in this presentation)', cub1 > 1e-3,
      f'(max ratio {cub1:.3f}); V(0) = {B1.V(np.zeros(B1.K)):.4f}')

# the M3 vacuum inside b1
phv = np.array(iota13(p_iso), complex)
pv, resv = fit(Phi, phv)
Kv = unbroken_dim(hp, phv)
kerv = kernel_dim(B1.jacobian(pv))
stv = unbroken_dim(toy, phv)
check("b1 M3's isotropic vacuum is a V = 0 vacuum; A3: Hessian kernel = dim H - dim K (no flat modulus)",
      B1.V(pv) < 1e-20 and kerv == len(hp) - Kv, f'(V {B1.V(pv):.1e}; kernel {kerv}, H {len(hp)}, K {Kv}); toy-PS stabiliser {stv}')
check("b1 the M3 vacuum is charge-conserving (toy-PS stabiliser of dimension 1)", stv == 1)

# multistart, trivial twist
cl1 = {}
mins = []
for t in range(40):
    x, v, g = B1.minimise(rng.standard_normal(B1.K) * 0.7)
    ph = B1.phi(x)
    key = (round(v, 9), unbroken_dim(hp, ph), unbroken_dim(toy, ph))
    cl1[key] = cl1.get(key, 0) + 1
    mins.append((x, v))
out(f'  b1 multistart, 40 starts, untwisted (V, unbroken dim in H, toy-PS stabiliser dim): count = {dict(sorted(cl1.items()))}')
check('b1 untwisted: every minimum has V = 0 and the same unbroken dimension as the M3 vacuum',
      all(k[0] < 1e-9 and k[1] == Kv for k in cl1))
resid = [orbit_match(hp, phv.real, B1.phi(x).real) for x, v in mins[:12]]
check('b1 untwisted: ONE vacuum class - each of 12 multistart minima is exp(h) . (M3 vacuum) for some h in H',
      max(resid) < 1e-6, f'(max orbit-match residual {max(resid):.1e})')
# explicit element of H carrying the charge-conserving vacuum to a charge-breaking one
check('rotation generator E(4,12) (a fifth-direction singlet with an R^3 singlet) lies in b1 H and not in M3 H',
      all(np.allclose(comm(E(n, 4, 12), R_), 0) for R_ in rho13) and coords(E(n, 4, 12), h13)[1] > 0.5)
orb = {}
for th in (0.0, 0.3, np.pi / 4, np.pi / 2):
    g = expm(th * E(n, 4, 12))
    ph2 = np.array([g @ a @ g.T for a in phv])
    orb[round(th, 4)] = (B1.V_phi(ph2), unbroken_dim(toy, ph2), unbroken_dim(hp, ph2), fit(Phi, ph2)[1])
    out(f'    exp({th:.4f} E(4,12)) . (M3 vacuum): V = {orb[round(th, 4)][0]:.1e}, toy-PS stabiliser {orb[round(th, 4)][1]}, '
        f'unbroken in H {orb[round(th, 4)][2]}, fit residual {orb[round(th, 4)][3]:.1e}')
check('b1 untwisted BLIND (charge half): an element of H carries the charge-conserving M3 vacuum to V = 0 points with '
      'toy-PS stabiliser 0 (charge broken)',
      all(v[0] < 1e-20 and v[3] < 1e-10 for v in orb.values()) and orb[0.0][1] == 1 and orb[round(np.pi / 2, 4)][1] == 0)
RES['b1'] = {'dimX': B1.K, 'dimH': len(hp), 'cubic': cub1, 'content': {str(k): v for k, v in tab1.items()},
             'K_M3vac': Kv, 'kernel_M3vac': kerv, 'multistart': {str(k): v for k, v in cl1.items()},
             'orbit_match_max': max(resid), 'rotated': {str(k): list(map(float, v)) for k, v in orb.items()}}
out(f'  b1 untwisted done ({time.time() - T0:.0f} s)')

# ================================================================ b1 with Z3 twists commuting with toy Pati-Salam
out('b1 with the Z3: rho(zeta) of order dividing 3 in H, commuting with so(3)_R + u(1)_X; the scalars are the invariants')
Id = rho13_of(C_U2)                      # the complex structure on the doublets (the centre of u(2)_mult)
Xd = sum(E(n, a, 5 + a) for a in range(4))
dsel = np.zeros(n); dsel[[0, 1, 2, 3, 5, 6, 7, 8]] = 1.0
Dd = np.diag(dsel)
Pp, Pm = (Dd + Id @ Xd) / 2, (Dd - Id @ Xd) / 2
check('doublet block: I_d^2 = X_d^2 = -1, commuting; P_+- are the circular projectors',
      np.allclose(Id @ Id, -Dd) and np.allclose(Xd @ Xd, -Dd) and np.allclose(comm(Id, Xd), 0)
      and np.allclose(Pp @ Pp, Pp) and np.allclose(Pp + Pm, Dd) and abs(np.trace(Pp) - 4) < 1e-12)
w3 = 2 * np.pi / 3
TW = {}
for j, a, b in itertools.product(range(3), repeat=3):
    Zt = np.zeros((n, n))
    Zt += (np.cos(a * w3) * Dd + np.sin(a * w3) * Id) @ Pp + (np.cos(b * w3) * Dd + np.sin(b * w3) * Id) @ Pm
    Zt[np.ix_([4, 9], [4, 9])] = np.array([[np.cos(j * w3), -np.sin(j * w3)], [np.sin(j * w3), np.cos(j * w3)]])
    Zt[10:, 10:] = np.eye(3)
    ok = (np.allclose(Zt @ Zt.T, np.eye(n)) and abs(np.linalg.det(Zt) - 1) < 1e-10 and np.allclose(Zt @ Zt @ Zt, np.eye(n))
          and all(np.allclose(comm(Zt, R_), 0) for R_ in rho13 + toy))
    if not ok:
        check(f'twist {(j, a, b)} is an order-3 element of H commuting with toy PS', False)
        continue
    Aad, wres = ad_on_scalars(B1, Zt, group=True)
    Pinv = (np.eye(B1.K) + Aad + Aad @ Aad) / 3
    u_, s_, vt_ = np.linalg.svd(Pinv)
    rk = int(np.sum(s_ > 1e-8))
    Phit = [[sum(u_[k, i] * np.array(Phi[k][c]) for k in range(B1.K)) for c in range(5)] for i in range(rk)]
    ht = centraliser(hp, [Zt])
    Mt = Model(cs, rho13, Phit, weights(cs.blocks))
    tabt, Qt = content(Mt, LR, XU, f'twist (j,a,b) = {(j, a, b)}: dim X = {rk}, dim H_tw = {len(ht)}; content')
    nct_t = sum(v for k, v in tabt.items() if abs(k[0] + 2) < 1e-6 and abs(k[1]) > 1e-6)
    m3in = float(np.linalg.norm(Pinv @ pv - pv))
    clt, vev, xbest = {}, {}, None
    for t in range(30):
        x, v, g = Mt.minimise(rng.standard_normal(rk) * 0.7)
        ph = Mt.phi(x)
        # run 2: the charged-triplet vev norm is not invariant under H_tw, so it is reported as a range, not as a key
        key = (round(v, 7), unbroken_dim(ht, ph), unbroken_dim(toy, ph))
        clt[key] = clt.get(key, 0) + 1
        q = float(np.linalg.norm(Qt @ x))
        vev[key] = (min(vev.get(key, (9e9, -1))[0], q), max(vev.get(key, (9e9, -1))[1], q))
        if xbest is None or v < xbest[1]:
            xbest = (x, v, key)
    kert = kernel_dim(Mt.jacobian(xbest[0])) if xbest[1] < 1e-9 else None
    out(f'    charged triplets {nct_t}; M3 vacuum invariant under the twist: {m3in < 1e-10}; equivariance defect {Mt.equivariance_defect():.1e}; '
        f'Ad residual {wres:.1e}')
    out(f'    multistart, 30 starts (V, unbroken dim in H_tw, toy-PS stabiliser dim): count = {dict(sorted(clt.items()))}; '
        f'|charged-triplet vev| range per class: { {k: (round(v[0], 4), round(v[1], 4)) for k, v in sorted(vev.items())} }')
    if kert is not None:
        check(f'twist {(j, a, b)}: A3 at a V = 0 minimum, Hessian kernel = dim H_tw - dim K', kert == len(ht) - xbest[2][1],
              f'(kernel {kert}, H_tw {len(ht)}, K {xbest[2][1]})')
    TW[(j, a, b)] = {'dimX': rk, 'dimH': len(ht), 'charged_triplets': nct_t, 'M3_vacuum_invariant': bool(m3in < 1e-10),
                     'classes': {str(k): v for k, v in clt.items()}, 'vev_range': {str(k): v for k, v in vev.items()}, 'kernel': kert}
out('b1 twist summary: (j,a,b) | dim X | dim H_tw | charged triplets | classes (V, K, toy-PS stabiliser): count')
for k, v in TW.items():
    out(f'  {k} | {v["dimX"]:2d} | {v["dimH"]:2d} | {v["charged_triplets"]:2d} | {v["classes"]}')
RES['b1_twists'] = {str(k): v for k, v in TW.items()}
RES['fails'] = list(FAILS)
json.dump(RES, open(os.path.join(HERE, 'rr3_form_b.json'), 'w'), indent=1, default=str)
out(f'form (b) part 1 done in {time.time() - T0:.1f} s; failures: {FAILS if FAILS else "none"}')
