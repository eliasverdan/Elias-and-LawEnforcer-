"""O14 run (O14_FROZEN.txt sec. 4 and Addendum 1): C0, E8-1, C-1, M3, M4, M5 here; M1, M2 (+Z2) in o14_big.py.
Run: python -I o14_csdr.py > o14_csdr_runN_output.txt"""
import itertools
import json
import sys
import time

import numpy as np

sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from o14_common import (FROZEN_HASH, E, Coset, Model, comm, centraliser, coords, isotypic_multiplicity, kernel_dim,
                        orthonormalise, so_basis, su_basis, unbroken_dim, weights, n2)

T0 = time.time()
RES = {'frozen_prefix_sha256': FROZEN_HASH}
FAILS = []
rng = np.random.default_rng(20261028)


def out(s=''):
    print(s, flush=True)


def check(name, ok, detail=''):
    out(f'  [{"PASS" if ok else "FAIL"}] {name} {detail}')
    if not ok:
        FAILS.append(name)
    return ok


# ---------------------------------------------------------------- cosets
def coset_S5():
    return Coset([E(6, i, j) for i in range(5) for j in range(i + 1, 5)], [E(6, a, 5) for a in range(5)], ['5'] * 5)


def coset_S3():
    return Coset([E(4, i, j) for i in range(3) for j in range(i + 1, 3)], [E(4, a, 3) for a in range(3)], ['3'] * 3)


def coset_N():
    def e6(X):
        Z = np.zeros((10, 10)); Z[:6, :6] = X; return Z

    def e4(X):
        Z = np.zeros((10, 10)); Z[6:, 6:] = X; return Z
    r = [e6(E(6, i, j)) for i in range(5) for j in range(i + 1, 5)] + [e4(E(4, i, j)) for i in range(3) for j in range(i + 1, 3)]
    m = [e6(E(6, a, 5)) for a in range(5)] + [e4(E(4, a, 3)) for a in range(3)]
    return Coset(r, m, ['5'] * 5 + ['3'] * 3)


def coset_su3_su2():
    b = su_basis(3)
    r = [X for X in b if np.allclose(X[2, :], 0) and np.allclose(X[:, 2], 0)]
    m = [X for X in b if not (np.allclose(X[2, :], 0) and np.allclose(X[:, 2], 0))]
    return Coset(r, m, ['5'] * len(m))


def coset_su2_1():
    return Coset([], su_basis(2), ['3'] * 3)


def casimir_T(cs, block):
    idx = [i for i, bl in enumerate(cs.blocks) if bl == block]
    C = cs.casimir_on_m()[np.ix_(idx, idx)]
    ev = np.linalg.eigvalsh((C + C.T) / 2)
    return float(ev[0]), float(ev[-1] - ev[0])


# ================================================================ C0 controls
out(f'O14 CSDR check -- frozen prefix sha256 {FROZEN_HASH}')
out('C0 (a) symmetric presentations and controls')
s5, s3, sN = coset_S5(), coset_S3(), coset_N()
c5, c3 = coset_su3_su2(), coset_su2_1()
check('C0a S5=SO(6)/SO(5) symmetric', s5.symmetric_defect < 1e-12 and s5.res < 1e-12, f'max|f_ab^c| = {s5.symmetric_defect:.1e}')
check('C0a S3=SO(4)/SO(3) symmetric', s3.symmetric_defect < 1e-12 and s3.res < 1e-12, f'max|f_ab^c| = {s3.symmetric_defect:.1e}')
mixed = max(float(np.max(np.abs(comm(sN.m[a], sN.m[b])))) for a in range(5) for b in range(5, 8))
check('C0a N product: [P_a, P_alpha] = 0, symmetric', mixed < 1e-14 and sN.symmetric_defect < 1e-12, f'mixed {mixed:.1e}')
check('C0a control SU(3)/SU(2) non-symmetric', c5.symmetric_defect > 0.1, f'max|f_ab^c| = {c5.symmetric_defect:.3f} (r dim {len(c5.r)}, m dim {len(c5.m)})')
check('C0a control SU(2)/1 non-symmetric', c3.symmetric_defect > 0.1, f'max|f_ab^c| = {c3.symmetric_defect:.3f}')
lam5, spread5 = casimir_T(s5, '5')
lam3, spread3 = casimir_T(s3, '3')
out(f'  Casimir of r on T: (5,1) -> {lam5:.6f} (spread {spread5:.1e}); (1,3) -> {lam3:.6f} (spread {spread3:.1e})')

out('C0 (b) textbook S5 case: G = SO(7), 7 = 5 + 1 + 1')
rho7 = [np.pad(J[:5, :5], ((0, 2), (0, 2))) for J in s5.r]
Phi7 = [[E(7, a, 5 + k) for a in range(5)] for k in range(2)]
M7 = Model(s5, rho7, Phi7, weights(s5.blocks))
check('C0b equivariance', M7.equivariance_defect() < 1e-12)
g7 = orthonormalise(so_basis(7))
mult7, _ = isotypic_multiplicity(g7, rho7, lam5, 5)
h7 = centraliser(so_basis(7), rho7)
check('C0b dim Hom_R(5, so(7)) = 2 and dim H = 1', abs(mult7 - 2) < 1e-9 and len(h7) == 1, f'(mult {mult7}, dim h {len(h7)})')
V0 = M7.V(np.zeros(2))
zs = rng.standard_normal((20, 2)) * 1.3
dev = max(abs(M7.V(z) - V0 * (z @ z - 1.0) ** 2) for z in zs)
check('C0b V = V(0) (|z|^2 - 1)^2 (Mexican hat)', V0 > 0 and dev < 1e-10 * max(1, V0), f'V(0) = {V0:.4f}, max dev {dev:.1e}')
RES['C0'] = {'lam5': lam5, 'lam3': lam3, 'so7_V0': V0}

# ================================================================ E8-1
out('E8-1 triplet bound for sl2 in e8 (labels in {0,1,2}^8)')
A = 2 * np.eye(8, dtype=int)
for i, j in [(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (1, 3)]:
    A[i, j] = A[j, i] = -1
pos = {tuple(np.eye(8, dtype=int)[i]) for i in range(8)}
layer = list(pos)
while layer:
    new = []
    for rt in layer:
        r = np.array(rt)
        for i in range(8):
            q = 0
            while tuple(r - (q + 1) * np.eye(8, dtype=int)[i]) in pos:
                q += 1
            p = q - int(r @ A[:, i])
            if p > 0:
                s = tuple(r + np.eye(8, dtype=int)[i])
                if s not in pos:
                    pos.add(s); new.append(s)
    layer = new
P = np.array(sorted(pos))
check('E8-1 root count 240', 2 * len(P) == 240, f'({2 * len(P)})')
best_all, best_c = (-1, None), (-1, None)
for lab in itertools.product(range(3), repeat=8):
    k = P @ np.array(lab)
    n0 = 8 + 2 * int(np.sum(k == 0))
    n2_, n4 = int(np.sum(k == 2)), int(np.sum(k == 4))
    m1, m0 = n2_ - n4, n0 - n2_
    if m1 > best_all[0]:
        best_all = (m1, lab)
    if m0 >= 18 and m1 > best_c[0]:
        best_c = (m1, lab, m0)
out(f'  max m1 over all labellings: {best_all[0]} at {best_all[1]}')
out(f'  max m1 with m0 >= 18: {best_c[0]} at {best_c[1]} (m0 = {best_c[2]})')
check('E8-1 E8 excluded for S3 scalars (max m1 < 61)', best_all[0] < 61)
RES['E8_1'] = {'max_m1_all': best_all[0], 'max_m1_m0ge18': best_c[0], 'label': list(best_all[1])}

# ================================================================ C-1
out('C-1 (10,1,3) absent from bilinears of the fundamental multiplicity spaces')
e = np.eye(4, dtype=int)
W4 = [tuple(e[i]) for i in range(4)]
W4b = [tuple(-e[i]) for i in range(4)]
W6 = [tuple(e[i] + e[j]) for i in range(4) for j in range(i + 1, 4)]
W15 = [tuple(e[i] - e[j]) for i in range(4) for j in range(4) if i != j] + [(0, 0, 0, 0)] * 3
W10 = [tuple(e[i] + e[j]) for i in range(4) for j in range(i, 4)]
z4 = (0, 0, 0, 0)
S2 = {1: [0], 2: [1, -1], 3: [2, 0, -2]}


def mod(w):  # SU(4) weight up to (1,1,1,1)
    w = np.array(w)
    return tuple(4 * w - w.sum())


def module(su4, l, rr):
    return [(mod(a), b, c) for a in su4 for b in S2[l] for c in S2[rr]]


FUND = {'(4,1,1)': module(W4, 1, 1), '(4b,1,1)': module(W4b, 1, 1), '(1,2,1)': module([z4], 2, 1),
        '(1,1,2)': module([z4], 1, 2), '(6,1,1)': module(W6, 1, 1), '(1,3,1)': module([z4], 3, 1),
        '(1,1,3)': module([z4], 1, 3), '(1,2,2)': module([z4], 2, 2), '(1,1,1)': module([z4], 1, 1)}
target = {(mod(2 * e[i]), 0, s) for i in range(4) for s in (2, -2)} | {(mod(-2 * e[i]), 0, s) for i in range(4) for s in (2, -2)}


def add(x, y, sgn=1):
    return (tuple(np.array(x[0]) + sgn * np.array(y[0])), x[1] + sgn * y[1], x[2] + sgn * y[2])


def bilinears(U, V, same):
    if same:
        yield 'Sym2', [add(U[i], U[j]) for i in range(len(U)) for j in range(i, len(U))]
        yield 'Lam2', [add(U[i], U[j]) for i in range(len(U)) for j in range(i + 1, len(U))]
        yield 'UxU*', [add(x, y, -1) for x in U for y in U]
    else:
        yield 'UxV', [add(x, y) for x in U for y in V]
        yield 'UxV*', [add(x, y, -1) for x in U for y in V]


hits = []
for (nu, U), (nv, Vv) in itertools.combinations_with_replacement(FUND.items(), 2):
    for kind, ws in bilinears(U, Vv, nu == nv):
        if target & set(ws):
            hits.append((nu, nv, kind))
check('C-1 no (10,1,3)/(10b,1,3) weight in any fundamental bilinear', not hits, f'hits {hits}')
ctrl = {'(4,1,1)x(4,1,3)': [add(x, y) for x in FUND['(4,1,1)'] for y in module(W4, 1, 3)],
        'Sym2(4,1,2)': (lambda U: [add(U[i], U[j]) for i in range(len(U)) for j in range(i, len(U))])(module(W4, 1, 2)),
        '(6,1,1)x(15,1,3)': [add(x, y) for x in FUND['(6,1,1)'] for y in module(W15, 1, 3)],
        '(1,1,1)x(10,1,3)': module(W10, 1, 3)}
for nm_, ws in ctrl.items():
    check(f'C-1 control {nm_} contains the (10,1,3) weight', bool(target & set(ws)))

# ================================================================ M3: charge half, SO(13) over S5
out('M3 SO(13) on 5 x R^2 + R^3 over S5 (charge-half toy, N3)')
rho13 = [E(13, *np.argwhere(J > 0.5)[0]) + E(13, *(np.argwhere(J > 0.5)[0] + 5)) for J in [X[:5, :5] for X in s5.r]]
Phi13 = []
for kk in range(3):
    for j in range(2):
        Phi13.append([E(13, 5 * j + a, 10 + kk) for a in range(5)])
M3 = Model(s5, rho13, Phi13, weights(s5.blocks))
check('M3 equivariance', M3.equivariance_defect() < 1e-12)
mult13, _ = isotypic_multiplicity(orthonormalise(so_basis(13)), rho13, lam5, 5)
h13 = centraliser(so_basis(13), rho13)
check('M3 dim X = 6, dim H = 4 (so(2)+so(3))', abs(mult13 - 6) < 1e-9 and len(h13) == 4, f'(X {mult13}, H {len(h13)})')
check('M3 no cubic term', M3.cubic_coefficient(rng, 100) < 1e-9)


def Zof(p):
    return p.reshape(3, 2)


p_iso = np.array([1, 0, 0, 1, 0, 0], float)
check('M3 isometry Z is a vacuum (V = 0); V(0) > 0', M3.V(p_iso) < 1e-20 and M3.V(np.zeros(6)) > 0, f'V(0) = {M3.V(np.zeros(6)):.4f}')
classes = []
for t in range(30):
    x, v, g = M3.minimise(rng.standard_normal(6))
    Z = Zof(x)
    zc = Z[:, 0] + 1j * Z[:, 1]
    classes.append((round(v, 10), tuple(np.round(np.linalg.svd(Z, compute_uv=False), 6)), round(abs(zc @ zc) / max(1e-30, np.vdot(zc, zc).real), 8)))
out(f'  multistart classes (V, singular values, |z.z|/|z|^2): {sorted(set(classes))}')
check('M3 unique vacuum class: isometry, isotropic z', len(set(classes)) == 1 and classes[0][0] < 1e-12 and classes[0][2] < 1e-6)


def vmin_scale(model, p):
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(lambda s: model.V(s * p), bounds=(0, 5), method='bounded', options={'xatol': 1e-12})
    return float(r.fun), float(r.x)


comp3 = {'isotropic z (nu_R nu_R, charge conserving)': p_iso,
         'real z (m = 0, nu_R e_R: rank two in Sym2 C2)': np.array([1, 0, 0, 0, 0, 0], float),
         'parallel columns z = (1+i) x': np.array([1, 1, 0, 0, 0, 0], float) / np.sqrt(2)}
for k_, p_ in comp3.items():
    vv, s_ = vmin_scale(M3, p_)
    out(f'  V_min over scale at {k_}: {vv:.6f} (scale {s_:.4f})')
K3 = unbroken_dim(h13, M3.phi(p_iso))
ker3 = kernel_dim(M3.jacobian(p_iso))
check('M3 A3: Hessian kernel = dim H - dim K', ker3 == len(h13) - K3, f'(kernel {ker3}, H {len(h13)}, K {K3})')
RES['M3'] = {'classes': [list(map(str, c)) for c in sorted(set(classes))], 'K': K3, 'kernel': ker3}

# ================================================================ M4: bundle-canonical Spin(10), both factors
out('M4 Spin(10), natural R in S in Spin(10) (bundle-canonical control; N natural class)')
rho10 = list(sN.r)
Phi10 = []
for blk, idxs, s_ in [('5', range(5), 5), ('5', range(5), 9), ('3', range(3), 5), ('3', range(3), 9)]:
    phi = []
    for a in range(8):
        if blk == '5' and a < 5:
            phi.append(E(10, a, s_))
        elif blk == '3' and a >= 5:
            phi.append(E(10, 6 + a - 5, s_))
        else:
            phi.append(np.zeros((10, 10)))
    Phi10.append(phi)
M4 = Model(sN, rho10, Phi10, weights(sN.blocks))
check('M4 equivariance', M4.equivariance_defect() < 1e-12)
h10 = centraliser(so_basis(10), rho10)
check('M4 dim H = 1 (no PS: NO-CARRIER)', len(h10) == 1, f'(dim h {len(h10)})')
p_nat = np.array([1, 0, 0, 1], float)
check('M4 natural inclusion is a vacuum', M4.V(p_nat) < 1e-20)
cl4 = set()
for t in range(30):
    x, v, g = M4.minimise(rng.standard_normal(4))
    cl4.add((round(v, 9), round(abs(x[0] * x[2] + x[1] * x[3]), 6), round(np.hypot(x[0], x[1]), 6), round(np.hypot(x[2], x[3]), 6)))
out(f'  Riemannian multistart (V, |z.y|, |z|, |y|): {sorted(cl4)}')
for ab in [0.5, 0.75, 1.0, 1.322, 1.5, 2.0]:
    Mn = Model(sN, rho10, Phi10, weights(sN.blocks, a=ab, b=1.0, natural=True))
    u = np.array([1, 0, 1, 0], float)
    vals = [Mn.V(t * u) for t in (10.0, 20.0, 40.0)]
    c4 = vals[2] / 40.0 ** 4
    out(f'  natural (5,3) class, a/b = {ab}: V(t u)/t^4 at t = 40 along z || y: {c4:+.5f}  (V(10), V(20), V(40)) = {tuple(round(x_, 2) for x_ in vals)}')
    RES.setdefault('M4_natural_c4', {})[str(ab)] = c4

# ================================================================ M5: S3 = SU(2)/1, G = SU(3)
out('M5 S3 = SU(2)/1 (group-manifold presentation), G = SU(3)')
g3 = su_basis(3)
Phi5 = []
for a in range(3):
    for X in g3:
        phi = [np.zeros((3, 3), complex) for _ in range(3)]
        phi[a] = X
        Phi5.append(phi)
M5 = Model(c3, [], Phi5, weights(c3.blocks))
cub5 = M5.cubic_coefficient(rng, 50)
check('M5 control: cubic term present', cub5 > 1e-3, f'(max ratio {cub5:.3f})')
fm = c3.f_mm_m


def find_su2(gens):
    own = max(float(np.max(np.abs(coords(comm(gens[i], gens[j]), gens)[0]))) for i in range(3) for j in range(3))
    scale = float(np.max(np.abs(fm))) / own
    for perm in itertools.permutations(range(3)):
        for sg in itertools.product([1, -1], repeat=3):
            X = [scale * sg[i] * gens[perm[i]] for i in range(3)]
            if all(np.allclose(comm(X[i], X[j]), sum(fm[i, j, k] * X[k] for k in range(3)), atol=1e-12) for i in range(3) for j in range(3)):
                return X
    return None


t2 = [np.pad(X, ((0, 1), (0, 1))) for X in c3.m]
L3 = [E(3, 1, 2).astype(complex), E(3, 2, 0).astype(complex), E(3, 0, 1).astype(complex)]
emb = {'phi = 0': [np.zeros((3, 3), complex)] * 3, '2+1 embedding': find_su2(t2), 'principal (spin 1)': find_su2(L3)}
for k_, X in emb.items():
    V_ = M5.V_phi(X)
    Kd = unbroken_dim(g3, X)
    out(f'  {k_}: V = {V_:.2e}, unbroken dim {Kd}')
    check(f'M5 {k_} is a vacuum', V_ < 1e-20)

RES['fails_part1'] = list(FAILS)
json.dump(RES, open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), 'o14_csdr_part1.json'), 'w'), indent=1, default=str)
out(f'part 1 done in {time.time() - T0:.1f} s; failures: {FAILS if FAILS else "none"}')
if '--with-big' in sys.argv:
    import o14_big
    o14_big.run(out, check, rng, FAILS, lam3, s3)
