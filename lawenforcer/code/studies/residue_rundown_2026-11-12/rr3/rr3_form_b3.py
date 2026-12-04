"""RR3 form (b), part 2 (model b3): O14's M1 (G = Sp(32), rho = su(2) x 1 on Spin(3), trivial on U(2)) over
N3's presentation U(3)/(U(2) x Z3) x SO(4)/SO(3): M1's S^3 scalars plus the S^5 scalar phi_5 in Hom_{U(2)}(R, g),
with the Z3 twist rho(zeta) = 1 and rho(zeta) = W_B = diag(w,w,w,1) (x) 1_2 on C^8 = (4,1,2). The colour half on N3.
O14's frozen labels and rules, unchanged. M1's construction is copied from o14_big.py.
Run: python -E rr3_form_b3.py > rr3_form_b3_runN_output.txt"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from o14_common import (FROZEN_HASH, E, Coset, Model, centraliser, comm, coords, kernel_dim, n2, su2_images, su_basis,
                        unbroken_dim, weights)
from o14_big import fit, realify, star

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


out(f'RR3 form (b), part 2 (b3) -- O14 frozen prefix sha256 {FROZEN_HASH}')
out(f'interpreter {sys.executable}; numpy {np.__version__}')

# ---------------------------------------------------------------- M1 as in o14_big.py
s3 = Coset([E(4, i, j) for i in range(3) for j in range(i + 1, 3)], [E(4, a, 3) for a in range(3)], ['3'] * 3)
r3, m3 = s3.r, s3.m
fr = np.array([[coords(comm(r3[I], r3[J]), r3)[0] for J in range(3)] for I in range(3)])
tau = su2_images(fr)
piA = [(X + star(X)) / 2 for X in r3]
cA = np.array([coords((P + star(P)) / 2, piA)[0] for P in m3])
Tm = [sum(cA[a, I] * tau[I] for I in range(3)) for a in range(3)]
sym, anti = [], []
for i in range(16):
    for j in range(i, 16):
        S = np.zeros((16, 16)); S[i, j] = S[j, i] = 1.0 if i == j else 1 / np.sqrt(2); sym.append(S)
for i in range(16):
    for j in range(i + 1, 16):
        A_ = np.zeros((16, 16)); A_[i, j], A_[j, i] = 1 / np.sqrt(2), -1 / np.sqrt(2); anti.append(A_)
I2, I16 = np.eye(2), np.eye(16)
gsp = [np.kron(np.sqrt(2) * t, S) for t in tau for S in sym] + [np.kron(I2 / np.sqrt(2), A_) for A_ in anti]
Om = np.kron(np.array([[0, 1], [-1, 0]]), I16)
rho1 = [np.kron(t, I16) for t in tau]
Phi1 = [[np.kron(Tm[a], S) for a in range(3)] for S in sym]
M1 = Model(s3, rho1, Phi1, weights(s3.blocks))
h1 = centraliser(gsp, rho1)
check('M1 rebuilt (control): equivariance, dim H = 120', M1.equivariance_defect() < 1e-12 and len(h1) == 120)


def Sig(p, basis):
    return sum(c * S for c, S in zip(p, basis))


ps_ = [rng.standard_normal(136) * 0.4 for _ in range(4)]
rat = [M1.V(p) / np.trace((Sig(p, sym) @ Sig(p, sym) - I16) @ (Sig(p, sym) @ Sig(p, sym) - I16)) for p in ps_]
check('M1 rebuilt (control): V = 1.5 Tr((Sigma^2 - 1)^2)', np.ptp(rat) < 1e-10 and abs(rat[0] - 1.5) < 1e-10, f'(k = {rat[0]:.6f})')

# ---------------------------------------------------------------- the product coset (u(3) + so(4)) / (u(2) + so(3))
e3 = np.eye(3, dtype=complex)
C_U2 = 1j * np.diag([1.0, 1.0, 0.0])


def emb3(X):
    Z = np.zeros((7, 7), complex); Z[:3, :3] = X; return Z


def emb4(X):
    Z = np.zeros((7, 7), complex); Z[3:, 3:] = X; return Z


r_u2 = [np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]], complex), np.array([[0, 1j, 0], [1j, 0, 0], [0, 0, 0]], complex),
        1j * np.diag([1.0, -1.0, 0.0]).astype(complex), C_U2.astype(complex)]
m_u3 = [np.outer(v, e3[2].conj()) - np.outer(e3[2], v.conj()) for v in (e3[0], 1j * e3[0], e3[1], 1j * e3[1])]
m_u3.append(1j * np.outer(e3[2], e3[2]))
csN3 = Coset([emb3(X) for X in r_u2] + [emb4(X) for X in r3], [emb3(X) for X in m_u3] + [emb4(X) for X in m3],
             ['5'] * 5 + ['3'] * 3)
mixed = max(float(np.max(np.abs(comm(csN3.m[a], csN3.m[b])))) for a in range(5) for b in range(5, 8))
check('product coset: reductive, the two factors commute, non-symmetric on the S^5 factor only',
      csN3.res < 1e-12 and mixed < 1e-14 and csN3.symmetric_defect > 0.1
      and float(np.max(np.abs(csN3.f_mm_m[5:, 5:, :]))) < 1e-12, f'(max|f_ab^c| = {csN3.symmetric_defect:.3f})')
z32 = np.zeros((32, 32), complex)
rhoN3 = [z32] * 4 + [np.asarray(X, complex) for X in rho1]
W = weights(csN3.blocks)


def phiS(S):
    return [z32] * 5 + [np.kron(Tm[a], S) for a in range(3)]


def phi5(h):
    return [z32] * 4 + [np.asarray(h, complex)] + [z32] * 3


# untwisted: all 136 S^3 scalars and the 120 S^5 scalars (phi_5 in h = so(16); phi_1..4 = 0 because rho(u(2)) = 0)
Phi_all = [phiS(S) for S in sym] + [phi5(h) for h in h1]
B3 = Model(csN3, rhoN3, Phi_all, W)
check('b3 untwisted: the constraint holds on the 136 + 120 scalars', B3.equivariance_defect() < 1e-12, f'(defect {B3.equivariance_defect():.1e})')
dev = max(abs(B3.V(np.concatenate([p, np.zeros(120)])) - M1.V(p)) for p in ps_)
check('b3 K1: with phi_5 = 0 the potential is M1 exactly', dev < 1e-10, f'(max dev {dev:.1e})')
hh = [rng.standard_normal(120) for _ in range(5)]
quad = []
for c in hh:
    p0 = np.zeros(256)
    v0 = B3.V(p0)
    p1 = p0.copy(); p1[136:] = c
    p2 = p0.copy(); p2[136:] = 2 * c
    nrm = n2(sum(ci * hi for ci, hi in zip(c, h1)))
    quad.append(((B3.V(p1) - v0) / nrm, (B3.V(p2) - v0) / (4 * nrm)))
check('b3 phi_5 alone: V - V(0) = 8 |phi_5|^2 exactly (massive; no quartic of its own)',
      all(abs(q[0] - 8) < 1e-9 and abs(q[1] - 8) < 1e-9 for q in quad), f'(coefficients {np.round(quad[0], 6).tolist()})')
cub = B3.cubic_coefficient(rng, 30)
out(f'  b3 untwisted: cubic coefficient at phi = 0 (max ratio, 30 directions): {cub:.1e}')
clu = {}
for t in range(10):
    x, v, g = B3.minimise(rng.standard_normal(256) * 0.4)
    ev = np.linalg.eigvalsh(Sig(x[:136], sym))
    key = (round(v, 8), int(np.sum(ev > 0)), int(np.sum(ev < 0)), round(float(np.linalg.norm(x[136:])), 6))
    clu[key] = clu.get(key, 0) + 1
out(f'  b3 untwisted multistart, 10 starts (V, #+1, #-1 of Sigma, |phi_5|): count = {dict(sorted(clu.items()))}')
check('b3 untwisted = M1 (DEGENERATE): every minimum has V = 0 and phi_5 = 0, several signatures',
      all(k[0] < 1e-8 and k[3] < 1e-5 for k in clu) and len(clu) > 1)
RES['b3_untwisted'] = {'cubic': cub, 'multistart': {str(k): v for k, v in clu.items()}}
out(f'  untwisted done ({time.time() - T0:.0f} s)')

# ---------------------------------------------------------------- the W_B twist
out('b3 with rho(zeta) = W_B = diag(w,w,w,1) x 1_2 on C^8 (the record: the Z3 is the colour half, entered as topology)')
w = np.exp(2j * np.pi / 3)
W16 = realify(np.kron(np.diag([w, w, w, 1.0]), np.eye(2)))
zW = np.kron(I2, W16)
psgen16 = [realify(np.kron(X, np.eye(2))) for X in su_basis(4)] + [realify(np.kron(np.eye(4), X)) for X in su_basis(2)]
psgen = [np.kron(I2, X) for X in psgen16]
ncomm = sum(1 for X in psgen16 if np.allclose(comm(W16, X), 0))
check('W_B: order 3, in Sp(32), commutes with rho(R); commutes with 12 of the 18 Pati-Salam generators (su(3)+u(1)+su(2)_R)',
      np.allclose(W16 @ W16 @ W16, I16) and np.allclose(zW.T @ Om @ zW, Om) and all(np.allclose(comm(zW, X), 0) for X in rho1)
      and ncomm == 12, f'({ncomm})')
inv = np.array([((S + W16 @ S @ W16.T + W16 @ W16 @ S @ W16.T @ W16.T) / 3).ravel() for S in sym])
U_, s_, Vt = np.linalg.svd(inv, full_matrices=False)
rkS = int(np.sum(s_ > 1e-9))
symW = [Vt[i].reshape(16, 16) for i in range(rkS)]
hW = centraliser(gsp, rho1 + [zW])
check('W_B-invariant scalars: 46 of the 136 S^3 scalars; H_N3 = u(6) + so(4) (42), which is also the phi_5 space',
      rkS == 46 and len(hW) == 42, f'(S^3 scalars {rkS}, H_N3 {len(hW)})')


def Hpart(S):
    return (S[:8, :8] - S[8:, 8:]) / 2 + 1j * (S[:8, 8:] + S[8:, :8]) / 2


carr = np.array([np.concatenate([Hpart(S).real.ravel(), Hpart(S).imag.ravel()]) for S in symW])
rk_c = int(np.linalg.matrix_rank(carr, tol=1e-9))
offsing = max(float(np.max(np.abs(np.delete(np.delete(Hpart(S), [6, 7], 0), [6, 7], 1)))) for S in symW)
offmix = max(float(np.max(np.abs(Hpart(S)[:6, 6:]))) for S in symW)
check('carrier (the C-bilinear part of Sigma) after the twist: 6 real scalars, all in the colour singlet e4e4^T x Sym^2 C^2_R',
      rk_c == 6 and offsing < 1e-12 and offmix < 1e-12, f'(rank {rk_c}; colour-charged part {max(offsing, offmix):.1e})')
PhiW = [phiS(S) for S in symW] + [phi5(h) for h in hW]
B3W = Model(csN3, rhoN3, PhiW, W)
check('b3 twisted: the constraint holds on the 46 + 42 scalars', B3W.equivariance_defect() < 1e-12)
idx4 = [6, 7, 14, 15]
idx12 = [i for i in range(16) if i not in idx4]


def classify(x):
    S = Sig(x[:rkS], symW)
    e12 = np.linalg.eigvalsh(S[np.ix_(idx12, idx12)])
    e4_ = np.linalg.eigvalsh(S[np.ix_(idx4, idx4)])
    h2 = Hpart(S)[6:, 6:]
    sv = np.linalg.svd(h2, compute_uv=False)
    ph = B3W.phi(x)
    return (int(np.sum(e12 > 0)), int(np.sum(e12 < 0))), (int(np.sum(e4_ > 0)), int(np.sum(e4_ < 0))), int(np.sum(sv > 1e-6)), \
        unbroken_dim(psgen, ph), unbroken_dim(hW, ph), float(np.max(np.abs(S @ S - I16))), float(np.linalg.norm(x[rkS:]))


clw = {}
for t in range(40):
    x, v, g = B3W.minimise(rng.standard_normal(B3W.K) * 0.5)
    c = classify(x)
    key = (round(v, 8), c[0], c[1], c[2], c[3], c[4])
    clw[key] = clw.get(key, 0) + 1
    if c[5] > 1e-5 or c[6] > 1e-5:
        check(f'start {t}: Sigma^2 = 1 and phi_5 = 0 at the minimum', False, f'({c[5]:.1e}, {c[6]:.1e})')
out('  b3 twisted multistart, 40 starts: (V, signature of Sigma on the C^6 block, signature on R^4 = e4 x C^2_R, rank of the')
out('  carrier 2x2 matrix, Pati-Salam stabiliser dim, unbroken dim in H_N3): count')
for k, v in sorted(clw.items()):
    out(f'    {k}: {v}')
check('b3 twisted DEGENERATE: every minimum has V = 0; several classes', all(k[0] < 1e-8 for k in clw) and len(clw) > 1)
ranks = {k[2]: {kk[3] for kk in clw if kk[2] == k[2]} for k in clw}
out(f'  carrier rank -> signatures on R^4 that give it: {sorted((k[3], k[2]) for k in clw)}')

# constructed vacua, one per class of the R^4 block (Sigma = 1 on the C^6 block)
out('  constructed vacua, Sigma = 1 on the C^6 block:')


def coefW(S):
    return np.concatenate([np.array([np.sum(S * B) for B in symW]), np.zeros(len(hW))])


def vreal(v):
    return np.concatenate([v.real, v.imag])


up = np.zeros(8, complex); up[6] = 1.0
dn = np.zeros(8, complex); dn[7] = 1.0
cons = {'signature (4,0): Sigma_4 = 1': I16,
        'signature (3,1): 1 - 2 e e^T, e = e4 x up (the D5 direction)': I16 - 2 * np.outer(vreal(up), vreal(up)),
        'signature (2,2), complex line: 1 - 2(e e^T + Je Je^T)': I16 - 2 * np.outer(vreal(up), vreal(up)) - 2 * np.outer(vreal(1j * up), vreal(1j * up)),
        'signature (2,2), real plane: 1 - 2(up up^T + dn dn^T)': I16 - 2 * np.outer(vreal(up), vreal(up)) - 2 * np.outer(vreal(dn), vreal(dn)),
        'signature (1,3): -(1 - 2 e e^T) on R^4': None, 'signature (0,4): Sigma_4 = -1': None}
P4 = np.zeros((16, 16)); P4[idx4, idx4] = 1.0
cons['signature (1,3): -(1 - 2 e e^T) on R^4'] = I16 - 2 * P4 + 2 * np.outer(vreal(up), vreal(up))
cons['signature (0,4): Sigma_4 = -1'] = I16 - 2 * P4
CON = {}
for name, S in cons.items():
    p = coefW(S)
    res = float(np.linalg.norm(Sig(p[:rkS], symW) - S))
    c = classify(p)
    h2 = Hpart(S)[6:, 6:]
    CON[name] = {'V': B3W.V(p), 'residual': res, 'carrier_rank': c[2], 'PS_stab': c[3], 'K': c[4],
                 'carrier_svals': np.round(np.linalg.svd(h2, compute_uv=False), 6).tolist()}
    out(f'    {name}: V = {B3W.V(p):.1e} (in the invariant space: residual {res:.1e}); carrier singular values '
        f'{CON[name]["carrier_svals"]}; Pati-Salam stabiliser {c[3]}; unbroken in H_N3 {c[4]}')
pD = coefW(cons['signature (3,1): 1 - 2 e e^T, e = e4 x up (the D5 direction)'])
kerD = kernel_dim(B3W.jacobian(pD))
KD = CON['signature (3,1): 1 - 2 e e^T, e = e4 x up (the D5 direction)']['K']
check('b3 twisted: the D5-type class (signature (3,1)) is a V = 0 vacuum with a rank-one carrier and Pati-Salam stabiliser 9; '
      'A3 kernel = dim H_N3 - dim K',
      CON['signature (3,1): 1 - 2 e e^T, e = e4 x up (the D5 direction)']['V'] < 1e-20
      and CON['signature (3,1): 1 - 2 e e^T, e = e4 x up (the D5 direction)']['carrier_rank'] == 1
      and CON['signature (3,1): 1 - 2 e e^T, e = e4 x up (the D5 direction)']['PS_stab'] == 9 and kerD == len(hW) - KD,
      f'(kernel {kerD}, H_N3 {len(hW)}, K {KD})')
check('b3 twisted: the other classes are V = 0 too - no carrier ((4,0), (0,4), (2,2) complex line) and a rank-two, '
      'charge-breaking carrier ((2,2) real plane)',
      all(v['V'] < 1e-20 and v['residual'] < 1e-10 for v in CON.values())
      and CON['signature (4,0): Sigma_4 = 1']['carrier_rank'] == 0
      and CON['signature (2,2), complex line: 1 - 2(e e^T + Je Je^T)']['carrier_rank'] == 0
      and CON['signature (2,2), real plane: 1 - 2(up up^T + dn dn^T)']['carrier_rank'] == 2)
# is the (3,1) class a single Pati-Salam-type orbit? every unit e in R^4 = C^2 gives a rank-one carrier
rk1 = []
for t in range(200):
    e = rng.standard_normal(4); e /= np.linalg.norm(e)
    v = np.zeros(8, complex); v[6] = e[0] + 1j * e[2]; v[7] = e[1] + 1j * e[3]
    S = I16 - 2 * np.outer(vreal(v), vreal(v))
    sv = np.linalg.svd(Hpart(S)[6:, 6:], compute_uv=False)
    rk1.append((sv[1] / sv[0], unbroken_dim(psgen, B3W.phi(coefW(S))), B3W.V(coefW(S))))
check('b3 twisted: in the class (3,1) every point has a rank-one carrier and Pati-Salam stabiliser 9 (200 random e): '
      'the class is D5-type throughout, not BLIND', all(a < 1e-10 and b == 9 and c < 1e-20 for a, b, c in rk1))
RES['b3_twisted'] = {'dimX_S3': rkS, 'dimH': len(hW), 'multistart': {str(k): v for k, v in clw.items()}, 'constructed': CON,
                     'kernel_D5': kerD}
RES['fails'] = list(FAILS)
json.dump(RES, open(os.path.join(HERE, 'rr3_form_b3.json'), 'w'), indent=1, default=str)
out(f'form (b) part 2 done in {time.time() - T0:.1f} s; failures: {FAILS if FAILS else "none"}')
