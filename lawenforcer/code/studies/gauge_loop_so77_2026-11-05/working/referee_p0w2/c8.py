"""Claim 8: Spin(7,7) kinematics with an own real Cl(7,7): random assignment of generator slots to physical directions and
a random orthogonal conjugation, so nothing relies on a particular tensor-product layout."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np, itertools
from scipy.linalg import expm, null_space
from collections import Counter
rng = np.random.default_rng(2026)
a = np.array([[0., 1.], [1., 0.]]); b = np.array([[0., 1.], [-1., 0.]]); om = a @ b; I2 = np.eye(2)
assert np.allclose(om @ om, I2)
def kr(ms):
    r = np.array([[1.]])
    for m in ms: r = np.kron(r, m)
    return r
P = [kr([om] * k + [a] + [I2] * (6 - k)) for k in range(7)]    # square +1, symmetric
N = [kr([om] * k + [b] + [I2] * (6 - k)) for k in range(7)]    # square -1, antisymmetric
O = np.linalg.qr(rng.normal(size=(128, 128)))[0]
P = [O @ x @ O.T for x in P]; N = [O @ x @ O.T for x in N]
pp = rng.permutation(7); nn = rng.permutation(7)
# physical labels: plane t (W+), plane x1..x3 (W-), V+ v1..v6 (W+), V- s1,s2,s3 (shifts), s4 (conformal) (W-)
G = {'t': P[pp[0]], 'x1': N[nn[0]], 'x2': N[nn[1]], 'x3': N[nn[2]]}
for i in range(6): G[f'v{i+1}'] = P[pp[i + 1]]
for i in range(4): G[f's{i+1}'] = N[nn[i + 3]]
labels = ['t', 'x1', 'x2', 'x3'] + [f'v{i}' for i in range(1, 7)] + [f's{i}' for i in range(1, 5)]
eta = {l: (1 if l == 't' or l.startswith('v') else -1) for l in labels}
for l1 in labels:
    for l2 in labels:
        ac = G[l1] @ G[l2] + G[l2] @ G[l1]
        assert np.allclose(ac, 2 * eta[l1] * (l1 == l2) * np.eye(128))
def prod(ls):
    r = np.eye(128)
    for l in ls: r = r @ G[l]
    return r
Gs = prod(labels)
print('Gamma_*^2 = 1:', np.allclose(Gs @ Gs, np.eye(128)), ' symmetric:', np.allclose(Gs, Gs.T))
w, U = np.linalg.eigh(Gs)
Sp = U[:, w > 0]; print('dim S+ (real):', Sp.shape[1])
def res(M): return Sp.T @ M @ Sp
J = prod(['t', 'x1', 'x2', 'x3']); G6 = prod([f'v{i}' for i in range(1, 7)]); G4 = prod([f's{i}' for i in range(1, 5)])
print('J^2, G6^2, G4^2 =', (J @ J)[0, 0].round(6), (G6 @ G6)[0, 0].round(6), (G4 @ G4)[0, 0].round(6))
print('J, G6, G4 commute with Gamma_*:', all(np.allclose(X @ Gs, Gs @ X) for X in (J, G6, G4)))

print('\n=== (a) stabiliser of the plane in so(7,7) ===')
etaM = np.diag([eta[l] for l in labels])
# so(7,7) basis
so = []
for i in range(14):
    for j in range(i + 1, 14):
        X = np.zeros((14, 14)); X[i, j] = 1; X[j, i] = -etaM[i, i] * etaM[j, j]; so.append(X)
so = np.array(so); assert all(np.allclose(X.T @ etaM + etaM @ X, 0) for X in so)
# linear map coefficients -> block (complement, plane) of X
Mmap = np.array([X[4:, :4].reshape(-1) for X in so]).T
print('dim so(7,7) =', len(so), '; dim stabiliser of span(e0..e3) =', null_space(Mmap).shape[1])
# Spin(1,3) x Spin(6,4) -> Spin(7,7): -1 and c
m1 = expm(np.pi * 0.5 * G['x1'] @ G['x2'] * 2 / 2 * 2)   # exp(pi * Gamma_x1x2) = -1 (2 pi rotation)
print('exp(pi Gamma_x1 x2) = -1 :', np.allclose(m1, -np.eye(128)))
cc = expm(np.pi * G['v1'] @ G['v2']) @ expm(np.pi * G['v3'] @ G['v4']) @ expm(np.pi * G['v5'] @ G['v6'])
print('c = exp(3 pi i (B-L)) = prod_k exp(pi Gamma_v(2k-1) v(2k)) = (-1)^3 = -1 :', np.allclose(cc, -np.eye(128)))

print('\n=== (c) Majorana-Weyl 64 content ===')
Jr = res(J); wJ, UJ = np.linalg.eig(Jr)
Pp = UJ[:, np.abs(wJ - 1j) < 1e-8]; Pp = np.linalg.qr(Pp)[0]
print('J = +i eigenspace complex dim:', Pp.shape[1])
def onP(M): return Pp.conj().T @ res(M) @ Pp
A6, A4 = onP(G6), onP(G4)
print('[A6,A4] =', np.max(np.abs(A6 @ A4 - A4 @ A6)))
wj, Vj = np.linalg.eig(A6 + 10 * A4)
blocks = {}
for k in range(len(wj)):
    v = Vj[:, k] / np.linalg.norm(Vj[:, k])
    key = (complex(np.round(v.conj() @ A6 @ v, 6)), complex(np.round(v.conj() @ A4 @ v, 6)))
    blocks.setdefault(key, []).append(v)
print('joint (Gamma_(6), Gamma_(4)) on J=+i:', {k: len(v) for k, v in blocks.items()})
def biv(l1, l2): return 0.5 * G[l1] @ G[l2]
Jk = [biv('x2', 'x3'), biv('x3', 'x1'), biv('x1', 'x2')]; Kk = [biv('t', 'x1'), biv('t', 'x2'), biv('t', 'x3')]
Jm = [onP(x) for x in Jk]; Km = [onP(x) for x in Kk]
CA = -sum((j + 1j * k) @ (j + 1j * k) for j, k in zip(Jm, Km)) / 4
CB = -sum((j - 1j * k) @ (j - 1j * k) for j, k in zip(Jm, Km)) / 4
print('Lorentz Casimirs on J=+i: C_A', sorted(set(np.round(np.linalg.eigvals(CA).real, 6))), ' C_B', sorted(set(np.round(np.linalg.eigvals(CB).real, 6))))
# su(4) Casimir, su(2)+/- Casimirs per block; B-L and T3 spectra; hypercharge
so6 = [biv(f'v{i}', f'v{j}') for i in range(1, 7) for j in range(i + 1, 7)]
so4 = [(l1, l2) for l1, l2 in itertools.combinations(['s1', 's2', 's3', 's4'], 2)]
# su(2)_pm from so(4): self-dual / anti-self-dual combinations
def L(l1, l2): return biv(l1, l2)
sd = [(L('s1', 's2') + L('s3', 's4')) / 2, (L('s1', 's3') - L('s2', 's4')) / 2, (L('s1', 's4') + L('s2', 's3')) / 2]
asd = [(L('s1', 's2') - L('s3', 's4')) / 2, (L('s1', 's3') + L('s2', 's4')) / 2, (L('s1', 's4') - L('s2', 's3')) / 2]
BL = -(2 / 3) * (1 / (2j)) * (G['v1'] @ G['v2'] + G['v3'] @ G['v4'] + G['v5'] @ G['v6'])   # Hermitian H_k = Gamma_vv'/(2i)
for key, vs in blocks.items():
    Vb = np.array(vs).T; Vb = np.linalg.qr(Vb)[0]
    def onB(M): return Vb.conj().T @ onP(M) @ Vb
    C6 = -sum(onB(x) @ onB(x) for x in so6)
    Cp = -sum(onB(x) @ onB(x) for x in sd); Cm = -sum(onB(x) @ onB(x) for x in asd)
    bl = np.round(np.linalg.eigvals(onB(BL)).real, 6)
    print(f'  block {key}: dim {Vb.shape[1]}; so(6) Casimir {sorted(set(np.round(np.linalg.eigvals(C6).real, 6)))}; '
          f'su(2)_sd {sorted(set(np.round(np.linalg.eigvals(Cp).real, 6)))}; su(2)_asd {sorted(set(np.round(np.linalg.eigvals(Cm).real, 6)))}; '
          f'B-L spectrum {dict(Counter(bl))}')
# hypercharge Y = T3R + (B-L)/2 where SU(2)_R is the su(2) acting on the (Gamma_(4) = +1) block
T3a = 1j * asd[0]; T3s = 1j * sd[0]   # Hermitian
for nmR, T3R in (('asd', T3a), ('sd', T3s)):
    Y = onP(T3R + 0.5 * BL)
    ys = np.round(np.linalg.eigvals(Y).real, 6)
    print(f'  Y = T3R + (B-L)/2 with SU(2)_R = {nmR}: spectrum {dict(sorted(Counter(ys).items()))}')

print('\n=== (d) lift of the frame part of P ===')
gP = prod(['x1', 'x2', 'x3', 's1', 's2', 's3'])
flip = {'x1', 'x2', 'x3', 's1', 's2', 's3'}
okv = all(np.allclose(gP @ G[l] @ np.linalg.inv(gP), (-1 if l in flip else 1) * G[l]) for l in labels)
print('g_P Gamma_A g_P^-1 = (frame P)_A Gamma_A for all 14:', okv)
# identity component: g_P = +- exp(pi/2 (Gamma_x1 s1 + Gamma_x2 s2 + Gamma_x3 s3))
E = expm(np.pi / 2 * (G['x1'] @ G['s1'] + G['x2'] @ G['s2'] + G['x3'] @ G['s3']))
print('g_P = +exp(pi/2 sum Gamma_xi si):', np.allclose(gP, E), ' or -exp(...):', np.allclose(gP, -E), ' (-1 = exp(pi Gamma_x1 s1) is in Spin_0 too)')
print('spinor norm g_P g_P^rev:', np.round((gP @ prod(['s3', 's2', 's1', 'x3', 'x2', 'x1']))[0, 0], 6))
print('g_P vs Gamma_*: commute', np.allclose(gP @ Gs, Gs @ gP), '; J: anticommute', np.allclose(gP @ J, -J @ gP),
      '; G6: commute', np.allclose(gP @ G6, G6 @ gP), '; G4: anticommute', np.allclose(gP @ G4, -G4 @ gP))
# map of blocks: g_P (J=+i,(G6,G4)) -> (J=-i, ...)
gPr = res(gP)
for key, vs in blocks.items():
    Vb = np.array(vs).T
    img = gPr @ (Pp @ Vb)          # in S+ (x) C
    jj = np.round([(x.conj() @ Jr @ x / (x.conj() @ x)) for x in img.T][0], 6)
    g6 = np.round([(x.conj() @ res(G6) @ x / (x.conj() @ x)) for x in img.T][0], 6)
    g4 = np.round([(x.conj() @ res(G4) @ x / (x.conj() @ x)) for x in img.T][0], 6)
    print(f'  g_P maps block (J=+i, G6,G4={key}) to (J={jj}, G6={g6}, G4={g4})')
# kinetic forms
Cm_ = prod(['x1', 'x2', 'x3', 's1', 's2', 's3', 's4'])
Cp_ = prod(['t'] + [f'v{i}' for i in range(1, 7)])
for nm, C in (('C_-', Cm_), ('C_+', Cp_)):
    inv = all(np.allclose(C @ G[l1] @ G[l2], -(G[l1] @ G[l2]).T @ C) for l1, l2 in itertools.combinations(labels, 2))
    asym = all(np.allclose(res(C @ G[l]), -res(C @ G[l]).T) for l in ['t', 'x1', 'x2', 'x3'])
    print(f'{nm}: invariant (C Gamma_AB = -Gamma_AB^T C for all 91): {inv}; C Gamma^a antisymmetric on S+ (a in plane): {asym}')
Pdiag = {'t': 1, 'x1': -1, 'x2': -1, 'x3': -1}
for l in ['t', 'x1', 'x2', 'x3']:
    K = res(Cm_ @ J @ (eta[l] * G[l]) @ G4)
    Kt = res(gP).T @ K @ res(gP)
    print(f'  K^{l} = C_- J Gamma^{l} Gamma_(4) on S+: symmetric {np.allclose(K, K.T)}; parity-even {np.allclose(Kt, Pdiag[l] * K)}')
K0 = res(Cm_ @ J @ G['t'] @ G4); ev = np.linalg.eigvalsh((K0 + K0.T) / 2)
print('  K^0 signature (+,-):', int((ev > 1e-9).sum()), int((ev < -1e-9).sum()), '; K^0 proportional to identity:', np.allclose(K0, K0[0, 0] * np.eye(64)))
K0b = res(Cm_ @ J @ G['t']); print('  C_- J Gamma^0 symmetric on S+:', np.allclose(K0b, K0b.T), end='; ')
ev2 = np.linalg.eigvalsh((K0b + K0b.T) / 2); print('signature', int((ev2 > 1e-9).sum()), int((ev2 < -1e-9).sum()))
# Lorentz covariance of K^a and invariance under compact so(6)+so(4); non-invariance under so(6,4) boosts
Ka = {l: res(Cm_ @ J @ (eta[l] * G[l]) @ G4) for l in ['t', 'x1', 'x2', 'x3']}
def var(Xgen):
    Xr = res(Xgen)
    return max(np.max(np.abs(Xr.T @ Ka[l] + Ka[l] @ Xr)) for l in Ka)
print('  invariance of all K^a under so(6) and so(4) (max |X^T K + K X|):', max(var(biv(f'v{i}', f'v{j}')) for i in range(1, 7) for j in range(i + 1, 7)),
      max(var(biv(p, q)) for p, q in itertools.combinations(['s1', 's2', 's3', 's4'], 2)))
print('  under so(6,4) boosts (v_i s_j): max', max(var(biv(f'v{i}', f's{j}')) for i in range(1, 7) for j in range(1, 5)), '(nonzero: needs the majorant Phi)')
# Lorentz: X^T K^a + K^a X = -(Lambda K)^a  -> check the boost t-x1 rotates K^t into K^x1
Xr = res(biv('t', 'x1'))
lhs = Xr.T @ Ka['t'] + Ka['t'] @ Xr
print('  Lorentz covariance: X_(t x1)^T K^t + K^t X_(t x1) proportional to K^x1:',
      np.allclose(lhs, (np.sum(lhs * Ka['x1']) / np.sum(Ka['x1'] * Ka['x1'])) * Ka['x1']))
