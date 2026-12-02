"""W2 step 1 (kinematics) and the quadratic-level kinetic signs of the action class (protocol W2, frozen c55c8170).
Real Cl(7,7) = M_128(R) as the graded tensor power of Cl(1,1) (real 2x2 blocks).
Directions: plane e0 (+), e1..e3 (-); V+ v1..v6 (+); V- s1..s3 (shifts), s4 (conformal) (-). eta = diag(+,-,-,-,+x6,-x4).
"""
import sys, itertools, json
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
out = {}
s1 = np.array([[0., 1.], [1., 0.]]); ep = np.array([[0., 1.], [-1., 0.]]); s3 = np.diag([1., -1.]); I2 = np.eye(2)
def kron(ms):
    r = np.array([[1.]])
    for m in ms: r = np.kron(r, m)
    return r
pos, neg = [], []
for k in range(7):
    pos.append(kron([s3] * k + [s1] + [I2] * (6 - k)))
    neg.append(kron([s3] * k + [ep] + [I2] * (6 - k)))
# assign: plane time = pos[0]; V+ = pos[1..6]; plane space = neg[0..2]; V- = neg[3..6]
G = [pos[0], neg[0], neg[1], neg[2]] + pos[1:7] + neg[3:7]
eta = np.array([1, -1, -1, -1] + [1] * 6 + [-1] * 4, float)
for a in range(14):
    for b in range(14):
        assert np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * eta[a] * (a == b) * np.eye(128))
Gstar = np.eye(128)
for g in G: Gstar = Gstar @ g
print('(c) Gamma_*^2 = +1:', np.allclose(Gstar @ Gstar, np.eye(128)), '; real:', np.isrealobj(Gstar), '; trace', np.trace(Gstar))
w, U = np.linalg.eigh(0.5 * (Gstar + Gstar.T)) if np.allclose(Gstar, Gstar.T) else (None, None)
# Gamma_* need not be symmetric; use eig
w, U = np.linalg.eig(Gstar)
Splus = np.real(U[:, np.abs(w - 1) < 1e-8]); Splus, _ = np.linalg.qr(Splus)
print('    real Weyl space S+ dimension:', Splus.shape[1])
def restrict(Mx):
    return Splus.T @ Mx @ Splus
J = G[0] @ G[1] @ G[2] @ G[3]                       # plane volume element
G6 = G[4] @ G[5] @ G[6] @ G[7] @ G[8] @ G[9]        # V+ volume element (colour chirality)
G4 = G[10] @ G[11] @ G[12] @ G[13]                  # V- volume element (weak chirality)
for nm, Mx in (('J', J), ('Gamma_(6)', G6), ('Gamma_(4)', G4)):
    print(f'    {nm}: squares to', np.round((Mx @ Mx)[0, 0], 6), '; commutes with Gamma_*:', np.allclose(Mx @ Gstar, Gstar @ Mx))
Jr = restrict(J); G6r = restrict(G6); G4r = restrict(G4)
# complexify S+ with J as i: eigenspaces of J (eigenvalues +-i)
wJ, UJ = np.linalg.eig(Jr)
Pp = UJ[:, np.abs(wJ - 1j) < 1e-8]                  # J = +i (32 complex)
Pp, _ = np.linalg.qr(Pp)
A6 = Pp.conj().T @ G6r @ Pp; A4 = Pp.conj().T @ G4r @ Pp
wj, Vj = np.linalg.eig(A6 + 10 * A4)
pairs = {}
for k in range(len(wj)):
    v = Vj[:, k]; v = v / np.linalg.norm(v)
    a = np.round(v.conj() @ A6 @ v, 6); b = np.round(v.conj() @ A4 @ v, 6)
    pairs[(complex(a), complex(b))] = pairs.get((complex(a), complex(b)), 0) + 1
print('(c) on J = +i (32 complex): joint (Gamma_(6), Gamma_(4)) multiplicities:', pairs)
out['c_pairs'] = {str(k): v for k, v in pairs.items()}
# Lorentz content on S+: Casimirs of the complexified so(1,3) with J as i
def biv(a, b): return 0.5 * G[a] @ G[b]
Jk = [biv(2, 3), biv(3, 1), biv(1, 2)]; Kk = [biv(0, 1), biv(0, 2), biv(0, 3)]
Jkr = [Pp.conj().T @ restrict(x) @ Pp for x in Jk]; Kkr = [Pp.conj().T @ restrict(x) @ Pp for x in Kk]
CA = -sum((a + 1j * b) @ (a + 1j * b) for a, b in zip(Jkr, Kkr)) / 4
CB = -sum((a - 1j * b) @ (a - 1j * b) for a, b in zip(Jkr, Kkr)) / 4
print('    Lorentz Casimirs on J = +i space: C_A eigenvalues', sorted(set(np.round(np.real(np.linalg.eigvals(CA)), 6))),
      'C_B eigenvalues', sorted(set(np.round(np.real(np.linalg.eigvals(CB)), 6))))
# SU(4) and SU(2) Casimirs on J = +i
so6 = [biv(a, b) for a in range(4, 10) for b in range(a + 1, 10)]
so4 = [biv(a, b) for a in range(10, 14) for b in range(a + 1, 14)]
C6 = -sum((Pp.conj().T @ restrict(x) @ Pp) @ (Pp.conj().T @ restrict(x) @ Pp) for x in so6)
C4 = -sum((Pp.conj().T @ restrict(x) @ Pp) @ (Pp.conj().T @ restrict(x) @ Pp) for x in so4)
print('    so(6) Casimir eigenvalues (spinor 4: 15/4 in this normalisation):', sorted(set(np.round(np.real(np.linalg.eigvals(C6)), 6))),
      '; so(4):', sorted(set(np.round(np.real(np.linalg.eigvals(C4)), 6))))
# (a) stabiliser of the plane in so(7,7)
basis = []
for a in range(14):
    for b in range(a + 1, 14):
        X = np.zeros((14, 14)); X[a, b] = 1.0; X[b, a] = -eta[a] * eta[b]
        basis.append(X)
for X in basis:
    assert np.allclose(X.T @ np.diag(eta) + np.diag(eta) @ X, 0)
plane = list(range(4)); comp = list(range(4, 14))
stab = [X for X in basis if np.allclose(X[np.ix_(comp, plane)], 0) and np.allclose(X[np.ix_(plane, comp)], 0)]
print('(a) dim so(7,7) =', len(basis), '; stabiliser of the plane (block-diagonal) dim =', len(stab), '= 6 + 45')
# (d) lift of the frame part of P: reflections in e1,e2,e3 (plane space) and s1,s2,s3 (shifts) -> product of 6 gammas
gP = G[1] @ G[2] @ G[3] @ G[10] @ G[11] @ G[12]
FP = np.diag([1, -1, -1, -1] + [1] * 6 + [-1, -1, -1, 1]).astype(float)
ok = all(np.allclose(gP @ G[a] @ np.linalg.inv(gP), sum(FP[b, a] * G[b] for b in range(14))) for a in range(14))
print('(d) g_P = Gamma_e1 e2 e3 s1 s2 s3 implements the frame part of P on vectors:', ok)
print('    g_P commutes with Gamma_*:', np.allclose(gP @ Gstar, Gstar @ gP), '; anticommutes with J:', np.allclose(gP @ J, -J @ gP),
      '; commutes with Gamma_(6):', np.allclose(gP @ G6, G6 @ gP), '; anticommutes with Gamma_(4):', np.allclose(gP @ G4, -G4 @ gP))
# fermion kinetic forms on S+: C_- = product of the 7 negative gammas; K^a = C_- J Gamma^a Gamma_(4)
Cm = G[1] @ G[2] @ G[3] @ G[10] @ G[11] @ G[12] @ G[13]
for a in range(4):
    K = restrict(Cm @ J @ G[a] @ G4)
    Kt = restrict(gP).T @ K @ restrict(gP)
    print(f'    a={a}: K^a symmetric on S+: {np.allclose(K, K.T)}; g_P^T K^a g_P = P^a_a K^a (parity-even): {np.allclose(Kt, FP[a, a] * K)}')
K0 = restrict(Cm @ J @ G[0] @ G4); ev = np.linalg.eigvalsh(0.5 * (K0 + K0.T))
print('    canonical form K^0 = C_- J Gamma^0 Gamma_(4) on S+: signature (+, -) =', int((ev > 1e-9).sum()), int((ev < -1e-9).sum()))
K0b = restrict(Cm @ J @ G[0]); ev2 = np.linalg.eigvalsh(0.5 * (K0b + K0b.T))
print('    without Gamma_(4) (invariant-type C_- J Gamma^0): signature', int((ev2 > 1e-9).sum()), int((ev2 < -1e-9).sum()))
# (b) central elements: -1 of Spin(1,3) and c = -1 of Spin(6,4) are both -1 in Cl(7,7); on the adjoint +1
print('(b) on the spinor: -1 acts as -1; on the 91 (adjoint, X -> g X g^-1): -1 acts as +1 (trivially)')
# kinetic signs of T1 for the 91 generators: k(X) = alpha tr(XX) + beta tr(X Phi X Phi), Phi = diag(a 1_4, b 1_6, c 1_4)
def classify(X):
    blocks = {'so(1,3)': (plane, plane), 'so(6)': (range(4, 10), range(4, 10)), 'so(4)': (range(10, 14), range(10, 14)),
              'boost(6,4)': (range(4, 10), range(10, 14)), 'plane-V+': (plane, range(4, 10)), 'plane-V-': (plane, range(10, 14))}
    for nm, (r, cidx) in blocks.items():
        if np.abs(X[np.ix_(list(r), list(cidx))]).max() > 0 or np.abs(X[np.ix_(list(cidx), list(r))]).max() > 0:
            return nm
def signs(alpha, beta, a, b, c):
    Phi = np.diag([a] * 4 + [b] * 6 + [c] * 4)
    res = {}
    for X in basis:
        k = alpha * np.trace(X @ X) + beta * np.trace(X @ Phi @ X @ Phi)
        nm = classify(X)
        res.setdefault(nm, []).append(np.sign(np.round(k, 12)))
    return {nm: (int(sum(1 for s in v if s > 0)), int(sum(1 for s in v if s < 0)), int(sum(1 for s in v if s == 0))) for nm, v in res.items()}
print('(T1) signs of k(X) = alpha tr(XX) + beta tr(X Phi X Phi) per block, as (+, -, 0); health = all of so(6)+so(4)+boosts negative:')
for (al, be, a, b, c) in [(1, 0, 0, 0, 0), (0.5, 1, -0.5, 1, -1), (-0.2, 1, -0.5, 1, -1), (0.5, 1, 0.25, 1, -1.75), (0.5, 1, -1.75, 1, 1.0)]:
    print(f'   alpha={al}, beta={be}, Phi=diag({a},{b},{c}):', signs(al, be, a, b, c))
json.dump(out, open('w2_kinematics_output.json', 'w'), indent=1)
