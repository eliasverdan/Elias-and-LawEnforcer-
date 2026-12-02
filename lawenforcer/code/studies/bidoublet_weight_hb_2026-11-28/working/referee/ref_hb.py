"""Referee check of Scoping HB (independent construction; one process, threads = 1).
R1  DeWitt form: compact symmetry vs lambda, against the Frobenius (observer) majorant AND against G's own Cartan
    majorant (to see what "lambda is used up" means).
R2  Cl(10) built as Cl(6) x Cl(4) (different from HB's construction); chiral 16 split L/R by the so(4) chirality.
    Sym^2(16) = 10 + 126 from the rank-1 bilinear map. Norm identities for ranks 1, 5, 9 and Clifford completeness.
    => the uniform exterior-algebra (Clifford trace) norm gives pF/lN = 1; HB's 1/4 = Lambda^1 alone vs all of Lambda^5.
R3  PS content of the 10 and 126 (Phi, T10, Sigma, Delta, T126) and the mapping identity with kinetic constants.
R4  diag(1,i) convention: which pieces move.
R5  PQ at the portal edge: untied e Q126 P10 forbidden for every b >= 0 (not only b = 0); tied e~ s P10 needs
    |e~|^2 <= b, so b = 0 (B1) kills it.
R6  Look-elsewhere: density of the scan's ratio list vs HB's list.
"""
import os
for v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[v] = '1'
import sys, itertools, math
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rng = np.random.default_rng(7)
np.set_printoptions(precision=5, suppress=True, linewidth=140)

print('R1: DeWitt form on Sym^2 R^(3,1)')
eta4 = np.diag([1., -1, -1, -1])
basis = []
for i in range(4):
    for j in range(i, 4):
        M = np.zeros((4, 4))
        if i == j: M[i, i] = 1
        else: M[i, j] = M[j, i] = 2 ** -0.5
        basis.append(M)
def G_of(lam):
    return np.array([[np.trace(eta4 @ A @ eta4 @ B) + lam * np.trace(eta4 @ A) * np.trace(eta4 @ B) for B in basis] for A in basis])
def compact_dim(G, M):
    # dim {X : X^T G + G X = 0, X^T M + M X = 0}
    rows = []
    for k in range(100):
        X = np.zeros(100); X[k] = 1; X = X.reshape(10, 10)
        rows.append(np.concatenate([(X.T @ G + G @ X).ravel(), (X.T @ M + M @ X).ravel()]))
    A = np.array(rows)
    s = np.linalg.svd(A, compute_uv=False)
    return int((s < 1e-9 * s.max()).sum())
for lam in (-1.0, -0.75, -0.5, -0.4, -0.3):
    G = G_of(lam)
    w, U = np.linalg.eigh(G)
    Mcart = U @ np.diag(np.abs(w)) @ U.T          # G's own Cartan majorant |G|
    print(f'  lam {lam:+.2f}: eig {np.round(w, 3)}; dim compact vs Frobenius majorant {compact_dim(G, np.eye(10))};'
          f' vs |G| (Cartan) majorant {compact_dim(G, Mcart)}')
print('  -> with G\'s own Cartan majorant the compact algebra is so(6)+so(4) (21) for every lambda < -1/4; the value -1/2'
      ' is special only relative to the Frobenius/observer majorant.')

print('\nR2: Cl(10) = Cl(6) x Cl(4)')
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex); I2 = np.eye(2)
def kr(*m):
    o = np.eye(1, dtype=complex)
    for x in m: o = np.kron(o, x)
    return o
g6 = [kr(s1, I2, I2), kr(s2, I2, I2), kr(s3, s1, I2), kr(s3, s2, I2), kr(s3, s3, s1), kr(s3, s3, s2)]
g7 = 1j ** 3 * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
g4 = [kr(s1, I2), kr(s2, I2), kr(s3, s1), kr(s3, s2)]
g5 = g4[0] @ g4[1] @ g4[2] @ g4[3]
assert np.allclose(g7 @ g7, np.eye(8)) and np.allclose(g5 @ g5, np.eye(4))
Gm = [np.kron(g, np.eye(4)) for g in g6] + [np.kron(g7, g) for g in g4]
for a in range(10):
    for b in range(10):
        assert np.allclose(Gm[a] @ Gm[b] + Gm[b] @ Gm[a], 2 * (a == b) * np.eye(32))
G11 = np.kron(g7, g5)                           # chirality, commutes with so(10)
hso4 = np.kron(np.eye(8), g5)                   # so(4) chirality: + on (4,2,1), - on (4b,1,2) inside G11 = +1
# chiral 16 basis: G11 = +1, sorted by hso4
w11, U11 = np.linalg.eigh(G11); P = U11[:, w11 > 0]
hh = P.conj().T @ hso4 @ P; wh, Uh = np.linalg.eigh(hh); Uh = Uh[:, np.argsort(-wh)]
W = P @ Uh                                       # 32x16; first 8 L, last 8 R
h = np.diag(np.sign(np.sort(wh)[::-1])).real
eta = np.array([1.] * 6 + [-1.] * 4)
EL = [Gm[a] if eta[a] > 0 else 1j * Gm[a] for a in range(10)]
# check h is the Spin(6,4)-invariant Hermitian form: X^dag h + h X = 0 for X = (1/2) EL_a EL_b on the 16
gens = [W.conj().T @ (0.5 * EL[a] @ EL[b]) @ W for a in range(10) for b in range(a + 1, 10)]
print('  h invariant under spin(6,4) on the 16:', max(np.abs(X.conj().T @ h + h @ X).max() for X in gens) < 1e-12)
# charge conjugation
def findC():
    for sgn in (1, -1):
        for subset in ([a for a in range(10) if np.allclose(Gm[a].T, Gm[a])], [a for a in range(10) if np.allclose(Gm[a].T, -Gm[a])]):
            C = np.eye(32, dtype=complex)
            for a in subset: C = C @ Gm[a]
            if all(np.allclose(C @ Gm[a] @ np.linalg.inv(C), sgn * Gm[a].T) for a in range(10)):
                B = W.T @ C @ Gm[0] @ W
                if np.linalg.norm(B) > 1e-6 and np.allclose(B, B.T):
                    return C
    raise RuntimeError
C = findC(); C = C / abs(np.linalg.det(C)) ** (1 / 32)
print('  C unitary:', np.allclose(C @ C.conj().T, np.eye(32)))
# Sym^2(16) orthonormal basis
idx = [(i, j) for i in range(16) for j in range(i, 16)]
SB = []
for i, j in idx:
    M = np.zeros((16, 16), complex)
    if i == j: M[i, i] = 1
    else: M[i, j] = M[j, i] = 2 ** -0.5
    SB.append(M)
SB = np.array(SB)
def gp(ix, L=False):
    M = np.eye(32, dtype=complex)
    for a in ix: M = M @ (EL[a] if L else Gm[a])
    return M
def lin(sets, L=False):
    Bs = [W.T @ C @ gp(A, L) @ W for A in sets]
    return np.array([[np.sum(B.T * Sk) for Sk in SB] for B in Bs])   # Tr(B S_k)
sym_ranks = []
Lk = {}
for k in range(11):
    sets = list(itertools.combinations(range(10), k))
    Bs = [W.T @ C @ gp(A) @ W for A in sets]
    symm = all(np.allclose(B, B.T, atol=1e-10) for B in Bs)
    Lk[k] = lin(sets)
    if symm and np.abs(Lk[k]).max() > 1e-10: sym_ranks.append(k)
print('  ranks with symmetric, nonzero chiral blocks:', sym_ranks)
tot = sum(Lk[k].conj().T @ Lk[k] for k in range(11))
print('  Clifford completeness on Sym^2(16): sum over ALL ranks of |Tr(B_A S)|^2 = c |S|^2, c =',
      np.round(np.linalg.eigvalsh(tot).min(), 8), np.round(np.linalg.eigvalsh(tot).max(), 8))
L1 = Lk[1]; P10 = L1.conj().T @ np.linalg.inv(L1 @ L1.conj().T) @ L1; P126 = np.eye(136) - P10
print('  dims: 10 ->', round(np.trace(P10).real), ' 126 ->', round(np.trace(P126).real))
def const_on(Mq, Pr):
    ev = np.linalg.eigvalsh(Pr @ Mq @ Pr); ev = ev[np.abs(ev) > 1e-9]
    return np.round(ev.min(), 8), np.round(ev.max(), 8), len(ev)
print('  rank 1 sum on the 10 :', const_on(L1.conj().T @ L1, P10), '; on the 126:', np.abs(L1 @ P126).max() < 1e-10)
print('  rank 9 sum on the 10 :', const_on(Lk[9].conj().T @ Lk[9], P10), '; vanishes on 126:', np.abs(Lk[9] @ P126).max() < 1e-10)
print('  rank 5 (252) on 126  :', const_on(Lk[5].conj().T @ Lk[5], P126), '; vanishes on 10:', np.abs(Lk[5] @ P10).max() < 1e-10)
r1 = const_on(L1.conj().T @ L1, P10)[0]; r9 = const_on(Lk[9].conj().T @ Lk[9], P10)[0]; r5 = const_on(Lk[5].conj().T @ Lk[5], P126)[0]
print(f'  HB i-a (Lambda^1 for the 10, all of Lambda^5 for the 126): pF/lN = ({r1}/{r5})^2 = {(r1 / r5) ** 2:.4f}')
print(f'  uniform exterior algebra (Lambda^1+Lambda^9 for the 10, Lambda^5 for the 126): pF/lN = ({r1 + r9}/{r5})^2 = {((r1 + r9) / r5) ** 2:.4f}')
print(f'  uniform independent components (10 for the 10, 126 for the 126): pF/lN = ({r1}/{r5 / 2})^2 = {(r1 / (r5 / 2)) ** 2:.4f}')

print('\nR3: PS content and the mapping')
blk = np.array(['LL' if (i < 8 and j < 8) else ('RR' if (i >= 8 and j >= 8) else 'LR') for i, j in idx])
mLR = (blk == 'LR').astype(float); mD = 1 - mLR
PiLR = np.diag(mLR); PiD = np.diag(mD)
print('  P10 commutes with the LR / (LL+RR) split:', np.allclose(P10 @ PiLR, PiLR @ P10, atol=1e-10))
PPhi = PiLR @ P10; PT10 = PiD @ P10; PSig = PiLR @ P126; PD126 = PiD @ P126
print('  ranks Phi', round(np.trace(PPhi).real), 'T10', round(np.trace(PT10).real), 'Sigma', round(np.trace(PSig).real),
      '(LL+RR)&126', round(np.trace(PD126).real), '(= Delta_L + Delta_R 60 + T126 6)')
# so(6)+so(4) Casimir split of (LL+RR)&126: sextet vs decuplets via the so(6) Casimir on Sym^2
k6 = [W.conj().T @ (0.5 * Gm[a] @ Gm[b]) @ W for a in range(6) for b in range(a + 1, 6)]
def rep(X): return np.array([[np.sum(SBk.conj() * (X @ SBl + SBl @ X.T)) for SBl in SB] for SBk in SB])
Cas6 = -sum(rep(X) @ rep(X) for X in k6)
evc = np.linalg.eigvalsh(PD126 @ Cas6 @ PD126)
vals, cnts = np.unique(np.round(evc, 6), return_counts=True)
print('  so(6) Casimir on (LL+RR)&126:', dict(zip(vals, cnts)), ' on T10:', dict(zip(*np.unique(np.round(np.linalg.eigvalsh(PT10 @ Cas6 @ PT10), 6), return_counts=True))))
# mapping identity with kinetic constants, random numbers
csext = sorted(set(np.round(np.linalg.eigvalsh(PT10 @ Cas6 @ PT10), 6)))[-1]
w6, U6 = np.linalg.eigh(PD126 @ Cas6 @ PD126)
PT126 = U6[:, np.isclose(w6, csext, atol=1e-6)] @ U6[:, np.isclose(w6, csext, atol=1e-6)].conj().T
PDel = PD126 - PT126
ok = True
for _ in range(5):
    a, lam, Z10, Z126, s = rng.uniform(0.1, 2, 5)
    x = rng.normal(size=136) + 1j * rng.normal(size=136)
    q = lambda Pm: (x.conj() @ Pm @ x).real
    F, T1, S_, A_, T2 = q(PPhi), q(PT10), q(PSig), q(PDel), q(PT126)
    V = a * ((F + T1) / Z10) ** 2 + lam * ((S_ + A_ + T2) / Z126) ** 2 + 2 * s * math.sqrt(a * lam) * (F + T1) * (S_ + A_ + T2) / (Z10 * Z126)
    lN = lam / Z126 ** 2; pF = a / Z10 ** 2; pS = lN
    Vr = (math.sqrt(lN) * (A_ + T2) + math.sqrt(pS) * S_) ** 2 + pF * (F + T1) ** 2 + 2 * s * math.sqrt(pF) * (F + T1) * (math.sqrt(lN) * (A_ + T2) + math.sqrt(pS) * S_)
    ok &= np.isclose(V, Vr, rtol=1e-12) and np.isclose(pF / lN, (a / lam) * (Z126 / Z10) ** 2)
print('  (sqrt a N10/Z10 + ...)^2 = record form with pS = lN, sAS = 1, sAF = sFS = s, pF/lN = (a/lam)(Z126/Z10)^2:', ok)

print('\nR4: real-fibre forms and the diag(1,i) convention')
D = np.array([h[i, i] * h[j, j] for i, j in idx])
Mtot = np.diag(D).astype(complex)               # Tr(S h Sbar h) in the SB basis
# invariance of Tr(S h Sbar h) under spin(6,4)
gens_rep = [rep(X) for X in gens[:12]]
print('  Tr(S h Sbar h) invariant (sample of generators):', max(np.abs(R.conj().T @ Mtot + Mtot @ R).max() for R in gens_rep) < 1e-10)
M10 = Mtot @ P10; M126 = Mtot @ P126
print('  M10 Hermitian (10 and 126 Mtot-orthogonal):', np.allclose(M10, M10.conj().T, atol=1e-10))
Rr = np.array([1 if b == 'LL' else (-1 if b == 'RR' else 1j) for b in blk])
imgB10 = np.diag(Rr) @ M10 @ np.diag(Rr)
print('  diag(1,i) image of Q10 = Phi + T126 projector:', np.allclose(imgB10, PPhi + PT126, atol=1e-9),
      '; hbar Sbar h image = Phi + T10:', np.allclose(np.diag(D) @ M10, PPhi + PT10, atol=1e-9))
print('  real fibre: Q10 = |T10|^2 - F:', np.allclose(M10, PT10 - PPhi, atol=1e-9))

print('\nR5: PQ terms at the portal edge c = 2 sqrt(a lam)')
L1L = lin([(a,) for a in range(10)], L=True)
beta = L1L.T @ np.diag(eta) @ L1L                # P10(v) = v^T beta v
print('  P10 invariant:', max(np.abs(R.T @ beta + beta @ R).max() for R in gens_rep) < 1e-10)
a, lam = 0.3, 1.0
U10 = np.linalg.eigh(P10)[1][:, -10:]; U126 = np.linalg.eigh(P126)[1][:, -126:]
Hof = L1L @ U10                                  # 10x10 map from 10-coefficients to H_a (Lorentzian)
def from_H(Hv): return U10 @ np.linalg.solve(Hof, Hv)
for b in (0.0, 0.5, 2.0):
    worst = 0
    for eps in (1e-1, 1e-2, 1e-3):
        Hv = np.zeros(10, complex); Hv[0] = 1; Hv[1] = 1j * math.sqrt(1 - eps)   # P10 = eps, Q10 > 0
        x10 = from_H(Hv)
        q10 = (x10.conj() @ M10 @ x10).real; p = x10 @ beta @ x10
        # a 126 vector with Q126 < 0, scaled to the null set sqrt(a) q10 + sqrt(lam) q126 = 0
        for _ in range(50):
            y = U126 @ (rng.normal(size=126) + 1j * rng.normal(size=126)); qy = (y.conj() @ M126 @ y).real
            if qy < 0: break
        y *= math.sqrt(math.sqrt(a) * q10 / (math.sqrt(lam) * (-qy)))
        v = x10 + y
        q10v = (v.conj() @ M10 @ v).real; q126v = (v.conj() @ M126 @ v).real; pv = v @ beta @ v
        sv = math.sqrt(a) * q10v + math.sqrt(lam) * q126v
        e = 0.05 * np.exp(1j * (math.pi - np.angle(q126v * pv)))
        V = sv ** 2 + b * abs(pv) ** 2 + 2 * (e * q126v * pv).real
        worst = min(worst, V)
    print(f'  b = {b}: untied 0.05 Q126 P10 at the edge, min V on null points with small P10 = {worst:.3e} (<0: {worst < 0})')
print('  tied e~ s P10: V = s^2 + b|P|^2 + 2Re(e~ s P) >= (1 - |e~|^2/b) s^2, bounded iff |e~|^2 <= b; b = 0 forces e~ = 0.')
print('  (proof for b = 0: S -> exp(i th) S leaves s fixed and rotates P10 by exp(2 i th); pick th so the cross term is')
print('   -2|e~ s P10|, then V < 0 wherever 0 < |s| < 2|e~ P10|; V is homogeneous of degree 4, hence unbounded below.)')

print('\nR6: look-elsewhere densities')
ints = [1, 2, 3, 4, 5, 6, 9, 10, 16, 21, 24, 45]   # illustrative integer list of the scan's size class
items = [0.25, 1, (1 / 240) ** 2, 4, 1, 1, 0.1296, 0.36, 1, 7.716, 2.778, 1, 0.5, 0.25, 1, 1, 0.5, 0.25, 0.25, 0.0625, 1 / 3, 1 / 3,
         1, (10 / 126) ** 2, 10 / 126, (10 / 126) ** 0.5, 1 / 35, (1 / 35) ** 0.5, 0.4, 0.16, 0.84, 0.7056, 0.2304, 1, 1]
assert len(items) == 35
lo, hi = 0.225, 0.315
inband = [v for v in items if 0.1 <= v <= 10 and abs(v - 1) > 1e-12]
dist = sorted(set(round(v, 8) for v in inband))
dens_e = len(inband) / math.log(100); dens_d = len(dist) / math.log(100)
wid = math.log(hi / lo)
print(f'  HB list: {len(inband)} non-unit entries ({len(dist)} distinct) in [0.1, 10]; density {dens_e:.2f} ({dens_d:.2f}) per unit log')
print(f'  expected entries in F1 for a list of HB\'s density: {dens_e * wid:.2f} (distinct {dens_d * wid:.2f}); observed 6 entries, '
      f'{len(set(round(v, 8) for v in items if lo <= v <= hi))} distinct')
scan_d = 0.41 / 0.0199                        # values per unit log implied by 0.41 hits per +-1 % target
print(f'  the scan\'s 0.41 per +-1 % implies {scan_d:.1f} values per unit log ({scan_d * math.log(100):.0f} in [0.1,10]);'
      f' HB scaled that rate, i.e. assumed a list {scan_d / dens_d:.1f}x denser (distinct) than its own')
from math import exp
lamP = dens_d * wid
print(f'  Poisson P(>= 3 distinct values in F1 | mean {lamP:.2f}) = {1 - sum(exp(-lamP) * lamP ** k / math.factorial(k) for k in range(3)):.3f}')
print('done')
