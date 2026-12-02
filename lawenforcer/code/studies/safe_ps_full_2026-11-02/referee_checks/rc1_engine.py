"""rc1_engine.py -- referee check 1 (brief items 1, 2): own MV engine.

(i)   Standard Model control with the referee's engine (b0, b1, top beta, top two-loop gauge coefficients).
(ii)  Exact b0, b1 for B0, BSr, BSc, 'no LR partner', product form, from the referee's own Casimir table.
(iii) b0, b1 from the referee's explicit (randomised-basis) generators for B0, BSr, BSc.
(iv)  B0 with three families: own Clebsch tensors; random flavour matrices; own explicit MV beta projected on the
      structures, versus the project's FamilyRGE.beta and explicit engine (imported ONLY here, for the comparison).
(v)   Lemma P's contraction identity and (B1)-(B4) on the referee's own random tensors (B0, BSc).
Run:  python -u rc1_engine.py > rc1_engine_out.txt   (rc1_engine_output.txt: an aborted first attempt)
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import pathlib
import sys
import time
from fractions import Fraction as Fr

import numpy as np

import rc_lib as L

T0 = time.time()
rng = np.random.default_rng(777)
print('rc1_engine.py  numpy', np.__version__)

# ------------------------------------------------------------------------------------------- (i) SM control
print('\n(i) Standard Model with the referee engine')
T3 = [np.kron(np.eye(1), t) for t in []]
lam = []
# Gell-Mann / 2 for SU(3)
gm = np.zeros((8, 3, 3), complex)
gm[0][0, 1] = gm[0][1, 0] = 1
gm[1][0, 1] = -1j; gm[1][1, 0] = 1j
gm[2][0, 0] = 1; gm[2][1, 1] = -1
gm[3][0, 2] = gm[3][2, 0] = 1
gm[4][0, 2] = -1j; gm[4][2, 0] = 1j
gm[5][1, 2] = gm[5][2, 1] = 1
gm[6][1, 2] = -1j; gm[6][2, 1] = 1j
gm[7] = np.diag([1, 1, -2]) / np.sqrt(3)
T3 = [g / 2 for g in gm]
S2 = L.spin_gens(2)
fields = [('Q', 3, 2, Fr(1, 6)), ('uc', -3, 1, Fr(-2, 3)), ('dc', -3, 1, Fr(1, 3)), ('L', 1, 2, Fr(-1, 2)),
          ('ec', 1, 1, Fr(1))]
blocks = []
for fam in range(3):
    for name, c3, d2, Y in fields:
        g3 = T3 if c3 == 3 else ([-t.conj() for t in T3] if c3 == -3 else [np.zeros((1, 1), complex)] * 8)
        g2 = S2 if d2 == 2 else [np.zeros((1, 1), complex)] * 3
        n3, n2 = g3[0].shape[0], g2[0].shape[0]
        blocks.append((name, fam, n3, n2, {'1': [np.sqrt(3 / 5) * float(Y) * np.eye(n3 * n2)],
                                           '2': [np.kron(np.eye(n3), t) for t in g2],
                                           '3': [np.kron(t, np.eye(n2)) for t in g3]}))
off, o = {}, 0
for name, fam, n3, n2, g in blocks:
    off[(name, fam)] = o
    o += n3 * n2
nF = o


def blockdiag(mats):
    n = sum(m.shape[0] for m in mats)
    M = np.zeros((n, n), complex)
    i = 0
    for m in mats:
        M[i:i + m.shape[0], i:i + m.shape[0]] = m
        i += m.shape[0]
    return M


TF = {f: [blockdiag([b[4][f][A] for b in blocks]) for A in range({'1': 1, '2': 3, '3': 8}[f])] for f in '123'}
# Higgs doublet H (hypercharge 1/2), complex, real components via the referee's realification
hg = {'1': [np.sqrt(3 / 5) * 0.5 * np.eye(2, dtype=complex)], '2': S2, '3': [np.zeros((2, 2), complex)] * 8}


def realify(t):
    n = t.shape[0]
    M = np.zeros((2 * n, 2 * n))
    for k in range(2 * n):
        v = np.zeros(2 * n); v[k] = 1
        phi = (v[:n] + 1j * v[n:]) / np.sqrt(2)
        d = -1j * (t @ phi)
        M[:n, k], M[n:, k] = np.sqrt(2) * d.real, np.sqrt(2) * d.imag
    return 1j * M


TS = {f: [realify(t) for t in hg[f]] for f in '123'}
CAsm = {'1': 0.0, '2': 2.0, '3': 3.0}
dGsm = {'1': 1, '2': 3, '3': 8}
C2F = {f: np.real(sum(t @ t for t in TF[f])) for f in '123'}
C2S = {f: np.real(sum(t @ t for t in TS[f])) for f in '123'}
b0, b1 = {}, {}
for f in '123':
    d = dGsm[f]
    b0[f] = 11 / 3 * CAsm[f] - 2 / 3 * np.trace(C2F[f]) / d - 1 / 6 * np.trace(C2S[f]) / d
    for g in '123':
        v = -2 * np.trace(C2F[f] @ C2F[g]) / d - 2 * np.trace(C2S[f] @ C2S[g]) / d
        if f == g:
            v += 34 / 3 * CAsm[f] ** 2 - 10 / 3 * CAsm[f] * np.trace(C2F[f]) / d - 1 / 3 * CAsm[f] * np.trace(C2S[f]) / d
        b1[(f, g)] = v
mv = [[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]]
print('  b0 =', [round(b0[f], 12) for f in '123'], ' expected (-41/10, 19/6, 7)')
print('  max |(-b1) - MV| =', max(abs(-b1[(f, g)] - mv[i][j]) for i, f in enumerate('123') for j, g in enumerate('123')))
# top Yukawa: L = -yt eps_{ab} Q^a H^b uc  (one structure; the overall convention only fixes the normalisation of yt)
Y = np.zeros((4, nF, nF), complex)
eps = np.array([[0, 1], [-1, 0]])
for c in range(3):
    for a in range(2):
        for b in range(2):
            i, j = off[('Q', 2)] + 2 * c + a, off[('uc', 2)] + c
            # H^b = (x_b + i y_b)/sqrt2: coefficient of x_b is eps/sqrt2, of y_b is i eps/sqrt2
            Y[b, i, j] += eps[a, b] / np.sqrt(2)
            Y[2 + b, i, j] += 1j * eps[a, b] / np.sqrt(2)
Y = Y + np.transpose(Y, (0, 2, 1))
alpha = {'1': 0.11, '2': 0.07, '3': 0.23}
yt = 0.83
B, Y2F, _ = L.beta_explicit(yt * Y, alpha, C2F)
byt = np.real(np.vdot(Y, B) / np.vdot(Y, Y))
exp = yt * (4.5 * yt ** 2 - 17 / 20 * alpha['1'] - 9 / 4 * alpha['2'] - 8 * alpha['3'])
print('  beta_yt rel dev =', abs(byt - exp) / abs(exp))
S = {f: np.real(np.trace(C2F[f] @ Y2F)) / dGsm[f] / yt ** 2 for f in '123'}
print('  top two-loop gauge coefficients S/yt^2 =', [round(S[f], 12) for f in '123'], ' expected (17/10, 3/2, 2)')

# ------------------------------------------------------------------------------------------- (ii) exact b
print('\n(ii) exact b0, b1 (referee Casimir table)')
fam = [(('4', 2, 1), 3), (('4b', 1, 2), 3)]
DR, DLs, PHI = (('10', 1, 3), 2), (('10b', 3, 1), 2), (('1', 2, 2), 2)
cases = {'B0': (fam, [DR, DLs, PHI]), 'BSr': (fam, [DR, DLs, PHI, (('15', 2, 2), 1)]),
         'BSc': (fam, [DR, DLs, PHI, (('15', 2, 2), 2)]), 'noLR': (fam, [DR, PHI]),
         'product': (fam, [(('4', 1, 2), 2), (('4', 2, 1), 2), PHI])}
EXB = {}
for name, (fe, sc) in cases.items():
    b0e, b1e = L.exact_b(fe, sc)
    EXB[name] = (b0e, b1e)
    print(f'  {name:8s} b0 = {[str(b0e[a]) for a in L.FACT]}  b1_R. = {[str(b1e[("R", b)]) for b in L.FACT]}'
          f'  b1_4. = {[str(b1e[("4", b)]) for b in L.FACT]}')
want = {'B0': (Fr(-584, 3), Fr(-765, 2), Fr(-3)), 'BSr': (Fr(-1363, 6), Fr(-1005, 2), Fr(-51, 2)),
        'BSc': (Fr(-779, 3), Fr(-1245, 2), Fr(-48))}
for b, w in want.items():
    b1e = EXB[b][1]
    got = (b1e[('R', 'R')], b1e[('R', '4')], b1e[('R', 'L')])
    print(f'  {b}: (b1_RR, b1_R4, b1_RL) = {tuple(str(x) for x in got)}  protocol 0.4 {tuple(str(x) for x in w)}'
          f'  {"AGREE" if got == w else "DIFFER"}')

# ------------------------------------------------------------------------------------------- (iii) numeric b
print('\n(iii) b0, b1 from explicit randomised-basis generators')
N0 = {('4', 2, 1): 3, ('4b', 1, 2): 3}
for name, sc in (('B0', ['DR', 'DL', 'Phi']), ('BSr', ['DR', 'DL', 'Phi', 'Sr']), ('BSc', ['DR', 'DL', 'Phi', 'Sc'])):
    M = L.Model(N0, sc, rng)
    b0n, b1n = M.b_numeric()
    b0e, b1e = EXB[name]
    d0 = max(abs(b0n[a] - float(b0e[a])) for a in L.FACT)
    d1 = max(abs(b1n[k] - float(b1e[k])) for k in b1e)
    print(f'  {name}: max |numeric - exact| b0 {d0:.1e}, b1 {d1:.1e}')

# ------------------------------------------------------------------------------------------- (iv) B0 Yukawa beta
print('\n(iv) B0, three families: referee Clebsches and MV beta versus the project engine')
M = L.Model(N0, ['DR', 'DL', 'Phi'], rng)
S_me = M.structures()
for st in S_me:
    fr, fs, sc = M.types[st['r']], M.types[st['s']], M.scal[st['mi']]
    print(f"  structure {sc.name:4s} {st['kind']:4s} pair {st['r']} {st['s']} sym {st['sym']}  norm "
          f"{np.linalg.norm(st['C']):.3f}  invariance residual {L.invariance_residual(fr, fs, sc, st['C']):.1e}")
# expected: DR holo (psiR, psiR) sym; DL holo (psiL, psiL) sym; Phi holo and anti on (psiL, psiR); nothing else
kL, kR = ('4', 2, 1), ('4b', 1, 2)
order = [('DR', 'holo', kR, kR), ('DL', 'holo', kL, kL), ('Phi', 'holo', kL, kR), ('Phi', 'anti', kL, kR)]
idx = []
for nm, kind, r, s in order:
    hits = [i for i, st in enumerate(S_me) if M.scal[st['mi']].name == nm and st['kind'] == kind and st['r'] == r
            and st['s'] == s]
    assert len(hits) == 1, (nm, kind, hits)
    idx.append(hits[0])
assert len(S_me) == 4
S_me = [S_me[i] for i in idx]

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / 'working'))
import spsf_engine as PE      # project modules, for the comparison only
import spsf_groups as PG
import spsf_rge as PR
pc = PG.Content('B0', {})
pS = PG.structures(pc)
pfr = PR.FamilyRGE(pc, pS)
pX = PE.Explicit(pc)
plabels = [(pc.mults[st['mi']].name, st['kind'], st['r'], st['s'], st['sym']) for st in pS]
print('  project structures:', plabels)
pmap = {'Delta_R': 'DR', 'Delta_L': 'DL', 'Phi': 'Phi'}
pidx = []
for nm, kind, r, s in order:
    pr = (r[0], (r[1] - 1), (r[2] - 1))
    ps = (s[0], (s[1] - 1), (s[2] - 1))
    hits = [i for i, st in enumerate(pS) if pmap[pc.mults[st['mi']].name] == nm and st['kind'] == kind and
            st['r'] == pr and st['s'] == ps]
    assert len(hits) == 1
    pidx.append(hits[0])
worst_fr, worst_ex, worst_cl = 0.0, 0.0, 0.0
for trial in range(4):
    F = []
    for nm, kind, r, s in order:
        Z = (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) / np.sqrt(2)
        if r == s:
            Z = 0.5 * (Z + Z.T)
        F.append(Z)
    alpha = dict(zip(L.FACT, rng.uniform(0.05, 1.0, 3)))
    Yme = M.assemble(S_me, F)
    Bme, _, _ = L.beta_explicit(Yme, alpha, M.C2F)
    dF_me = M.project(Bme, S_me)
    # closure: beta lies in the span of the structures
    rec = M.assemble(S_me, dF_me)
    worst_cl = max(worst_cl, np.abs(rec - Bme).max() / np.abs(Bme).max())
    Fp = [None] * len(pS)
    for q, i in enumerate(pidx):
        Fp[i] = F[q]
    dF_fr = pfr.beta(Fp, alpha)
    Yp = pX.assemble(pS, Fp)
    dF_ex = pX.project(PE.beta_Y(Yp, alpha, pX.gauge), pS)
    sc = max(np.abs(d).max() for d in dF_me)
    worst_fr = max(worst_fr, max(np.abs(dF_me[q] - dF_fr[i]).max() for q, i in enumerate(pidx)) / sc)
    worst_ex = max(worst_ex, max(np.abs(dF_me[q] - dF_ex[i]).max() for q, i in enumerate(pidx)) / sc)
    if trial == 0:
        print('  sample point: alpha =', {k: round(v, 4) for k, v in alpha.items()})
        print('    referee dF(Delta_R)[0,:] =', np.round(dF_me[0][0], 6))
        print('    project dF(Delta_R)[0,:] =', np.round(dF_fr[pidx[0]][0], 6))
        print('    referee dF(Phi holo)[1,:] =', np.round(dF_me[2][1], 6))
        print('    project dF(Phi holo)[1,:] =', np.round(dF_fr[pidx[2]][1], 6))
print(f'  max rel |referee - project FamilyRGE| = {worst_fr:.1e};  |referee - project explicit| = {worst_ex:.1e};'
      f'  closure of beta on the structures {worst_cl:.1e}')
# gauge two-loop Yukawa shift S_a: referee vs project weights
F = [((rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) / 2) for _ in order]
F[0] = 0.5 * (F[0] + F[0].T); F[1] = 0.5 * (F[1] + F[1].T)
Yme = M.assemble(S_me, F)
Y2F = np.einsum('aji,ajk->ik', Yme.conj(), Yme)
Sme = {a: np.real(np.trace(M.C2F[a] @ Y2F)) / L.DG[a] for a in L.FACT}
Fp = [None] * len(pS)
for q, i in enumerate(pidx):
    Fp[i] = F[q]
Spr = pfr.weights(Fp)[3]
print('  S_a referee', {a: round(Sme[a], 10) for a in L.FACT}, ' project', {a: round(Spr[a], 10) for a in L.FACT})

# ------------------------------------------------------------------------------------------- (v) Lemma P, bounds
print('\n(v) Lemma P identity and (B1)-(B4) on referee tensors')


def lemma_check(M, S, ntrial, rng, label):
    worst_id, worst_b, worst_schur = 0.0, -np.inf, 0.0
    msets = [range(M.soff[i], M.soff[i] + s.nreal) for i, s in enumerate(M.scal)]
    for trial in range(ntrial):
        F = []
        for st in S:
            Z = (rng.normal(size=(M.N[st['r']], M.N[st['s']])) + 1j * rng.normal(size=(M.N[st['r']], M.N[st['s']])))
            if st['r'] == st['s']:
                Z = 0.5 * (Z + st['sym'] * Z.T)
            F.append(Z / 3)
        alpha = dict(zip(L.FACT, rng.uniform(0.05, 1.0, 3)))
        Y = M.assemble(S, F)
        B, Y2F, Y2S = L.beta_explicit(Y, alpha, M.C2F)
        Yd = np.conj(np.transpose(Y, (0, 2, 1)))
        Ch = sum(alpha[f] * M.C2F[f] for f in L.FACT)
        Y2s = [np.einsum('aij,ajk->ik', Yd[list(r)], Y[list(r)]) for r in msets]
        for si, rs in enumerate(msets):
            rs = list(rs)
            lhs = sum(np.trace(Yd[a] @ B[a]) for a in rs)
            V = {}
            for tj, rt in enumerate(msets):
                V[tj] = 2 * sum(np.trace(Yd[a] @ Y[b] @ Yd[a] @ Y[b]) for a in rs for b in rt if np.any(Y[b]))
            y2s = np.sum(Y2S[np.ix_(rs, rs)] ** 2)
            rhs = np.trace(Y2F @ Y2s[si]) + sum(V.values()) + y2s - 6 * np.trace(Ch @ Y2s[si])
            worst_id = max(worst_id, abs(lhs - rhs) / max(1.0, abs(lhs)))
            T = np.real(np.trace(Y2s[si]))
            t = {k: np.real(np.trace(Y2s[si][M.tslice(k), M.tslice(k)])) for k in M.keys}
            scale = max(1.0, T ** 2)
            b1v = T ** 2 / M.scal[si].nreal - y2s
            b2v = sum(t[k] ** 2 / (M.types[k].d * M.N[k]) for k in M.keys) - np.real(np.trace(Y2s[si] @ Y2s[si]))
            b3v = max(np.real(np.trace(Y2s[tj] @ Y2s[si])) -
                      sum(np.real(np.trace(Y2s[tj][M.tslice(k), M.tslice(k)])) * t[k] / M.types[k].d for k in M.keys)
                      for tj in range(len(msets)))
            b4v = max(abs(V[tj]) - 2 * np.real(np.trace(Y2s[si] @ Y2s[tj])) for tj in range(len(msets)))
            worst_b = max(worst_b, b1v / scale, b2v / scale, b3v / scale, b4v / scale)
            # Schur on the fermion side: Yh2^(sigma) block-diagonal over types, M_r (x) 1 on each
            for k in M.keys:
                blk = Y2s[si][M.tslice(k), M.tslice(k)].reshape(M.N[k], M.types[k].d, M.N[k], M.types[k].d)
                Mr = np.einsum('figi->fg', blk) / M.types[k].d
                dev = np.abs(blk - np.einsum('fg,ij->figj', Mr, np.eye(M.types[k].d))).max()
                worst_schur = max(worst_schur, dev / max(1.0, np.abs(blk).max()))
    print(f'  {label}: identity max rel err {worst_id:.1e};  max bound violation (relative; <= 0 means all hold) '
          f'{worst_b:.1e};  fermion-side Schur (M_r x 1) deviation {worst_schur:.1e}')


lemma_check(M, S_me, 3, rng, 'B0 (3 families)')
N1 = {('4', 2, 1): 2, ('4b', 1, 2): 2}
Mc = L.Model(N1, ['DR', 'DL', 'Phi', 'Sc'], rng)
Sc = Mc.structures()
print('  BSc (2 families) structures:', [(Mc.scal[s['mi']].name, s['kind'], s['r'], s['s'], s['sym']) for s in Sc])
lemma_check(Mc, Sc, 2, rng, 'BSc (2 families)')
print(f'\nrc1 done ({time.time() - T0:.0f} s)')
