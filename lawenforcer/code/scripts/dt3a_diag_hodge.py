"""dt3a_diag_hodge.py -- T3 stage A diagnostic (recorded, not a control): why the Dabrowski-Sitarz control K-A2 does
not reproduce the one-generation criterion on the reading-A geometry.

The Hodge test and the D_F parametrisation are copied line for line from dt3a_run.py (commutant, hodge, DF_of,
equalizer_basis). For a set of (r_u, r_d) points, with A_SM and f = 0, it prints the test with the protocol's Euclidean
form D_E = chi_- D_L and with D_L itself, the dimensions (Cl', Cl) and the rank of Cl' + J Cl J^-1; the Dirac entries
of the down-type block between the named states; and whether D_E and D_L are Hermitian.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dt_common as D
D.startup(__file__, 'T3A', imports=['pt_engine.py', 'jl_common.py', 'dt_fin.py'])
import time
import numpy as np

say = D.say
T0 = time.time()
import dt_fin as FN
F3 = FN.F3
N = FN.N
say('loaded, %.0f s' % (time.time() - T0))
piA = list(F3.piA)
opp = F3.opp if hasattr(F3, 'opp') else FN.F['F2'].opp
piAo = [opp(b) for b in piA]


def equalizer_basis(Dm):
    rows = []
    for a in piA:
        Da = Dm @ a - a @ Dm
        rows.append(np.concatenate([(Da @ bo - bo @ Da).ravel() for bo in piAo]))
    Mx = np.array(rows).T
    Mr = np.vstack([Mx.real, Mx.imag])
    u_, s_, vt_ = np.linalg.svd(Mr, full_matrices=False)
    rank = int(np.sum(s_ > 1e-9 * max(1.0, s_[0])))
    return vt_[rank:].T


XSM = equalizer_basis(F3.D_maj)
ASM = [sum(x[k] * piA[k] for k in range(40)) for x in XSM.T]


def DF_of(ru, rd, f, yu=1.0, yd=0.37):
    DL = yu * FN.dirac(np.diag([1 + ru, 1 + ru, 1 + ru, 1 - 3 * ru]), 0, 0) \
        + yd * FN.dirac(np.diag([1 + rd, 1 + rd, 1 + rd, 1 - 3 * rd]), 1, 1) + f * FN.D_MAJ
    return DL, FN.beta @ DL


def commutant(gens, tol=1e-9):
    n = N
    I = np.eye(n)
    M = np.zeros((n * n, n * n), complex)
    A1 = np.zeros((n, n), complex)
    A2 = np.zeros((n, n), complex)
    for g in gens:
        A1 += g.conj().T @ g
        A2 += np.conj(g) @ g.T
        M -= np.kron(g.conj().T, g.T) + np.kron(g, np.conj(g))
    M += np.kron(A1, I) + np.kron(I, A2)
    M = (M + M.conj().T) / 2
    w, V = np.linalg.eigh(M)
    k = int(np.sum(w < tol * max(1.0, w[-1])))
    return V[:, :k].T


def span_rank(rows, tol=1e-8):
    if len(rows) == 0:
        return 0
    s = np.linalg.svd(np.array(rows), compute_uv=False)
    return int(np.sum(s > tol * max(1.0, s[0])))


def hodge(Dm, Abasis):
    S = list(Abasis) + [Dm @ a - a @ Dm for a in Abasis]
    Sp = commutant(S)
    Spp = commutant([r.reshape(N, N) for r in Sp])
    JCl = [FN.Jc(r.reshape(N, N)).ravel() for r in Spp]
    dS, dC = Sp.shape[0], Spp.shape[0]
    both = span_rank(list(Sp) + JCl)
    return (dS == dC) and both == dS, dS, dC, both


# the down-type Dirac entries and hermiticity
DL, DE = DF_of(0.2, 0.6, 0.0)
ent = lambda Z, I, s: complex(FN.psiL(I, s).conj() @ Z @ FN.psiR(I, s))
say('entries at r_u = 0.2, r_d = 0.6 (y_d = 0.37): up quark %s, nu %s, down quark %s, e %s'
    % tuple(np.round([ent(DL, 0, 0), ent(DL, 3, 0), ent(DL, 0, 1), ent(DL, 3, 1)], 6)))
say('expected: 1.2, -0.8, 0.37*1.6 = 0.592, 0.37*(-0.8) = -0.296')
say('D_L Hermitian %s ; D_E = chi_- D_L Hermitian %s ; [chi_-, D_L] = 0: %s'
    % (np.allclose(DL, DL.conj().T), np.allclose(DE, DE.conj().T), np.allclose(FN.beta @ DL, DL @ FN.beta)))
pts = [(0.2, 0.6), (0.0, 0.6), (0.2, 0.0), (1.0, 0.6), (0.2, 1.0), (-1.0, 0.6), (0.2, -1.0), (1 / 3, 0.6), (0.2, 1 / 3),
       (0.0, 0.0), (0.6, 0.2)]
for (ru, rd) in pts:
    DL, DE = DF_of(ru, rd, 0.0)
    rE = hodge(DE, ASM)
    rL = hodge(DL, ASM)
    say('  r_u %+.3f r_d %+.3f: D_E holds %s (dim Cl\' %d, dim Cl %d, rank %d) ; D_L holds %s (%d, %d, %d)'
        % (ru, rd, rE[0], rE[1], rE[2], rE[3], rL[0], rL[1], rL[2], rL[3]))
say('done, %.0f s' % (time.time() - T0))
