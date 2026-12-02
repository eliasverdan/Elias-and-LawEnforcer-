"""mc_q1_supp.py -- Test MC, supplement to mc_q1.py (written after mc_q1's run; see REPORT sec. 9, Deviations).

Protocol sec. 2.4 asks, for each carrier-nondegenerate carrier, for the commutant of pi(A_eps) together with
pi^o(A_eps), and for the gradings inside it. mc_q1.py inferred this from the commutant of the 21 PS generators (dim 4)
instead of computing it per carrier. This script computes it per carrier and lists every self-adjoint involution in
it that anticommutes with J. Same conventions and construction as mc_q1.py (copied, not imported: mc_q1 runs its
whole test at import). numpy only.  Run:  python mc_q1_supp.py > mc_q1_supp_output.txt
"""
import hashlib
import itertools
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
PROTO_SHA = '465dc1778b8e1835f04e01b323944dbba688a5a3a9b79fd74dcbde4886e733c6'
sha = hashlib.sha256((HERE.parent / 'PROTOCOL.txt').read_bytes()).hexdigest()
print('protocol sha256 =', sha, '(matches frozen value)' if sha == PROTO_SHA else 'MISMATCH')
if sha != PROTO_SHA:
    sys.exit(2)
print('source mc_q1_supp.py sha256 =', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def kr(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def close(a, b, tol=1e-9):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))) < tol


g6 = [kr(s1, I2, I2), kr(s2, I2, I2), kr(s3, s1, I2), kr(s3, s2, I2), kr(s3, s3, s1), kr(s3, s3, s2)]
chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
g4 = [1j * kr(s1, I2), 1j * kr(s2, I2), 1j * kr(s3, s1), 1j * kr(s3, s2)]
chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
I8, I4, N = np.eye(8), np.eye(4), 32
EYE = np.eye(N, dtype=complex)
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
chi_p, chi_m = np.kron(chi6, I4), np.kron(I8, chi4)
gF = chi_p @ chi_m
Cmat = None
for r in range(11):
    for T in itertools.combinations(range(10), r):
        Cm = np.eye(N, dtype=complex)
        for a in T:
            Cm = Cm @ Gam[a]
        if all(close(Cm @ np.conj(Gam[a]) @ np.linalg.inv(Cm), Gam[a]) for a in range(10)):
            Cmat = Cm
            break
    if Cmat is not None:
        break
Cinv = np.linalg.inv(Cmat)


def Jop(X):
    return Cmat @ np.conj(X) @ Cinv


so6 = [np.kron(0.5 * g6[a] @ g6[b], I4) for a in range(6) for b in range(a + 1, 6)]
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]


def M4(a, b):
    return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]


qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]
qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
qL, qR = (qA, qB) if np.linalg.norm((I4 + chi4) / 2 @ qA[0] @ (I4 + chi4) / 2) > 1e-6 else (qB, qA)
IDEALS = {'c': so6, 'l': [np.kron(I8, q) for q in qL], 'r': [np.kron(I8, q) for q in qR]}
Pp, Pm = (EYE + chi_p) / 2, (EYE - chi_p) / 2
PLw, PRw = (EYE + chi_m) / 2, (EYE - chi_m) / 2
SECT = {'L': Pp @ PLw, 'R': Pp @ PRw, 'Lb': Pm @ PLw, 'Rb': Pm @ PRw}
SPLIT = {'Pi_F': (('L', 'Rb'), ('Lb', 'R')), 'Pi_C': (('L', 'R'), ('Lb', 'Rb'))}

for sp, (Pn, An) in SPLIT.items():
    P = sum(SECT[s] for s in Pn)
    for eps in ({'c': 'P', 'l': 'A', 'r': 'A'}, {'c': 'A', 'l': 'P', 'r': 'P'}):
        gens = []
        for ideal in 'clr':
            for X in IDEALS[ideal]:
                XP = P @ X @ P
                gens.append(XP if eps[ideal] == 'P' else Jop(XP))
        opps = [Jop(g.conj().T) for g in gens]
        # commutant of {pi(gens)} + {pi^o(gens)} (they generate pi(A_eps) and pi^o(A_eps)): K with [K, G] = 0
        gram = np.zeros((N * N, N * N), complex)
        for G in gens + opps:
            Rw = np.kron(np.eye(N), G) - np.kron(G.T, np.eye(N))      # vec(K G - G K), column stacking
            gram += Rw.conj().T @ Rw
        w, V = np.linalg.eigh(gram)
        thr = 1e-9 * w[-1]
        comm = [V[:, i].reshape(N, N, order='F') for i in range(N * N) if w[i] < thr]
        gap = w[len(comm)] / max(w[len(comm) - 1], 1e-300) if comm else np.inf
        in_span = all(np.linalg.norm(SECT[s].reshape(-1, order='F') - V[:, :len(comm)] @ (V[:, :len(comm)].conj().T
                                     @ SECT[s].reshape(-1, order='F'))) < 1e-8 for s in SECT)
        # self-adjoint involutions in the commutant: the commutant is spanned by the four sector projectors, so they
        # are sum_s e_s Q_s with e_s = +-1; keep those anticommuting with J
        inv = []
        for es in itertools.product((1, -1), repeat=4):
            G = sum(e * SECT[s] for e, s in zip(es, SECT))
            if close(Jop(G), -G):
                name = ('+gamma_F' if close(G, gF) else '-gamma_F' if close(G, -gF) else
                        '+chi_+' if close(G, chi_p) else '-chi_+' if close(G, -chi_p) else str(es))
                inv.append(name)
        tag = sp + ':' + ''.join(eps[k] for k in 'clr')
        print(f'{tag}: complex dim of the commutant of pi(A) + pi^o(A) = {len(comm)} (eigenvalue gap {gap:.1e}); '
              f'the four sector projectors lie in it: {in_span}; J-odd self-adjoint involutions in it: {inv}')
