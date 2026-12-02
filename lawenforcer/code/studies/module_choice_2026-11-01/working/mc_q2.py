"""mc_q2.py -- Test MC (the module choice): Q2 (all faithful 32-dim KO-six A_PS-modules), control C6, X1, X2.

Protocol: ../PROTOCOL.txt (sha256 in ../FREEZE.txt; checked at start). numpy only. Run from this folder, after
mc_q1.py (X1 reads mc_q1_results.json):
    python mc_q2.py > mc_q2_output.txt
The bimodule model is built independently of mc_q1's Clifford model: H = sum of pieces Hom(V_j, V_i) for irreps
V_i, V_j of A_PS = M_4(C) + H_L + H_R (labels 4, 4b, 2L, 2R); pi(a) X = pi_i(a) X, pi^o(b) X = X pi_j(b),
J X = X^* (piece (i,j) -> its partner (j,i)), gamma = a sign per piece with J gamma = -gamma J.
A_SM is embedded by iota of [Finite] eq:embedding: (lam, q, m3) -> (diag(m3, lam), q, diag(lam, conj lam)).
"""
import hashlib
import itertools
import json
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'PROTOCOL.txt'
PROTO_SHA = '465dc1778b8e1835f04e01b323944dbba688a5a3a9b79fd74dcbde4886e733c6'
ATOL = 1e-8
GAP_FLAG = 1e6
rng = np.random.default_rng(20261102)
GAPS = []
N = 32
EYE = np.eye(N, dtype=complex)


def say(*a):
    print(*a, flush=True)


def line(tag, ok, detail):
    say(f"[{'PASS' if ok else 'FAIL'}] {tag}: {detail}")
    return ok


sha = hashlib.sha256(PROTO.read_bytes()).hexdigest()
say('protocol PROTOCOL.txt sha256 =', sha)
if sha != PROTO_SHA:
    say('ABORT: protocol hash differs from the frozen value', PROTO_SHA)
    sys.exit(2)
say('source mc_q2.py sha256 =', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
say('python', sys.version.split()[0], 'numpy', np.__version__, '; run started', time.strftime('%Y-%m-%d %H:%M:%S'))


def close(a, b, tol=1e-9):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))) < tol


def mx(a):
    return float(np.max(np.abs(a))) if np.size(a) else 0.0


def vecR(X):
    return np.concatenate([X.real.ravel(), X.imag.ravel()])


def matR(v):
    n2 = v.size // 2
    return (v[:n2] + 1j * v[n2:]).reshape(N, N)


def rank_decision(s, tag):
    s = np.sort(np.abs(np.asarray(s, dtype=float)))[::-1]
    if s.size == 0:
        return 0
    thr = ATOL * max(1.0, s[0])
    k = int(np.sum(s > thr))
    kept = s[k - 1] if k > 0 else np.inf
    dropped = s[k] if k < s.size else 0.0
    GAPS.append((tag, float(kept), float(dropped), float(kept / dropped if dropped > 0 else np.inf)))
    return k


def null_space(Mrows, tag):
    nr, nc = Mrows.shape
    if nr == 0:
        return np.eye(nc)
    u, s, vt = np.linalg.svd(Mrows, full_matrices=(nr < nc))
    s_full = np.zeros(nc)
    s_full[:s.size] = s
    r = rank_decision(s_full, tag)
    return vt[r:].T


def span_rows(rows, tag):
    A = np.asarray(rows)
    if A.shape[0] == 0:
        return A.reshape(0, 2 * N * N)
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    return vt[:rank_decision(s, tag)]


def join(P1, P2):
    return P1 + P2 - P1 @ P2


# ------------------------------------------------------------------ the algebra
I2c = np.eye(2, dtype=complex)
QU = [I2c, np.array([[1j, 0], [0, -1j]]), np.array([[0, 1], [-1, 0]], complex), np.array([[0, 1j], [1j, 0]])]


def E(n, k, l):
    M = np.zeros((n, n), complex)
    M[k, l] = 1
    return M


Z4, Z2 = np.zeros((4, 4), complex), np.zeros((2, 2), complex)
APS_BASIS = ([(E(4, k, l), Z2, Z2) for k in range(4) for l in range(4)]
             + [(1j * E(4, k, l), Z2, Z2) for k in range(4) for l in range(4)]
             + [(Z4, q, Z2) for q in QU] + [(Z4, Z2, q) for q in QU])


def iota(lam, q, m3):
    m = np.zeros((4, 4), complex)
    m[:3, :3] = m3
    m[3, 3] = lam
    return (m, q, np.diag([lam, np.conj(lam)]))


ASM_BASIS = ([iota(1, Z2, np.zeros((3, 3))), iota(1j, Z2, np.zeros((3, 3)))]
             + [iota(0, q, np.zeros((3, 3))) for q in QU]
             + [iota(0, Z2, E(3, k, l)) for k in range(3) for l in range(3)]
             + [iota(0, Z2, 1j * E(3, k, l)) for k in range(3) for l in range(3)])
E3 = iota(0, Z2, np.eye(3))
EH = iota(0, I2c, np.zeros((3, 3)))
DIM = {'4': 4, '4b': 4, '2L': 2, '2R': 2}


def irrep(label, a):
    m, qL, qR = a
    return {'4': m, '4b': np.conj(m), '2L': qL, '2R': qR}[label]


# ------------------------------------------------------------------ the bimodule model
class Module:
    """orbits: list of (i, j, s); i != j gives pieces (i,j,s) and (j,i,-s); i == j gives (i,i,+1) and (i,i,-1)."""

    def __init__(self, orbits):
        self.pieces = []
        for (i, j, s) in orbits:
            p = len(self.pieces)
            if i != j:
                self.pieces += [dict(i=i, j=j, s=s, partner=p + 1), dict(i=j, j=i, s=-s, partner=p)]
            else:
                self.pieces += [dict(i=i, j=i, s=+1, partner=p + 1), dict(i=i, j=i, s=-1, partner=p)]
        off = 0
        for pc in self.pieces:
            pc['di'], pc['dj'] = DIM[pc['i']], DIM[pc['j']]
            pc['off'] = off
            off += pc['di'] * pc['dj']
        assert off == N, off
        U = np.zeros((N, N))
        for pc in self.pieces:
            pp = self.pieces[pc['partner']]
            for k in range(pc['di']):
                for l in range(pc['dj']):
                    U[pp['off'] + l * pp['dj'] + k, pc['off'] + k * pc['dj'] + l] = 1.0
        self.U = U.astype(complex)
        self.gamma = np.diag(np.concatenate([np.full(pc['di'] * pc['dj'], pc['s']) for pc in self.pieces])).astype(
            complex)

    def pi(self, a):
        M = np.zeros((N, N), complex)
        for pc in self.pieces:
            o, n = pc['off'], pc['di'] * pc['dj']
            M[o:o + n, o:o + n] = np.kron(irrep(pc['i'], a), np.eye(pc['dj']))
        return M

    def pio_direct(self, b):
        M = np.zeros((N, N), complex)
        for pc in self.pieces:
            o, n = pc['off'], pc['di'] * pc['dj']
            M[o:o + n, o:o + n] = np.kron(np.eye(pc['di']), irrep(pc['j'], b).T)
        return M

    def Jop(self, X):
        return self.U @ np.conj(X) @ self.U.conj().T

    def opp(self, X):
        return self.Jop(X.conj().T)

    def graded_pieces(self):
        return [(pc['i'], pc['j'], pc['s']) for pc in self.pieces]


def canonical(data):
    def flipc(x):
        return {'4': '4b', '4b': '4'}.get(x, x)
    forms = []
    for fc in (False, True):
        for fs in (1, -1):
            forms.append(tuple(sorted((flipc(l) if fc else l, flipc(r) if fc else r, s * fs) for (l, r, s) in data)))
    return min(forms)


def kinematic_basis(gamma, Jop, tag):
    imgs = []
    for idx in range(2 * N * N):
        v = np.zeros(2 * N * N)
        v[idx] = 1.0
        X = matR(v)
        X = (X + X.conj().T) / 2
        X = (X - gamma @ X @ gamma) / 2
        X = (X + Jop(X)) / 2
        imgs.append(vecR(X))
    K = np.array(imgs)
    w, V = np.linalg.eigh((K + K.T) / 2)
    rank_decision(w, tag + ':kin')
    return np.array([matR(V[:, i]) for i in np.where(w > 0.5)[0]])


def first_order_space(Dbasis, alg_pi, alg_opp, tag):
    cur = Dbasis.copy()
    for i, a in enumerate(alg_pi):
        if cur.shape[0] == 0:
            break
        Da = cur @ a - a @ cur
        blocks = []
        for bo in alg_opp:
            Y = Da @ bo - bo @ Da
            blocks.append(np.concatenate([Y.real.reshape(cur.shape[0], -1), Y.imag.reshape(cur.shape[0], -1)], axis=1))
        Nc = null_space(np.concatenate(blocks, axis=1).T, f'{tag}:a{i}')
        cur = np.einsum('km,kij->mij', Nc, cur)
    return cur


def first_order_resid(Ds, alg_pi, alg_opp, ntest=20):
    worst = 0.0
    for _ in range(ntest):
        ca, cb, cd = rng.normal(size=len(alg_pi)), rng.normal(size=len(alg_pi)), rng.normal(size=max(len(Ds), 1))
        a = sum(c * x for c, x in zip(ca, alg_pi))
        bo = sum(c * x for c, x in zip(cb, alg_opp))
        D = np.einsum('k,kij->ij', cd[:len(Ds)], Ds) if len(Ds) else np.zeros((N, N))
        Da = D @ a - a @ D
        worst = max(worst, mx(Da @ bo - bo @ Da))
    return worst


def block_rank(Ds, X, Y, tag):
    if len(Ds) == 0:
        return 0
    return span_rows([vecR(X @ D @ Y) for D in Ds], tag).shape[0]


def criteria(Ds, piE3, oppE3, piEH, oppEH, gamma, gauge_su4, tag, extra=None):
    Pq = join(piE3, oppE3)
    Pd = join(piEH, oppEH)
    Pl, Ps = EYE - Pq, EYE - Pd
    c = dict(Yq=block_rank(Ds, Pq @ Ps, Pd @ Pq, f'Yq:{tag}'),
             Yl=block_rank(Ds, Pl @ Ps, Pd @ Pl, f'Yl:{tag}'),
             LQ=block_rank(Ds, Pl @ Ps, Pd @ Pq, f'LQ1:{tag}') + block_rank(Ds, Pq @ Ps, Pd @ Pl, f'LQ2:{tag}'),
             MAJ=block_rank(Ds, Ps, Ps, f'MAJ:{tag}'),
             LL=block_rank(Ds, Pd, Pd, f'LL:{tag}'))
    kers = []
    for _ in range(5):
        if len(Ds) == 0:
            kers.append(N)
            continue
        D = np.einsum('k,kij->ij', rng.normal(size=len(Ds)), Ds)
        sv = np.linalg.svd(D, compute_uv=False)
        kers.append(int(np.sum(sv < 1e-9 * max(sv[0], 1e-300))))
    c['INV'] = (min(kers) == 0)
    c['ker_generic'] = min(kers)
    # su(4)^3 anomaly of {gamma = +1}, relative to one copy of the 4
    Pplus = (EYE + gamma) / 2
    worst, ref = 0.0, 0.0
    for _ in range(10):
        Xs = []
        for _k in range(3):
            A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
            A = A - A.conj().T
            A = A - np.trace(A) / 4 * np.eye(4)
            Xs.append(A)
        Ts = [1j * gauge_su4(X) for X in Xs]
        T4 = [1j * X for X in Xs]
        worst = max(worst, abs(np.trace(Pplus @ Ts[0] @ (Ts[1] @ Ts[2] + Ts[2] @ Ts[1]))))
        ref = max(ref, abs(np.trace(T4[0] @ (T4[1] @ T4[2] + T4[2] @ T4[1]))))
    c['ANOM'] = worst / ref
    return c


# ------------------------------------------------------------------ C6: [Finite] sec. 7, explicit
def finite_KF():
    """(pi_F, J_F operator map, gamma_F) of [Finite] eq:finite-representation and eq:finite-J-gamma, on C^2 (x) C^4
    blocks PL, PR, AL, AR; a = (lam, q, c)."""
    def piF(lam, q, c):
        lamR = np.diag([lam, np.conj(lam)])
        c4 = np.zeros((4, 4), complex)
        c4[:3, :3] = c
        c4[3, 3] = lam
        blocks = [np.kron(q, np.eye(4)), np.kron(lamR, np.eye(4)), np.kron(np.eye(2), c4), np.kron(np.eye(2), c4)]
        M = np.zeros((N, N), complex)
        for k, B in enumerate(blocks):
            M[8 * k:8 * k + 8, 8 * k:8 * k + 8] = B
        return M
    UJ = np.zeros((N, N), complex)
    I8 = np.eye(8)
    UJ[0:8, 16:24] = I8
    UJ[8:16, 24:32] = I8
    UJ[16:24, 0:8] = I8
    UJ[24:32, 8:16] = I8
    gam = np.diag(np.concatenate([np.ones(8), -np.ones(8), -np.ones(8), np.ones(8)])).astype(complex)

    def JopF(X):
        return UJ @ np.conj(X) @ UJ.conj().T
    return piF, JopF, gam


piF, JopF, gamF = finite_KF()
yv = rng.normal(size=4) + 1j * rng.normal(size=4)
mR = complex(rng.normal() + 1j * rng.normal())
Y = np.diag([yv[0]] * 3 + [yv[2]] + [yv[1]] * 3 + [yv[3]])      # (u,u,u,nu,d,d,d,e)
Mm = np.zeros((8, 8), complex)
Mm[3, 3] = mR
Zb = np.zeros((8, 8), complex)
DF = np.block([[Zb, Y.conj().T, Zb, Zb], [Y, Zb, Zb, Mm], [Zb, Zb, Zb, Y.T], [Zb, Mm.conj().T, np.conj(Y), Zb]])
ASM_F = [piF(1, Z2, np.zeros((3, 3))), piF(1j, Z2, np.zeros((3, 3)))] + [piF(0, q, np.zeros((3, 3))) for q in QU] \
    + [piF(0, Z2, E(3, k, l)) for k in range(3) for l in range(3)] \
    + [piF(0, Z2, 1j * E(3, k, l)) for k in range(3) for l in range(3)]
ASM_F_opp = [JopF(a.conj().T) for a in ASM_F]
kinF = (close(DF, DF.conj().T) and close(JopF(DF), DF) and close(DF @ gamF + gamF @ DF, 0 * DF)
        and close(JopF(EYE), EYE) and close(JopF(gamF), -gamF))
foF = first_order_resid(np.array([DF]), ASM_F, ASM_F_opp, ntest=40)
oz = max(mx(a @ b - b @ a) for a in ASM_F for b in ASM_F_opp)
C6 = line('C6 [Finite] thm:finite-kinematics and thm:dirac-pattern', kinF and foF < 1e-10 and oz < 1e-12,
          f'J_F^2 = 1, J_F gamma_F = -gamma_F J_F, D_F Hermitian, J_F-real, odd: {kinF}; order-zero residual {oz:.1e}; '
          f'first-order residual of D_F (random complex y, m_R) {foF:.1e}')
KIN_F = kinematic_basis(gamF, JopF, 'kinF')
F_SM_F = first_order_space(KIN_F, ASM_F, ASM_F_opp, 'FSM:Finite-KF')
DF_in = np.linalg.norm(vecR(DF) - span_rows([vecR(D) for D in F_SM_F], 'DFin').T
                       @ (span_rows([vecR(D) for D in F_SM_F], 'DFin2') @ vecR(DF))) < 1e-8 * np.linalg.norm(vecR(DF))


critF = criteria(F_SM_F, piF(0, Z2, np.eye(3)), JopF(piF(0, Z2, np.eye(3))), piF(0, I2c, np.zeros((3, 3))),
                 JopF(piF(0, I2c, np.zeros((3, 3)))), gamF,
                 lambda X: np.zeros((N, N)), 'Finite-KF')
critF.pop('ANOM')                     # the A_SM-level model of [Finite] sec. 7 carries no su(4) action
say(f'  [Finite] sec. 7 K_F (A_SM level): dim_R F_SM = {len(F_SM_F)}; eq:DF lies in F_SM: {DF_in}; criteria {critF}')

# ------------------------------------------------------------------ Q2: enumerate the faithful 32-dim modules
LABELS = ['4', '4b', '2L', '2R']
ORBIT_TYPES = []
for a_, b_ in itertools.combinations_with_replacement(LABELS, 2):
    d = 2 * DIM[a_] * DIM[b_]
    ORBIT_TYPES.append(((a_, b_), d))
say('\nQ2 orbit types (J-orbits of pieces) and their complex dimensions:', ORBIT_TYPES)
multisets = []


def rec(start, remaining, chosen):
    if remaining == 0:
        multisets.append(list(chosen))
        return
    for k in range(start, len(ORBIT_TYPES)):
        (a_, b_), d = ORBIT_TYPES[k]
        if d <= remaining:
            chosen.append(ORBIT_TYPES[k][0])
            rec(k, remaining - d, chosen)
            chosen.pop()


rec(0, N, [])
faithful = [m for m in multisets if (any('4' in o or '4b' in o for o in m) and any('2L' in o for o in m)
                                     and any('2R' in o for o in m))]
say(f'  {len(multisets)} ungraded multisets of total dimension 32; {len(faithful)} faithful '
    f'(M_4, H_L and H_R all act)')
graded = {}
for m in faithful:
    offd = [k for k, o in enumerate(m) if o[0] != o[1]]
    for signs in itertools.product((1, -1), repeat=len(offd)):
        orbits = []
        si = iter(signs)
        for k, o in enumerate(m):
            orbits.append((o[0], o[1], next(si) if o[0] != o[1] else 1))
        M = Module(orbits)
        cn = canonical(M.graded_pieces())
        graded.setdefault(cn, orbits)
say(f'  {len(graded)} graded classes up to colour conjugation and gamma -> -gamma')

Q2 = {}
for cn, orbits in graded.items():
    M = Module(orbits)
    # model checks: J^2 = 1, J gamma = -gamma J, J pi(b)^* J^-1 = pi^o(b) (direct), order zero
    b = APS_BASIS[5]
    chk = (close(M.Jop(M.Jop(EYE * 1.0)), EYE) and close(M.U @ np.conj(M.U), EYE)
           and close(M.Jop(M.gamma), -M.gamma)
           and all(close(M.opp(M.pi(x)), M.pio_direct(x)) for x in APS_BASIS[::7])
           and max(mx(M.pi(x) @ M.pio_direct(y) - M.pio_direct(y) @ M.pi(x)) for x in APS_BASIS[::5]
                   for y in APS_BASIS[::5]) < 1e-12
           and all(close(M.gamma @ M.pi(x), M.pi(x) @ M.gamma) for x in APS_BASIS))
    kin = kinematic_basis(M.gamma, M.Jop, f'kin:{cn}')
    asm_pi = [M.pi(x) for x in ASM_BASIS]
    asm_opp = [M.opp(p) for p in asm_pi]
    aps_pi = [M.pi(x) for x in APS_BASIS]
    aps_opp = [M.opp(p) for p in aps_pi]
    F_SM = first_order_space(kin, asm_pi, asm_opp, f'FSM:{cn}')
    F_PS = first_order_space(kin, aps_pi, aps_opp, f'FPS:{cn}')
    res = first_order_resid(F_SM, asm_pi, asm_opp)
    piE3, piEH = M.pi(E3), M.pi(EH)
    crit = criteria(F_SM, piE3, M.opp(piE3), piEH, M.opp(piEH), M.gamma,
                    lambda X, M=M: M.pi((X, Z2, Z2)) - M.opp(M.pi((X, Z2, Z2))), cn)
    Q2[cn] = dict(orbits=orbits, model_ok=chk, F_SM=len(F_SM), F_PS=len(F_PS), resid=res, crit=crit, M=M,
                  F_SM_basis=F_SM, kin=kin)

say('\nQ2 TABLE (every graded class; pieces as (left irrep, right irrep, sign of gamma))')
say(f'  {"#":>2s} {"pieces":92s} {"ok":3s} {"F_PS":>4s} {"F_SM":>4s} {"Yq":>3s} {"Yl":>3s} {"LQ":>3s} {"MAJ":>3s} '
    f'{"LL":>3s} {"INV":>4s} {"ANOM":>5s}')
for n_, (cn, r) in enumerate(Q2.items()):
    c = r['crit']
    say(f'  {n_:2d} {str(cn):92s} {str(r["model_ok"])[0]:3s} {r["F_PS"]:4d} {r["F_SM"]:4d} {c["Yq"]:3d} {c["Yl"]:3d} '
        f'{c["LQ"]:3d} {c["MAJ"]:3d} {c["LL"]:3d} {str(c["INV"])[0]:>4s} {c["ANOM"]:5.2f}')
model_ok = all(r['model_ok'] for r in Q2.values())
line('Q2 bimodule model checks', model_ok,
     'J^2 = 1, J gamma = -gamma J, J pi(b)^* J^-1 = pi^o(b), order zero, [gamma, pi(a)] = 0 on every class')
yq_classes = [cn for cn, r in Q2.items() if r['crit']['Yq'] > 0]
KF_CANON = canonical([('2L', '4', +1), ('2R', '4', -1), ('4', '2L', -1), ('4', '2R', +1)])
say(f'\n  classes with Y_q: {len(yq_classes)}')
for cn in yq_classes:
    say(f'    {cn}   is K_F: {cn == KF_CANON}')
q2_claim = (len(yq_classes) == 1 and yq_classes[0] == KF_CANON)
say(f'  Q2 claim "K_F is the unique faithful 32-dim KO-six A_PS-module with Y_q" holds: {q2_claim}')
kf = Q2[KF_CANON]
same_as_finite = (kf['F_SM'] == len(F_SM_F)
                  and all(kf['crit'][x] == critF[x] for x in ('Yq', 'Yl', 'LQ', 'MAJ', 'LL', 'INV', 'ker_generic')))
line('C6 cross-check: the K_F class equals [Finite] sec. 7', same_as_finite and DF_in,
     f'F_SM {kf["F_SM"]} against {len(F_SM_F)}; criteria {kf["crit"]} against {critF}; eq:DF in F_SM: {DF_in}')

# ------------------------------------------------------------------ X1: the Q1 carriers in the bimodule model
q1 = json.load(open(HERE / 'mc_q1_results.json'))
x1_ok = True
say('\nX1 (each Q1 carrier recomputed in the bimodule model from its PS data)')
for k, r in q1.items():
    cn = tuple(tuple(x) for x in r['canon'])
    if cn not in Q2:
        say(f'  {k}: class {cn} NOT FOUND in Q2')
        x1_ok = False
        continue
    q = Q2[cn]
    keys = ('Yq', 'Yl', 'LQ', 'MAJ', 'LL', 'INV', 'ker_generic')
    agree = (q['F_SM'] == r['F_SM'] and q['F_PS'] == r['F_PS']
             and all(int(q['crit'][x]) == int(r['crit'][x]) for x in keys)
             and abs(q['crit']['ANOM'] - r['crit']['ANOM']) < 1e-6)
    x1_ok = x1_ok and agree
    say(f'  {k}: Q2 F_SM {q["F_SM"]} / Q1 {r["F_SM"]}; F_PS {q["F_PS"]} / {r["F_PS"]}; '
        f'criteria agree {agree} (Q2 {dict((x, q["crit"][x]) for x in keys)}, ANOM {q["crit"]["ANOM"]:.3f} / '
        f'{r["crit"]["ANOM"]:.3f})')
line('X1 Q1 = Q2 on every Q1 carrier', x1_ok, 'first-order dimensions and criteria agree')

# ------------------------------------------------------------------ X2: the endpoint rule in the bimodule model
COMP = {'4': [([0, 1, 2], '3'), ([3], '1')], '4b': [([0, 1, 2], '3b'), ([3], '1b')],
        '2L': [([0, 1], '2')], '2R': [([0], '1'), ([1], '1b')]}


def endpoint_space(M):
    sm = []
    for p, pc in enumerate(M.pieces):
        for rows_, li in COMP[pc['i']]:
            for cols_, lj in COMP[pc['j']]:
                sm.append(dict(p=p, rows=rows_, cols=cols_, li=li, lj=lj, s=pc['s']))

    def idx(pc, k, l):
        return pc['off'] + k * pc['dj'] + l
    gens = []
    for sg in sm:
        for tg in sm:
            if sg['s'] == tg['s']:
                continue
            ps_, pt_ = M.pieces[sg['p']], M.pieces[tg['p']]
            if sg['li'] == tg['li']:                       # X -> X T'
                for b_ in range(len(sg['cols'])):
                    for c_ in range(len(tg['cols'])):
                        D = np.zeros((N, N), complex)
                        for r_ in range(len(sg['rows'])):
                            D[idx(pt_, tg['rows'][r_], tg['cols'][c_]), idx(ps_, sg['rows'][r_], sg['cols'][b_])] = 1
                        gens.append(D)
            if sg['lj'] == tg['lj']:                       # X -> T X
                for a_ in range(len(sg['rows'])):
                    for d_ in range(len(tg['rows'])):
                        D = np.zeros((N, N), complex)
                        for c2 in range(len(sg['cols'])):
                            D[idx(pt_, tg['rows'][d_], tg['cols'][c2]), idx(ps_, sg['rows'][a_], sg['cols'][c2])] = 1
                        gens.append(D)
    vecs = [vecR(D) for D in gens] + [vecR(1j * D) for D in gens]
    return span_rows(vecs, 'rule') if vecs else np.zeros((0, 2 * N * N))


x2_ok = True
say('\nX2 (endpoint rule against the direct solve, every Q2 class)')
for cn, r in Q2.items():
    Erule = endpoint_space(r['M'])
    K = span_rows([vecR(D) for D in r['kin']], 'kinspan')
    sumEK = span_rows(np.vstack([Erule, K]), 'E+K').shape[0]
    inter = Erule.shape[0] + K.shape[0] - sumEK
    Fv = span_rows([vecR(D) for D in r['F_SM_basis']], 'Fspan') if r['F_SM'] else np.zeros((0, 2 * N * N))
    inside = span_rows(np.vstack([Erule, Fv]), 'E+F').shape[0] == Erule.shape[0]
    ok = (inter == r['F_SM']) and inside
    x2_ok = x2_ok and ok
    say(f'  {str(cn)[:96]:96s} dim(rule & kinematic) = {inter:3d}, direct F_SM = {r["F_SM"]:3d}, '
        f'F_SM inside the rule space: {inside}')
line('X2 endpoint rule = direct solve', x2_ok, 'on every Q2 class')

say('\nX3 rank decisions with gap below %.0e (last kept / first dropped):' % GAP_FLAG)
flag = [g for g in GAPS if g[3] < GAP_FLAG]
for g in flag[:40]:
    say('   ', g)
say(f'  {len(GAPS)} rank decisions, {len(flag)} flagged; smallest gap {min(g[3] for g in GAPS):.2e}')
say('run finished', time.strftime('%Y-%m-%d %H:%M:%S'))
