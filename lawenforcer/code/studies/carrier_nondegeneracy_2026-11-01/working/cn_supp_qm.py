"""cn_supp_qm.py -- Test CN, supplementary: QM recomputed with the protocol's tolerance rule.

Protocol: ../PROTOCOL.txt with Amendment A1 (sha256 in ../FREEZE.txt; checked at start). numpy only. Run from this
folder:
    python cn_supp_qm.py > cn_supp_qm_output.txt
Why: cn_run.py's generic_rank (QM) counted singular values above 1e-9 * s_max, a purely relative cutoff. When the
quark block vanishes this counts rounding noise as rank, and it printed QM = 12 on every row, including rows with
Y_q = 0. The protocol (sec. 8) fixes ATOL = 1e-8 x max(1, s_max). This script recomputes F_E and F_eps for all
sixteen carriers and both gradings by cn_run.py's method, and QM and QM_eps with that rule. It also reprints the
relative-cutoff values, to show the bug, and checks dim F_E, dim F_eps and Y_q against cn_results.json.
Helpers are copied from cn_a1.py and cn_run.py.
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
PROTO_SHA_A1 = '5d853e9ae2f9dd1398196711491d59ea51b87c05bb24b9e9d1ccd6a7eab52a39'
PROTO_SHA_FROZEN = 'cea9407a1fd98855872cf7b762c3c82e85416f112f85b138f5309aac5320f2ee'
TOL = 1e-9
rng = np.random.default_rng(20261104)
GAPS = []
T0 = time.time()


def say(*a):
    print(*a, flush=True)


def line(tag, ok, detail):
    say(f"[{'PASS' if ok else 'FAIL'}] {tag}: {detail}")
    return ok


raw = PROTO.read_bytes()
sha_full, sha_pre = hashlib.sha256(raw).hexdigest(), hashlib.sha256(raw[:17593]).hexdigest()
say('PROTOCOL.txt sha256 =', sha_full, '; first 17593 bytes =', sha_pre)
if sha_full != PROTO_SHA_A1 or sha_pre != PROTO_SHA_FROZEN:
    say('ABORT: protocol hashes differ from FREEZE.txt')
    sys.exit(2)
say('source cn_supp_qm.py sha256 =', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
say('python', sys.version.split()[0], 'numpy', np.__version__, '; run started', time.strftime('%Y-%m-%d %H:%M:%S'))

I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def kr(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def close(a, b, tol=TOL):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))) < tol


def mx(a):
    return float(np.max(np.abs(a))) if np.size(a) else 0.0


def real_structures(G):
    n, dim, found = len(G), G[0].shape[0], {}
    for eta_ in (+1, -1):
        for r in range(n + 1):
            for T in itertools.combinations(range(n), r):
                Cm = np.eye(dim, dtype=complex)
                for a in T:
                    Cm = Cm @ G[a]
                Cmi = np.linalg.inv(Cm)
                if all(close(Cm @ np.conj(G[a]) @ Cmi, eta_ * G[a]) for a in range(n)):
                    found[eta_] = (T, Cm)
                    break
            if eta_ in found:
                break
    return found


g6 = [kr(s1, I2, I2), kr(s2, I2, I2), kr(s3, s1, I2), kr(s3, s2, I2), kr(s3, s3, s1), kr(s3, s3, s2)]
chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
g4 = [1j * kr(s1, I2), 1j * kr(s2, I2), 1j * kr(s3, s1), 1j * kr(s3, s2)]
chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
I8, I4, N = np.eye(8), np.eye(4), 32
EYE = np.eye(N, dtype=complex)
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
chi_p = np.kron(chi6, I4)
chi_m = np.kron(I8, chi4)
gF = chi_p @ chi_m
T_C, Cmat = real_structures(Gam)[+1]
Cinv = np.linalg.inv(Cmat)


def Jop(X):
    return Cmat @ np.conj(X) @ Cinv


def Jv(v):
    return Cmat @ np.conj(v)


def opp(X):
    return Jop(X.conj().T)


so6 = [np.kron(0.5 * g6[a] @ g6[b], I4) for a in range(6) for b in range(a + 1, 6)]
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]


def M4(a, b):
    return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]


qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]
qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
chi4L = (I4 + chi4) / 2
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
suL = [np.kron(I8, q) for q in qL]
suR = [np.kron(I8, q) for q in qR]
IDEALS = {'c': so6, 'l': suL, 'r': suR}
PS = so6 + suL + suR
Pp, Pm = (EYE + chi_p) / 2, (EYE - chi_p) / 2
PLw, PRw = (EYE + chi_m) / 2, (EYE - chi_m) / 2
SECT = {'L': Pp @ PLw, 'R': Pp @ PRw, 'Lb': Pm @ PLw, 'Rb': Pm @ PRw}
SNAMES = ['L', 'R', 'Lb', 'Rb']


def basis_in(P):
    idx = np.where(np.abs(np.diag(P)) > 0.5)[0]
    vs = []
    for i in idx:
        v = np.zeros(P.shape[0], complex)
        v[i] = 1.0
        vs.append(v)
    return vs


e4 = [np.asarray(v) for v in basis_in((I8 + chi6) / 2)]
e2R = [np.asarray(v) for v in basis_in((I4 - chi4) / 2)]


def Dline(z):
    z = z / np.linalg.norm(z)
    Jz = Jv(z)
    return np.outer(Jz, z.conj()) + np.outer(z, Jz.conj())


def vecR(X):
    return np.concatenate([X.real.ravel(), X.imag.ravel()])


def matR(v):
    n2 = v.size // 2
    return (v[:n2] + 1j * v[n2:]).reshape(N, N)


ATOL = 1e-8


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
    return vt[r:].conj().T


def span_rows(rows, tag):
    A = np.asarray(rows)
    if A.shape[0] == 0:
        return A
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    r = rank_decision(s, tag)
    return vt[:r]


def generate_algebra(gens, tag):
    Q = span_rows([vecR(EYE)] + [vecR(g) for g in gens], tag + ':start')
    frontier = Q.copy()
    while frontier.shape[0]:
        new = np.array([vecR(g @ matR(f)) for g in gens for f in frontier])
        resid = new - (new @ Q.T) @ Q
        u, s, vt = np.linalg.svd(resid, full_matrices=False)
        k = rank_decision(s, tag + ':grow')
        frontier = vt[:k]
        if k:
            frontier = frontier - (frontier @ Q.T) @ Q
            frontier, _ = np.linalg.qr(frontier.T)
            frontier = frontier.T
            Q = np.vstack([Q, frontier])
    return [matR(v) for v in Q]


def combine(coeffs, mats):
    return np.tensordot(np.asarray(coeffs), np.asarray(mats), axes=(0, 0))


def rows_to_mats(Ncols, basis):
    if Ncols.shape[1] == 0:
        return []
    return list(np.tensordot(Ncols.T, np.asarray(basis), axes=(1, 0)))


SPLIT = {'Pi_F': (('L', 'Rb'), ('Lb', 'R')), 'Pi_C': (('L', 'R'), ('Lb', 'Rb'))}   # found by cn_run.py (2.2 PASS)


def proj(names):
    return sum((SECT[s] for s in names), np.zeros((N, N), complex))


def carrier(split_name, eps):
    Pn, An = SPLIT[split_name]
    P = proj(Pn)
    gens = []
    for ideal in ('c', 'l', 'r'):
        for X in IDEALS[ideal]:
            XP = P @ X @ P
            gens.append(XP if eps[ideal] == 'P' else Jop(XP))
    return gens


def commutant_in(basis, D, tag):
    cols = [vecR(D @ a - a @ D) for a in basis]
    return rows_to_mats(null_space(np.array(cols).T, tag), basis)




def random_gens(basis, k):
    out = []
    for _ in range(k):
        x = combine(rng.normal(size=len(basis)), basis)
        out += [x, x.conj().T]
    return out


def generating_set(basis, tag, start=2, maxk=6):
    for k in range(start, maxk + 1):
        G = random_gens(basis, k)
        if len(generate_algebra(G, f'{tag}:gen{k}')) == len(basis):
            return G, k
    raise RuntimeError(f'no generating set found for {tag}')


def kinematic_basis(gamma, tag):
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
    keep = w > 0.5
    rank_decision(np.sort(np.abs(w))[::-1], tag + ':kin')
    return np.array([matR(V[:, i]) for i in np.where(keep)[0]])


def first_order_space(Dbasis, alg, tag):
    cur = Dbasis.copy()
    ops = [opp(b) for b in alg]
    for i, a in enumerate(alg):
        if cur.shape[0] == 0:
            break
        Da = cur @ a - a @ cur
        blocks = []
        for bo in ops:
            Y = Da @ bo - bo @ Da
            blocks.append(np.concatenate([Y.real.reshape(cur.shape[0], -1), Y.imag.reshape(cur.shape[0], -1)],
                                         axis=1))
        Mrows = np.concatenate(blocks, axis=1).T
        Nc = null_space(Mrows, f'{tag}:a{i}')
        cur = np.einsum('km,kij->mij', Nc, cur)
    return cur


def block_rank(Ds, X, Y, tag):
    if len(Ds) == 0:
        return 0
    return span_rows([vecR(X @ D @ Y) for D in Ds], tag).shape[0]


def generic_ranks(Ds, X, Y, tries=5):
    """QM two ways over the same random D: the protocol's rule (ATOL x max(1, s_max)) and cn_run.py's relative
    cutoff (1e-9 x s_max). Also the largest s_max seen, which shows when the block is numerically zero."""
    if len(Ds) == 0:
        return 0, 0, 0.0
    new, old, smax = 0, 0, 0.0
    for _ in range(tries):
        Mx = X @ combine(rng.normal(size=len(Ds)), Ds) @ Y
        sv = np.linalg.svd(Mx, compute_uv=False)
        new = max(new, int(np.sum(sv > ATOL * max(1.0, sv[0]))))
        old = max(old, int(np.sum(sv > 1e-9 * max(sv[0], 1e-300))))
        smax = max(smax, float(sv[0]))
    return new, old, smax


Pd = (EYE + chi_m) / 2
Ps = EYE - Pd
Pi4 = np.kron(np.outer(e4[3], e4[3].conj()), I4)
Plep = Pi4 + Jop(Pi4)
Pq = EYE - Plep
GRADINGS = {'gamma_F': gF, 'chi_+': chi_p}
KIN = {g: kinematic_basis(GRADINGS[g], 'kin:' + g) for g in GRADINGS}
z_nu = np.kron(e4[3], e2R[0])
Dnu = Dline(z_nu)
prev = json.load(open(HERE / 'cn_results.json'))['results']
ASSIGN = [dict(zip('clr', e)) for e in itertools.product('PA', repeat=3)]
OUT = {}
agree = True
for sp in ('Pi_F', 'Pi_C'):
    for eps in ASSIGN:
        t = sp + ':' + ''.join(eps[k] for k in 'clr')
        basis = generate_algebra(carrier(sp, eps), 'alg:' + t)
        E = commutant_in(basis, Dnu, f'E:{t}')
        GE, kE = generating_set(E, f'genE:{t}')
        GA, kA = generating_set(basis, f'genA:{t}')
        for gname in GRADINGS:
            key = f'{t}|{gname}'
            F_E = first_order_space(KIN[gname], GE, f'FE:{key}')
            F_A = first_order_space(KIN[gname], GA, f'FA:{key}')
            yq = block_rank(F_E, Pq @ Ps, Pd @ Pq, f'Yq:{key}')
            qm_new, qm_old, smax = generic_ranks(F_E, Pq @ Ps, Pd @ Pq)
            qa_new, qa_old, smaxA = generic_ranks(F_A, Pq @ Ps, Pd @ Pq)
            same = (len(F_E) == prev[key]['F_E'] and len(F_A) == prev[key]['F_A'] and yq == prev[key]['crit']['Yq'])
            agree = agree and same
            OUT[key] = dict(F_E=len(F_E), F_A=len(F_A), Yq=yq, QM=qm_new, QM_relative=qm_old, block_smax=smax,
                            QM_eps=qa_new, QM_eps_relative=qa_old, block_smax_eps=smaxA, agrees_with_cn_run=same)
            say(f'  {key}: dim F_E {len(F_E)}, F_eps {len(F_A)}, Y_q {yq}; QM (protocol rule) {qm_new}, relative '
                f'cutoff {qm_old}, largest singular value of the quark block {smax:.1e}; on F_eps QM {qa_new} '
                f'(relative {qa_old}, s_max {smaxA:.1e}); matches cn_results.json: {same}   [{time.time() - T0:.0f} s]')
line('agreement with cn_run.py', agree, 'dim F_E, dim F_eps and Y_q equal on all 32 rows')
qm_ok = all((OUT[k]['QM'] > 0) == (OUT[k]['Yq'] > 0) for k in OUT)
line('QM consistent with Y_q (protocol rule)', qm_ok, 'QM > 0 exactly where Y_q > 0')
flag = [g for g in GAPS if g[3] < 1e6]
say(f'  {len(GAPS)} rank decisions, {len(flag)} with gap below 1e6; smallest gap {min(g[3] for g in GAPS):.2e}')
json.dump(dict(rows=OUT, agree=bool(agree), qm_consistent=bool(qm_ok),
               gaps=dict(n=len(GAPS), flagged=len(flag), smallest=min(g[3] for g in GAPS))),
          open(HERE / 'cn_supp_qm_results.json', 'w'), indent=1)
say(f'wrote cn_supp_qm_results.json; run finished {time.strftime("%Y-%m-%d %H:%M:%S")} ({time.time() - T0:.0f} s)')
