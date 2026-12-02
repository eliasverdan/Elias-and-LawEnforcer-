"""cn_a1.py -- Test CN, Amendment A1: GC and SMG on derived (commutator) algebras; control C4'.

Protocol: ../PROTOCOL.txt with Amendment A1 (sha256 in ../FREEZE.txt; checked at start). numpy only. Run from this
folder:
    python cn_a1.py > cn_a1_output.txt
Helpers are copied from cn_run.py (which copies Test MC's mc_q1.py). For all sixteen carriers this computes A_eps,
E at z_nu, g = phi(u(A)) with phi(X) = pi(X) + J pi(X) J^-1, g^0 (trace unimodularity), the derived algebras [g, g]
and [g(E), g(E)], the abelian parts, and whether i chi_+ lies in g^0. Then it decides C4' and GC_ss.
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
rng = np.random.default_rng(20261103)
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
say('source cn_a1.py sha256 =', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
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


def compare_spans(Qa, Qb, tag):
    s = span_rows(np.vstack([Qa, Qb]), tag)
    da, db, ds = Qa.shape[0], Qb.shape[0], s.shape[0]
    return dict(dim_a=da, dim_b=db, dim_sum=ds, dim_meet=da + db - ds, equal=(da == db == ds), b_in_a=(ds == da))


def in_span(Q, X):
    v = vecR(X)
    return np.linalg.norm(v - Q.T @ (Q @ v)) < 1e-8 * max(1.0, np.linalg.norm(v))


def derived(Qrows, tag, nrand=3):
    """orthonormal rows of [g, g] for the real Lie algebra g = span(Qrows): sum over random y of [g, y]; the dimension
    is checked to be stable when one more random element is added."""
    G = [matR(v) for v in Qrows]
    if not G:
        return Qrows, True
    ys = [combine(rng.normal(size=len(G)), G) for _ in range(nrand + 1)]
    D3 = span_rows([vecR(x @ y - y @ x) for y in ys[:nrand] for x in G], tag + ':d3')
    D4 = span_rows([vecR(x @ y - y @ x) for y in ys for x in G], tag + ':d4')
    return D4, D3.shape[0] == D4.shape[0]


def gauge_parts(basis, tag):
    AH = [(a - a.conj().T) / 2 for a in basis]
    U = [matR(v) for v in span_rows([vecR(x) for x in AH], tag + ':u')]
    g = span_rows([vecR(x + Jop(x)) for x in U], tag + ':g')
    tr = np.array([[np.trace(x).imag for x in U]])
    U0 = rows_to_mats(null_space(tr, tag + ':unimod'), U)
    g0 = span_rows([vecR(x + Jop(x)) for x in U0], tag + ':g0')
    dg, stable = derived(g, tag + ':[g,g]')
    return dict(dim_u=len(U), g=g, g0=g0, dg=dg, stable=stable)


PSrows = span_rows([vecR(G) for G in PS], 'span rho(k)')
z_nu = np.kron(e4[3], e2R[0])
Dnu = Dline(z_nu)
cst = np.array([vecR(G @ Dnu - Dnu @ G) for G in PS]).T
STAB = rows_to_mats(null_space(cst, 'stab_k'), PS)
STABrows = span_rows([vecR(x) for x in STAB], 'stab_k rows')
DSTAB, dstab_stable = derived(STABrows, 'stab_k derived')
say(f'stab_k(D_z_nu): dimension {STABrows.shape[0]}; its derived algebra [stab, stab]: dimension {DSTAB.shape[0]} '
    f'(su(3) + su(2) expected, 11; stable under one more random element: {dstab_stable})')
ichi = 1j * chi_p
say(f'i chi_+ commutes with J: {close(Jop(ichi), ichi)}; is anti-Hermitian: {close(ichi.conj().T, -ichi)}')

ASSIGN = [dict(zip('clr', e)) for e in itertools.product('PA', repeat=3)]
OUT = {}
for sp in ('Pi_F', 'Pi_C'):
    for eps in ASSIGN:
        t = sp + ':' + ''.join(eps[k] for k in 'clr')
        basis = generate_algebra(carrier(sp, eps), 'alg:' + t)
        E = commutant_in(basis, Dnu, f'E:{t}')
        GA = gauge_parts(basis, f'A:{t}')
        GE = gauge_parts(E, f'E:{t}')
        gc_ss = compare_spans(GA['dg'], PSrows, f'GCss:{t}')
        smg_ss = compare_spans(GE['dg'], DSTAB, f'SMGss:{t}')
        gc_g0 = compare_spans(GA['g0'], PSrows, f'GC:{t}')
        OUT[t] = dict(dimA=len(basis), dimE=len(E), dim_u=GA['dim_u'], dim_g=GA['g'].shape[0],
                      dim_g0=GA['g0'].shape[0], dim_dg=GA['dg'].shape[0], ab_g=GA['g'].shape[0] - GA['dg'].shape[0],
                      ab_g0=GA['g0'].shape[0] - GA['dg'].shape[0], ichi_in_g0=bool(in_span(GA['g0'], ichi)),
                      ichi_in_g=bool(in_span(GA['g'], ichi)), GC_ss=gc_ss['equal'], GC_ss_meet=gc_ss['dim_meet'],
                      GC_g0=gc_g0['equal'], dim_uE=GE['dim_u'], dim_gE=GE['g'].shape[0], dim_g0E=GE['g0'].shape[0],
                      dim_dgE=GE['dg'].shape[0], SMG_ss=smg_ss['equal'], SMG_ss_meet=smg_ss['dim_meet'],
                      stable=bool(GA['stable'] and GE['stable']))
        o = OUT[t]
        say(f'  {t}: dim A {o["dimA"]}, u(A) {o["dim_u"]}, g {o["dim_g"]}, g^0 {o["dim_g0"]}, [g,g] {o["dim_dg"]} '
            f'(abelian part of g {o["ab_g"]}, of g^0 {o["ab_g0"]}); i chi_+ in g^0 {o["ichi_in_g0"]}, in g '
            f'{o["ichi_in_g"]}; GC_ss {o["GC_ss"]} (meet {o["GC_ss_meet"]}); GC (g^0, as registered) {o["GC_g0"]} | '
            f'E: dim {o["dimE"]}, u(E) {o["dim_uE"]}, g(E) {o["dim_gE"]}, g^0(E) {o["dim_g0E"]}, [g(E),g(E)] '
            f'{o["dim_dgE"]}; SMG_ss {o["SMG_ss"]} (meet {o["SMG_ss_meet"]}); derived dims stable {o["stable"]}   '
            f'[{time.time() - T0:.0f} s]')

PSC = ['Pi_F:PAA', 'Pi_F:APP', 'Pi_C:PAA', 'Pi_C:APP']
c4p = (all(OUT[t]['dim_dg'] == 21 and OUT[t]['GC_ss'] and OUT[t]['SMG_ss'] and OUT[t]['dim_dgE'] == 11 for t in PSC)
       and DSTAB.shape[0] == 11 and all(OUT[t]['stable'] for t in OUT) and dstab_stable)
line("C4' (Amendment A1)", c4p, 'on the four Pati-Salam carriers [g, g] = span rho(k) (21) and [g(E), g(E)] = '
     '[stab_k, stab_k] (11)')
rep_C = all(OUT[t]['GC_g0'] for t in PSC if t.startswith('Pi_C'))
rep_F = all((not OUT[t]['GC_g0']) and OUT[t]['ichi_in_g0'] and OUT[t]['ab_g0'] == 1 for t in PSC if t.startswith('Pi_F'))
say(f'  reported: on Pi_C g^0 = rho(k) (the original C4): {rep_C}; on Pi_F g^0 = rho(k) + R i chi_+: {rep_F}')
DEG = [t for t in OUT if t not in PSC]
say(f'  GC_ss on the twelve degenerate carriers: {dict((t, OUT[t]["GC_ss"]) for t in DEG)}')
say(f'  [g, g] dimensions on the degenerate carriers: {dict((t, OUT[t]["dim_dg"]) for t in DEG)}')
say(f'  SMG_ss on the degenerate carriers: {dict((t, OUT[t]["SMG_ss"]) for t in DEG)}')
flag = [g for g in GAPS if g[3] < 1e6]
say(f'  {len(GAPS)} rank decisions, {len(flag)} with gap below 1e6; smallest gap {min(g[3] for g in GAPS):.2e}')
for g in flag[:20]:
    say('   ', g)
json.dump(dict(C4prime=bool(c4p), report_Pi_C=bool(rep_C), report_Pi_F=bool(rep_F),
               carriers={t: {k: (bool(v) if isinstance(v, (bool, np.bool_)) else int(v)) for k, v in o.items()}
                         for t, o in OUT.items()},
               gaps=dict(n=len(GAPS), flagged=len(flag), smallest=min(g[3] for g in GAPS))),
          open(HERE / 'cn_a1_results.json', 'w'), indent=1)
say(f'wrote cn_a1_results.json; run finished {time.strftime("%Y-%m-%d %H:%M:%S")} ({time.time() - T0:.0f} s)')
