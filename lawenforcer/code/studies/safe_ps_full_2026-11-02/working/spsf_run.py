"""spsf_run.py -- Test SPS-F (../PROTOCOL.txt, frozen; sha256 checked at start): controls K1-K7, Parts A1-A4 and
cross-checks X1-X5. Run from this folder:  python spsf_run.py > spsf_run_output.txt
Writes spsf_results.json. Parts A2 and A3 run in a process pool (10 workers); results are collected deterministically.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')          # one BLAS thread per process (performance only)
import itertools
import json
import multiprocessing as mp
import sys
import time
from fractions import Fraction as Fr

import numpy as np
from scipy import sparse
from scipy.optimize import least_squares, linprog
from scipy.stats import qmc

import spsf_common as Cm
import spsf_engine as E
import spsf_groups as G
import spsf_rge as R

say, line = Cm.say, Cm.line
FACT = ('4', 'L', 'R')
DG = {'4': 15, 'L': 3, 'R': 3}
NWORK = 10
NS_LIST = (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64)
CLASSES = ('V1', 'V2', 'V3', 'V4', 'V5', 'V6')
FAILS = []


def ctrl(tag, ok, detail=''):
    ok = line(tag, ok, detail)
    if not ok:
        FAILS.append(tag)
    return ok


def hdr(t):
    say('')
    say('=' * 118)
    say(t)
    say('=' * 118)


def simplex_grid(k=6):
    return [np.array([i, j, k - i - j], float) / k for i in range(k + 1) for j in range(k + 1 - i)]


def ka1_specs():
    specs = [(b, ()) for b in G.BASES]
    for b in G.BASES:
        for cls in CLASSES:
            for N in NS_LIST:
                specs.append((b, ((cls, N),)))
    for b in G.BASES:
        for N in (1, 2):
            specs.append((b, tuple((cls, N) for cls in CLASSES)))
    return specs


def make(spec):
    return G.Content(spec[0], dict(spec[1]))


# =============================================================================================== A1: the LP (2.4)
def knapsack(vals, caps):
    order = np.argsort(vals)[::-1]
    rem, tot = 1.0, 0.0
    for i in order:
        f = min(caps[i], rem)
        tot += f * vals[i]
        rem -= f
        if rem <= 1e-15:
            break
    return tot


def lp_data(c):
    pairs = G.rule_pairs(c)
    lpp = G.lp_pairs(c, pairs)
    links = G.link_sets(c, pairs)
    M = len(c.mults)
    wvars = [(s, p) for s in range(M) for p in lpp[s]]
    nw = len(wvars)
    tv = {}
    for s in range(M):
        for r in c.keys:
            v = np.zeros(nw)
            for q, (s2, p) in enumerate(wvars):
                if s2 == s and r in p:
                    v[q] += 1.0
            tv[(s, r)] = v
    Tv = {s: sum(tv[(s, r)] for r in c.keys) for s in range(M)}
    rows = []
    for s, m in enumerate(c.mults):
        if not lpp[s]:
            continue
        Rs = sorted(set(itertools.chain.from_iterable(lpp[s])), key=c.keys.index)
        Ds = sum(c.types[r].d * c.N[r] for r in Rs)
        phi = {r: (1.0 if (r, r) in lpp[s] else 0.5) for r in Rs}
        delta = 0.0 if s in links[s] else 1.0
        K = {f: knapsack([float(c.types[r].cas[f]) for r in Rs], [phi[r] for r in Rs]) for f in FACT}
        wrow = Tv[s] * (1.0 / m.nreal + delta / Ds)
        for tau in links[s]:
            for r in Rs:
                wrow = wrow - phi[r] / c.types[r].d * tv[(tau, r)]
        arow = np.array([-6 * K[f] for f in FACT])
        rows.append({'s': s, 'arow': arow, 'wrow': wrow, 'Rs': Rs, 'Ds': Ds, 'phi': phi, 'delta': delta, 'K': K})
    trow = {r: sum(tv[(s, r)] for s in range(M)) for r in c.keys}
    Srow = {a: sum(float(c.types[r].cas[a]) * trow[r] for r in c.keys) / DG[a] for a in FACT}
    return {'wvars': wvars, 'nw': nw, 'rows': rows, 'Srow': Srow, 'links': links, 'lpp': lpp, 'pairs': pairs,
            'Tv': Tv}


def lp_solve(c, D=None):
    D = D or lp_data(c)
    nw = D['nw']
    nv = 3 + nw + 1
    Aub, bub = [], []
    for row in D['rows']:
        Aub.append(np.concatenate([row['arow'], row['wrow'], [0.0]]))
        bub.append(0.0)
    b1 = {(a, b): float(c.b1[(a, b)]) for a in FACT for b in FACT}
    for a in c.NAF:
        Aub.append(np.concatenate([[-b1[(a, b)] for b in FACT], -D['Srow'][a], [1.0]]))
        bub.append(0.0)
    Aeq = np.zeros((1, nv))
    Aeq[0, :3] = 1.0
    cvec = np.zeros(nv)
    cvec[-1] = -1.0
    bounds = [(0, None)] * (3 + nw) + [(None, None)]
    res = linprog(cvec, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=Aeq, b_eq=[1.0], bounds=bounds, method='highs')
    out = {'status': int(res.status), 'message': res.message}
    if res.status == 0:
        z = -res.fun
        dual = float(res.eqlin.marginals[0])
        out.update({'z': z, 'alpha': res.x[:3].tolist(), 'dual_gap': abs(res.fun - dual),
                    'certified': bool(z < -1e-6 and abs(res.fun - dual) <= 1e-9 * max(1.0, abs(z)))})
        w = res.x[3:3 + nw]
        out['S'] = {a: float(D['Srow'][a] @ w) for a in FACT}
    else:
        out.update({'z': None, 'certified': False})
    # the point alpha = 0
    A0, b0_ = [], []
    for row in D['rows']:
        A0.append(row['wrow'])
        b0_.append(0.0)
    if D['rows'] and nw:
        Aeq0 = np.array([sum(D['Tv'][s] for s in range(len(c.mults)))])
        r0 = linprog(np.zeros(nw), A_ub=np.array(A0), b_ub=np.array(b0_), A_eq=Aeq0, b_eq=[1.0],
                     bounds=[(0, None)] * nw, method='highs')
        out['alpha0_status'] = int(r0.status)
        out['alpha0_certified'] = bool(r0.status == 2)
    else:
        out['alpha0_status'] = -1
        out['alpha0_certified'] = True
    return out, D


def lp_fixed_alpha(c, alpha, a_obj):
    """Maximise S_a over the relaxation at a fixed alpha (used by K2)."""
    D = lp_data(c)
    nw = D['nw']
    Aub = [row['wrow'] for row in D['rows']]
    bub = [-float(row['arow'] @ alpha) for row in D['rows']]
    res = linprog(-D['Srow'][a_obj], A_ub=np.array(Aub), b_ub=np.array(bub), bounds=[(0, None)] * nw, method='highs')
    return -res.fun, res


# =============================================================================================== controls
def k1_sm():
    hdr('K1  Standard Model with the explicit engine (b0, b1, top terms)')
    T3, S2 = G.sun_fund(3), G.spin(1)
    fields = [('Q', '3', 2, Fr(1, 6)), ('uc', '3b', 1, Fr(-2, 3)), ('dc', '3b', 1, Fr(1, 3)), ('L', '1', 2, Fr(-1, 2)),
              ('ec', '1', 1, Fr(1))]

    def g3(n):
        return {'1': [np.zeros((1, 1), complex)] * 8, '3': T3, '3b': [-t.conj() for t in T3]}[n]

    def g2(d):
        return S2 if d == 2 else [np.zeros((1, 1), complex)] * 3
    blocks = []
    for fam in range(3):
        for name, c3, d2, Y in fields:
            a, b = g3(c3), g2(d2)
            n3, n2 = a[0].shape[0], b[0].shape[0]
            gens = {'1': [np.sqrt(3 / 5) * float(Y) * np.eye(n3 * n2)], '2': [np.kron(np.eye(n3), t) for t in b],
                    '3': [np.kron(t, np.eye(n2)) for t in a]}
            blocks.append((name, fam, n3 * n2, gens))
    off, o = {}, 0
    for name, fam, d, gens in blocks:
        off[(name, fam)] = o
        o += d
    nF = o

    def full(f, A):
        return sparse.block_diag([sparse.csr_matrix(gens[f][A]) for _, _, _, gens in blocks]).toarray()
    tH = {'1': [np.sqrt(3 / 5) * 0.5 * np.eye(2, dtype=complex)], '2': S2, '3': [np.zeros((2, 2), complex)] * 8}
    th = {f: [G.Multiplet._realify(t) for t in tH[f]] for f in tH}
    factors = [('1', 0, 1, [full('1', 0)], th['1']), ('2', 2, 3, [full('2', A) for A in range(3)], th['2']),
               ('3', 3, 8, [full('3', A) for A in range(8)], th['3'])]
    gauge = E.Gauge(factors)
    b0, b1 = gauge.b_coefficients()
    exp0 = {'1': -41 / 10, '2': 19 / 6, '3': 7.0}
    expB = [[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]]
    d0 = max(abs(b0[f] - exp0[f]) for f in '123')
    d1 = max(abs(-b1[(f, g)] - expB[i][j]) for i, f in enumerate('123') for j, g in enumerate('123'))
    ctrl('K1 b0 = (-41/10, 19/6, 7)', d0 < 1e-10, f'max dev {d0:.1e}')
    ctrl('K1 -b1 = Machacek-Vaughn matrix', d1 < 1e-10, f'max dev {d1:.1e}')
    eps = np.array([[0, 1], [-1, 0]])

    def coupling(kind):
        C = np.zeros((nF, nF, 2), complex)
        if kind == 'top':
            ou, oq = off[('uc', 2)], off[('Q', 2)]
            for a_ in range(3):
                for al in range(2):
                    for be in range(2):
                        C[ou + a_, oq + 2 * a_ + al, be] = eps[al, be]
        else:
            od, oq = off[('dc', 2)], off[('Q', 2)]
            for a_ in range(3):
                for al in range(2):
                    C[od + a_, oq + 2 * a_ + al, al] = 1.0
        C = C + np.transpose(C, (1, 0, 2))
        if kind == 'top':
            return [C[:, :, b] / np.sqrt(2) for b in range(2)] + [1j * C[:, :, b] / np.sqrt(2) for b in range(2)]
        return [C[:, :, b] / np.sqrt(2) for b in range(2)] + [-1j * C[:, :, b] / np.sqrt(2) for b in range(2)]
    Yt, Yb = coupling('top'), coupling('bottom')
    rng = np.random.default_rng(20261102)
    worst_b, worst_S, worst_tb = 0, 0, 0
    for trial in range(3):
        yt, yb = rng.uniform(0.3, 1.2), rng.uniform(0.2, 0.9)
        al = {f: rng.uniform(0.01, 0.3) for f in '123'}
        Y = [sparse.csr_matrix(yt * y) for y in Yt]
        B = E.beta_Y(Y, al, gauge)
        byt = (sum(np.vdot(Yt[a], B[a]) for a in range(4)) / sum(np.vdot(Yt[a], Yt[a]) for a in range(4))).real
        exp = yt * (4.5 * yt ** 2 - 17 / 20 * al['1'] - 9 / 4 * al['2'] - 8 * al['3'])
        worst_b = max(worst_b, abs(byt - exp) / abs(exp))
        _, Y2F, _, _ = E.yukawa_pieces(Y)
        S = E.S_shift(Y2F, gauge)
        worst_S = max(worst_S, max(abs(S[f] / yt ** 2 - v) for f, v in zip('123', (1.7, 1.5, 2.0))))
        # additional (reported) check of the vertex term: top and bottom together
        Y2 = [sparse.csr_matrix(yt * a + yb * b) for a, b in zip(Yt, Yb)]
        B2 = E.beta_Y(Y2, al, gauge)
        bt = (sum(np.vdot(Yt[a], B2[a]) for a in range(4)) / sum(np.vdot(Yt[a], Yt[a]) for a in range(4))).real
        bb = (sum(np.vdot(Yb[a], B2[a]) for a in range(4)) / sum(np.vdot(Yb[a], Yb[a]) for a in range(4))).real
        et = yt * (4.5 * yt ** 2 + 1.5 * yb ** 2 - 17 / 20 * al['1'] - 9 / 4 * al['2'] - 8 * al['3'])
        eb = yb * (4.5 * yb ** 2 + 1.5 * yt ** 2 - 1 / 4 * al['1'] - 9 / 4 * al['2'] - 8 * al['3'])
        worst_tb = max(worst_tb, abs(bt - et) / abs(et), abs(bb - eb) / abs(eb))
    ctrl('K1 top two-loop gauge coefficients (17/10, 3/2, 2)', worst_S < 1e-10, f'max dev {worst_S:.1e}')
    ctrl('K1 beta_yt = yt (9/2 yt^2 - 17/20 g1^2 - 9/4 g2^2 - 8 g3^2)', worst_b < 1e-10, f'max rel dev {worst_b:.1e}')
    line('K1 (additional, reported) top + bottom: 9/2 y^2 + 3/2 y\'^2 (vertex term)', worst_tb < 1e-10,
         f'max rel dev {worst_tb:.1e}')
    return {'b0': b0, 'b1': {f'{a}{b}': v for (a, b), v in b1.items()}, 'dev': [d0, d1, worst_S, worst_b, worst_tb]}


def toy_content(NF):
    return G.Content('toy', {}, custom=({('4', 0, 0): NF, ('4b', 0, 0): NF},
                                        [G.Multiplet('S', '10', 0, 0, 'complex', 'complex')], f'SPS-0 toy NF={NF}'))


def k2_sps0():
    hdr('K2  SPS-0 reproduced (SU(4) only, one complex 10, NF vector-like pairs)')
    out = {}
    ok_all = True
    for NF, both_log, b1_log in ((21, -214.28, -239.417), (22, -231.24, -256.5)):
        c = toy_content(NF)
        b0 = c.b0['4']
        b1 = float(c.b1[('4', '4')])
        ok0 = b0 == Fr(41 - 2 * NF, 3)
        S = G.structures(c)
        X = E.Explicit(c)
        alpha = {'4': 1.0, 'L': 0.0, 'R': 0.0}
        # democratic both branch: F = y I_NF on both structures; beta = y (A y^2 - B) -> two evaluations
        vals = []
        for y in (0.5, 1.0):
            F = [y * np.eye(NF) for _ in S]
            Y = X.assemble(S, F)
            dF = X.project(E.beta_Y(Y, alpha, X.gauge), S)
            vals.append(np.trace(dF[0]).real / NF / y)
        A = (vals[1] - vals[0]) / (1.0 - 0.25)
        Bc = A * 0.25 - vals[0]
        ystar = np.sqrt(Bc / A)
        F = [ystar * np.eye(NF) for _ in S]
        Y = X.assemble(S, F)
        dF = X.project(E.beta_Y(Y, alpha, X.gauge), S)
        resid = max(np.abs(d).max() for d in dF)
        _, Y2F, _, _ = E.yukawa_pieces(Y)
        shift = E.S_shift(Y2F, X.gauge)['4']
        bound, _ = lp_fixed_alpha(c, np.array([1.0, 0.0, 0.0]), '4')
        sps0_shift = both_log - b1_log
        okb = abs(b1 - b1_log) < 1e-3 if NF == 21 else abs(b1 + 256.5) < 1e-10
        ok = ok0 and okb and abs(b1 + shift - both_log) < 0.01 and abs(bound - sps0_shift) < 0.01 \
            and abs(bound - shift) < 1e-8 and resid < 1e-10
        ok_all &= ok
        ctrl(f'K2 NF={NF}: b0 = {b0}, b1 = {b1:.4f}, "both" denominator {b1 + shift:.4f} (log {both_log}), '
             f'A1 bound {bound:.5f} = FP shift {shift:.5f} (SPS-0 {sps0_shift:.3f})', ok,
             f'FP residual {resid:.1e}; |bound - shift| = {abs(bound - shift):.1e}')
        out[NF] = {'b0': str(b0), 'b1': b1, 'shift': shift, 'bound': bound, 'both': b1 + shift}
    return out


def k3_b():
    hdr('K3  b0 table (NC sec. 2.1) and the b1 values of PROTOCOL 0.4, from the explicit engine')
    fam = dict(G.BASE_FERMIONS)
    mk = G.make_multiplet
    cases = [('strict K2 minimal', G.Content('B0', {}), (Fr(14, 3), Fr(-11, 3), Fr(-11, 3))),
             ('no LR partner', G.Content('x', {}, custom=(fam, [mk('DR'), mk('Phi')], 'noLR')), (Fr(23, 3), Fr(3), Fr(-11, 3))),
             ('+ complex (15,2,2)', G.Content('BSc', {}), (Fr(-2, 3), Fr(-26, 3), Fr(-26, 3))),
             ('product form', G.Content('x', {}, custom=(fam, [G.Multiplet('X1', '4', 0, 1, 'complex', 'complex'),
                                                             G.Multiplet('X2', '4', 1, 0, 'complex', 'complex'),
                                                             mk('Phi')], 'product')), (Fr(10), Fr(7, 3), Fr(7, 3)))]
    out = {}
    for name, c, exp in cases:
        X = E.Explicit(c)
        b0e, b1e = X.gauge.b_coefficients()
        got = tuple(c.b0[a] for a in FACT)
        dev = max(abs(b0e[a] - float(c.b0[a])) for a in FACT)
        dev1 = max(abs(b1e[k] - float(c.b1[k])) for k in c.b1)
        ctrl(f'K3 {name}: b0 = {tuple(str(x) for x in got)}', got == exp and dev < 1e-10 and dev1 < 1e-10,
             f'expected {tuple(str(x) for x in exp)}; explicit-vs-exact {dev:.1e} / {dev1:.1e}')
        out[name] = {'b0': [str(x) for x in got]}
    exp1 = {'B0': (Fr(-584, 3), Fr(-765, 2), Fr(-3)), 'BSr': (Fr(-1363, 6), Fr(-1005, 2), Fr(-51, 2)),
            'BSc': (Fr(-779, 3), Fr(-1245, 2), Fr(-48))}
    for b, e in exp1.items():
        c = G.Content(b, {})
        got = (c.b1[('R', 'R')], c.b1[('R', '4')], c.b1[('R', 'L')])
        ctrl(f'K3 {b}: (b1_RR, b1_R4, b1_RL) = {tuple(str(x) for x in got)}', got == e, f'0.4 values {tuple(str(x) for x in e)}')
    return out


K4_CONTENTS = [('B0', ()), ('BSr', ()), ('BSc', ()), ('B0', (('V1', 2),)), ('B0', (('V3', 2),)), ('B0', (('V6', 2),))]


def rand_F(S, Ncop, rng):
    F = []
    for st in S:
        Nr, Ns = Ncop[st['r']], Ncop[st['s']]
        M = (rng.normal(size=(Nr, Ns)) + 1j * rng.normal(size=(Nr, Ns))) / np.sqrt(2)
        if st['r'] == st['s']:
            M = 0.5 * (M + st['sym'] * M.T)
        F.append(M)
    return F


def k4_k5():
    hdr('K4  Lemma P, (B1)-(B4) and the link sets on random gauge-invariant tensors;  K5  family RGEs vs explicit')
    rng = np.random.default_rng(20261104)
    numeric_links = {}
    k4 = {}
    worst5, worst_cl = 0.0, 0.0
    nonvac = False
    for spec in K4_CONTENTS:
        c = make(spec)
        S = G.structures(c)
        X = E.Explicit(c)
        fr = R.FamilyRGE(c, S)
        pairs = G.rule_pairs(c)
        links = G.link_sets(c, pairs)
        wid, wb, wl = 0.0, 0.0, 0.0
        nl = set()
        for trial in range(5):
            F = rand_F(S, X.Ncop, rng)
            alpha = dict(zip(FACT, rng.uniform(0.05, 1.0, 3)))
            Y = X.assemble(S, F)
            P, Y2F = X.lemma_pieces(Y, alpha)
            for s, p in enumerate(P):
                n_s = c.mults[s].nreal
                rhs = p['TrY2Y2s'] + sum(p['V'].values()) + p['Y2Snorm2'] - p['gauge6']
                wid = max(wid, abs(p['contraction'] - rhs) / max(1.0, abs(p['contraction'])))
                scale = max(1.0, p['T'] ** 2)
                b1v = p['T'] ** 2 / n_s - p['Y2Snorm2']
                b2v = sum(p['t'][r] ** 2 / (c.types[r].d * c.N[r]) for r in c.keys) - np.real(p['cross'][s])
                b3v = max(np.real(p['cross'][t]) - sum(P[t]['t'][r] * p['t'][r] / c.types[r].d for r in c.keys)
                          for t in range(len(P)))
                b4v = max(abs(p['V'][t]) - 2 * np.real(p['cross'][t]) for t in range(len(P)))
                wb = max(wb, b1v / scale, b2v / scale, b3v / scale, b4v / scale)
                for t in range(len(P)):
                    cr = max(abs(p['cross'][t]), 1e-300)
                    if abs(p['V'][t]) > 1e-10 * max(cr, 1e-12 * scale):
                        nl.add((s, t))
                    if t not in links[s]:
                        wl = max(wl, abs(p['V'][t]) / max(cr, 1e-30 * scale) if cr > 1e-14 * scale else abs(p['V'][t]) / scale)
                    elif abs(p['V'][t]) > 1e-3 * cr:
                        nonvac = True
        numeric_links[c.label] = (nl, links)
        ok = wid < 1e-10 and wb < 1e-10 and wl < 1e-12
        ctrl(f'K4 {c.label}: contraction identity, (B1)-(B4), unlinked V = 0', ok,
             f'identity {wid:.1e}; bound violation {wb:.1e}; unlinked |V|/Tr {wl:.1e}')
        k4[c.label] = {'identity': wid, 'bounds': wb, 'unlinked': wl, 'links': [sorted(l) for l in links]}
        # K5: family vs explicit at 10 random points
        w5 = 0.0
        for trial in range(10):
            F = rand_F(S, X.Ncop, rng)
            alpha = dict(zip(FACT, rng.uniform(0.05, 1.0, 3)))
            Y = X.assemble(S, F)
            dFx = X.project(E.beta_Y(Y, alpha, X.gauge), S)
            dFf = fr.beta(F, alpha)
            w5 = max(w5, max(np.abs(a - b).max() for a, b in zip(dFx, dFf)) / max(np.abs(a).max() for a in dFx))
        # closure of the democratic reduced form against the family RGE at small rho
        wcl = 0.0
        for rho in (1, 2, 3, 4):
            act = [k for k, st in enumerate(S) if c.N[st['r']] >= rho and c.N[st['s']] >= rho
                   and not (st['sym'] == -1 and rho % 2)]
            if not act:
                continue
            Eall = ['J' if st['sym'] == -1 else 'I' for st in S]
            red = ReducedActive(fr, Eall, rho, act)
            for trial in range(3):
                y = rng.normal(size=len(act)) + 1j * rng.normal(size=len(act))
                a = rng.uniform(0.1, 1.0, 3)
                F = full_F(S, Eall, act, y, rho)
                dF = fr.beta(F, dict(zip(FACT, a)))
                bf = np.array([np.trace(Emat(Eall[k], rho).T @ dF[k]) / rho for k in act])
                res = max(np.abs(dF[k] - bf[q] * Emat(Eall[k], rho)).max() for q, k in enumerate(act))
                br = red.beta(y, a)
                sc = max(np.abs(bf).max(), 1e-30)
                wcl = max(wcl, np.abs(br - bf).max() / sc, res / sc, np.abs(red.other(y)).max() / sc)
        worst5, worst_cl = max(worst5, w5), max(worst_cl, wcl)
        ctrl(f'K5 {c.label}: family RGEs vs explicit engine; democratic closure', w5 < 1e-10 and wcl < 1e-10,
             f'rel {w5:.1e}; closure {wcl:.1e}')
    line('K4 non-vacuity: some linked (sigma, tau) has |V| > 1e-3 Tr', nonvac)
    if not nonvac:
        FAILS.append('K4 non-vacuity')
    return k4, numeric_links, {'k5': worst5, 'closure': worst_cl}


def k6_rules(numeric_links):
    hdr('K6  pair rules against Clebsch null spaces (all type pairs, all multiplets); link rules against K4 numerics')
    keys = list(G.TYPE_ORDER)
    c = G.Content('all', {}, custom=({k: 2 for k in keys},
                                     [G.make_multiplet(m) for m in ('DR', 'DL', 'Phi', 'Sr', 'Sc')], 'all types'))
    bad, n = [], 0
    worst_inv, min_gap = 0.0, np.inf
    for mi, m in enumerate(c.mults):
        for i, rk in enumerate(keys):
            for sk in keys[i:]:
                rule = G.rule_couplings(m, rk, sk)
                fin, dims, gaps = G.clebsch(c, mi, rk, sk)
                n += 1
                kinds_rule = sorted((k, s) for k, s in rule)
                kinds_num = sorted((k, s) for k, s, _ in fin)
                rdims = {k: sum(1 for kk, _ in rule if kk == k) for k in dims}
                if kinds_rule != kinds_num or any(rdims[k] != dims[k] for k in dims):
                    bad.append((m.name, m.field, rk, sk, kinds_rule, kinds_num, dims))
                for _, _, C in fin:
                    worst_inv = max(worst_inv, G.check_invariance(c, mi, rk, sk, C))
                for kept, dropped in gaps:
                    if dropped > 0:
                        min_gap = min(min_gap, kept / max(dropped, 1e-300))
    ctrl(f'K6 pair rules = Clebsch null spaces for {n} (multiplet, pair) cases', not bad,
         f'{len(bad)} disagreements; invariance residual {worst_inv:.1e}; smallest kept/dropped singular ratio '
         f'{min_gap:.1e}')
    for b in bad[:10]:
        say('   disagreement:', b)
    okl, extra = True, []
    for label, (nl, links) in numeric_links.items():
        for (s, t) in nl:
            if t not in links[s]:
                okl = False
                say('   numerically nonzero V outside the rule set:', label, s, t)
        for s, L in enumerate(links):
            for t in L:
                if (s, t) not in nl:
                    extra.append((label, s, t))
    ctrl('K6 every numerically nonzero V_sigma,tau lies in the rule link set', okl)
    say('   rule-set pairs with V = 0 on all K4 tensors (allowed):', extra if extra else 'none')
    return {'cases': n, 'disagreements': [str(b) for b in bad], 'extra_link_pairs': [str(e) for e in extra]}


def k7_lp():
    hdr('K7  linprog on a toy LP')
    res = linprog([-1, -1], A_ub=[[1, 2], [3, 1]], b_ub=[4, 6], bounds=[(0, None)] * 2, method='highs')
    ok = res.status == 0 and abs(-res.fun - 2.8) < 1e-12 and np.allclose(res.x, [1.6, 1.2])
    ctrl('K7 toy LP optimum 14/5 at (8/5, 6/5)', ok, f'{-res.fun:.15f} at {res.x}')


# =============================================================================================== A2 / A3 machinery
def Emat(e, rho):
    if e == 'I':
        return np.eye(rho)
    h = rho // 2
    J = np.zeros((rho, rho))
    J[:h, h:] = np.eye(h)
    J[h:, :h] = -np.eye(h)
    return J


def full_F(S, Eall, act, y, rho):
    F = [np.zeros((rho, rho), complex) for _ in S]
    for q, k in enumerate(act):
        F[k] = y[q] * Emat(Eall[k], rho)
    return F


class ReducedActive:
    """The reduced form restricted to the active structures (others are zero), re-indexed."""

    def __init__(self, fr, Eall, rho, act):
        full = R.Reduced(fr, Eall, rho)
        pos = {k: q for q, k in enumerate(act)}
        self.ns = len(act)

        def sub(n, i, j, m, c):
            keep = np.array([all(x in pos for x in t) for t in zip(n, i, j, m)], bool) if n.size else np.zeros(0, bool)
            f = np.vectorize(lambda x: pos[x])
            if not keep.any():
                z = np.zeros(0, int)
                return z, z, z, z, np.zeros(0, complex)
            return f(n[keep]), f(i[keep]), f(j[keep]), f(m[keep]), c[keep]
        self.n, self.i, self.j, self.m, self.c = sub(full.n, full.i, full.j, full.m, full.c)
        self.on, self.oi, self.oj, self.om, self.oc = sub(full.on, full.oi, full.oj, full.om, full.oc)
        self.gc = full.gc[act]

    beta = R.Reduced.beta
    other = R.Reduced.other
    jac = R.Reduced.jac


def sol_metrics(c, fr, links, F, ahat, scale_alpha=1.0):
    """S_a, L_a and the X2 checks at a solution (alpha normalised to |alpha|_1 = 1, or alpha = 0)."""
    t, T, tr, S = fr.weights(F)
    b1 = {(a, b): float(c.b1[(a, b)]) for a in FACT for b in FACT}
    L = {a: sum(b1[(a, b)] * ahat[q] for q, b in enumerate(FACT)) + S[a] for a in FACT}
    alpha = dict(zip(FACT, ahat))
    lem = fr.lemma(F, alpha)
    ch = {r: sum(alpha[f] * float(c.types[r].cas[f]) for f in FACT) for r in c.keys}
    viol = 0.0
    scale = max(1.0, sum(T.values()) ** 2)
    for s, p in enumerate(lem):
        n_s = c.mults[s].nreal
        b1v = T[s] ** 2 / n_s - p['Y2Snorm2']
        b2v = sum(t[s][r] ** 2 / (c.types[r].d * c.N[r]) for r in c.keys) - np.real(p['cross'][s])
        b3v = max(np.real(p['cross'][q]) - sum(t[q][r] * t[s][r] / c.types[r].d for r in c.keys) for q in range(len(lem)))
        b4v = max(abs(p['Vt'][q]) - 2 * np.real(p['cross'][q]) for q in range(len(lem)))
        delta = 0.0 if s in links[s] else 1.0
        rsig = (T[s] ** 2 / n_s + delta * sum(t[s][r] ** 2 / (c.types[r].d * c.N[r]) for r in c.keys)
                - sum(t[q][r] * t[s][r] / c.types[r].d for q in links[s] for r in c.keys)
                - 6 * sum(ch[r] * t[s][r] for r in c.keys))
        viol = max(viol, b1v / scale, b2v / scale, b3v / scale, b4v / scale, rsig / scale)
    lemP = max(abs(p['lhs'] - (p['TrY2Y2s'] + p['V'] + p['Y2Snorm2'])) / max(1.0, abs(p['lhs'])) for p in lem)
    return S, L, viol, lemP


def a2_worker(spec):
    t0 = time.time()
    c = make(spec)
    S = G.structures(c)
    fr = R.FamilyRGE(c, S)
    pairs = G.rule_pairs(c)
    links = G.link_sets(c, pairs)
    rhos = sorted({1, 2, 3} | {N for _, N in spec[1]})
    Eall = ['J' if st['sym'] == -1 else 'I' for st in S]
    grid = simplex_grid(6)
    res = {'spec': spec, 'label': c.label, 'NAF': c.NAF, 'rho': {}, 'nstruct': len(S)}
    best = -np.inf
    nuv = []
    for rho in rhos:
        act = [k for k, st in enumerate(S) if c.N[st['r']] >= rho and c.N[st['s']] >= rho
               and not (st['sym'] == -1 and rho % 2)]
        if not act:
            res['rho'][rho] = {'active': 0}
            continue
        red = ReducedActive(fr, Eall, rho, act)
        rng = np.random.default_rng(1)
        clos = 0.0
        for _ in range(3):
            y = rng.normal(size=len(act)) + 1j * rng.normal(size=len(act))
            a = rng.uniform(0.1, 1.0, 3)
            clos = max(clos, np.abs(red.other(y)).max() / max(np.abs(red.beta(y, a)).max(), 1e-30))
        if clos > 1e-10:
            res['rho'][rho] = {'active': len(act), 'closure': clos, 'undecided': True}
            continue
        n = len(act)
        sob = qmc.Sobol(d=2 * n, scramble=True, seed=20261102).random(32) * 6 - 3
        sols = {}
        for gi, ahat in enumerate(grid + [np.zeros(3)]):
            zero = not ahat.any()

            def fun(x):
                y = x[:n] + 1j * x[n:]
                b = red.beta(y, ahat)
                r = np.concatenate([b.real, b.imag])
                # alpha = 0: the normalisation |y| = 1. Otherwise one zero residual, so the system is never square:
                # scipy 1.16.2's MINPACK can crash (access violation) on square systems with singular Jacobians.
                return np.concatenate([r, [np.sum(np.abs(y) ** 2) - 1.0 if zero else 0.0]])

            def jac(x):
                y = x[:n] + 1j * x[n:]
                dy, dyb = red.jac(y, ahat)
                dx, dxi = dy + dyb, 1j * (dy - dyb)
                J = np.block([[dx.real, dxi.real], [dx.imag, dxi.imag]])
                last = np.concatenate([2 * x[:n], 2 * x[n:]]) if zero else np.zeros(2 * n)
                return np.vstack([J, last])
            for x0 in sob:
                if zero:
                    x0 = x0 / np.linalg.norm(x0)
                try:
                    r = least_squares(fun, x0, jac=jac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                      max_nfev=4000)
                except Exception:
                    continue
                y = r.x[:n] + 1j * r.x[n:]
                b = red.beta(y, ahat)
                ny = np.linalg.norm(y)
                if np.linalg.norm(b) >= 1e-12 * (1 + ny ** 3) or (zero and abs(ny ** 2 - 1) > 1e-10):
                    continue
                F = full_F(S, Eall, act, y, rho)
                Sv, L, viol, lemP = sol_metrics(c, fr, links, F, ahat)
                key = (gi, round(L['4'], 8), round(L['L'], 8), round(L['R'], 8), round(float(ny ** 2), 8))
                if key in sols:
                    continue
                mL = min(L[a] for a in c.NAF)
                ok_uv = (all(Sv[a] > 1e-12 for a in c.NAF) and ny > 1e-6) if zero else mL > 0
                two = -sum(float(c.b1[('R', b)]) * ahat[q] for q, b in enumerate(FACT))
                sols[key] = {'grid': gi, 'ahat': ahat.tolist(), 'L': L, 'minL': mL, 'S': Sv, 'y2': float(ny ** 2),
                             'nuv': bool(ok_uv), 'x2': viol, 'lemP': lemP,
                             'ratioR': (Sv['R'] / two) if two > 1e-12 else None}
        vals = list(sols.values())
        mx = max([v['minL'] for v in vals if v['grid'] < len(grid)], default=None)
        res['rho'][rho] = {'active': n, 'closure': clos, 'nsol': len(vals), 'max_minL': mx,
                           'nuv': [v for v in vals if v['nuv']], 'x2': max([v['x2'] for v in vals], default=0.0),
                           'lemP': max([v['lemP'] for v in vals], default=0.0),
                           'ratioR': max([v['ratioR'] for v in vals if v['ratioR'] is not None], default=None),
                           'sols': [(v['grid'], v['minL'], v['L']['4'], v['L']['L'], v['L']['R'], v['y2']) for v in vals]}
        if mx is not None:
            best = max(best, mx)
        nuv += res['rho'][rho]['nuv']
    res['best'] = best
    res['nuv'] = nuv
    res['undecided'] = any(v.get('undecided') for v in res['rho'].values())
    res['time'] = time.time() - t0
    return res


_A3_CACHE = {}


def a3_setup(base):
    if base not in _A3_CACHE:
        c = make((base, ()))
        S = G.structures(c)
        fr = R.FamilyRGE(c, S)
        links = G.link_sets(c, G.rule_pairs(c))
        idx = []
        for st in S:
            N = 3
            if st['r'] == st['s']:
                idx.append([(i, j) for i in range(N) for j in range(i, N)] if st['sym'] == 1 else
                           [(i, j) for i in range(N) for j in range(i + 1, N)])
            else:
                idx.append([(i, j) for i in range(N) for j in range(N)])
        _A3_CACHE[base] = (c, S, fr, links, idx)
    return _A3_CACHE[base]


def a3_worker(task):
    base, gi = task
    c, S, fr, links, idx = a3_setup(base)
    grid = simplex_grid(6)
    ahat = grid[gi]
    alpha = dict(zip(FACT, ahat))
    nvar = sum(len(ix) for ix in idx)

    def toF(x):
        z = x[:nvar] + 1j * x[nvar:]
        F, o = [], 0
        for st, ix in zip(S, idx):
            M = np.zeros((3, 3), complex)
            for (i, j) in ix:
                M[i, j] = z[o]
                if st['r'] == st['s'] and i != j:
                    M[j, i] = st['sym'] * z[o]
                o += 1
            F.append(M)
        return F

    def fun(x):
        dF = fr.beta(toF(x), alpha)
        v = np.concatenate([np.array([d[i, j] for (i, j) in ix]) for d, ix in zip(dF, idx)])
        return np.concatenate([v.real, v.imag, [0.0]])     # one zero residual: never square (see a2_worker)
    rng = np.random.default_rng(20261103 + 1000 * list(G.BASES).index(base) + gi)
    sols = {}
    for start in range(32):
        x0 = rng.normal(scale=np.sqrt(1 / 6), size=2 * nvar)
        try:
            r = least_squares(fun, x0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200 * (2 * nvar + 1))
        except Exception:
            continue
        F = toF(r.x)
        ny = np.sqrt(sum(np.sum(np.abs(f) ** 2) for f in F))
        if np.linalg.norm(fun(r.x)) >= 1e-12 * (1 + ny ** 3):
            continue
        Sv, L, viol, lemP = sol_metrics(c, fr, links, F, ahat)
        key = (round(L['4'], 8), round(L['L'], 8), round(L['R'], 8), round(float(ny ** 2), 8))
        if key in sols:
            continue
        two = -sum(float(c.b1[('R', b)]) * ahat[q] for q, b in enumerate(FACT))
        mL = min(L[a] for a in c.NAF)
        sols[key] = {'grid': gi, 'minL': mL, 'L': L, 'S': Sv, 'y2': float(ny ** 2), 'nuv': bool(mL > 0), 'x2': viol,
                     'lemP': lemP, 'ratioR': (Sv['R'] / two) if two > 1e-12 else None}
    return base, gi, list(sols.values())


# =============================================================================================== checkpoints
# A2 and A3 results are appended to JSON-lines files as they complete, so an interrupted run resumes without
# recomputing them. Each task is deterministic (fixed seeds), so a resumed run reproduces an uninterrupted one.
CKPT_A2 = Cm.HERE / 'spsf_a2_checkpoint.jsonl'
CKPT_A3 = Cm.HERE / 'spsf_a3_checkpoint.jsonl'


def _spec_from_json(s):
    return (s[0], tuple(tuple(x) for x in s[1]))


def ckpt_load(path):
    out = {}
    if path.exists():
        for ln in path.read_text(encoding='utf-8').splitlines():
            r = json.loads(ln)
            r['spec'] = _spec_from_json(r['spec'])
            r['rho'] = {int(k): v for k, v in r['rho'].items()}
            out[r['spec']] = r
    return out


def ckpt_append(path, r):
    with open(path, 'a', encoding='utf-8') as fh:
        fh.write(json.dumps(Cm.conv(r)) + '\n')


def a2_line(r, tag=''):
    best = f"{r['best']:.4f}" if np.isfinite(r['best']) else 'none'
    say(f"  {r['label']:42s} structures {r['nstruct']:3d} best min L {best:>10s} "
        f"N_UV solutions {len(r['nuv'])} undecided {r['undecided']} ({r['time']:.0f} s){tag}")


# =============================================================================================== main
def main():
    Cm.startup(__file__)
    T0 = time.time()
    results = {'protocol_sha': Cm.PROTO_SHA}
    results['K1'] = k1_sm()
    results['K2'] = k2_sps0()
    results['K3'] = k3_b()
    k4, numeric_links, k5 = k4_k5()
    results['K4'], results['K5'] = k4, k5
    results['K6'] = k6_rules(numeric_links)
    k7_lp()
    hdr('CONTROLS')
    if FAILS:
        say('Failed controls:', FAILS)
        say('VERDICT: SPS-F-ERROR (a control failed; no test-set result is read)')
        results['verdict'] = 'SPS-F-ERROR'
        results['fails'] = FAILS
        Cm.save_json(Cm.HERE / 'spsf_results.json', results)
        return
    say(f'All controls PASS ({time.time() - T0:.0f} s).')

    # ---------------------------------------------------------------------------------------- A1
    hdr('PART A1  the relaxation LP over K_A1 (225 contents)')
    a1 = {}
    for spec in ka1_specs():
        c = make(spec)
        out, D = lp_solve(c)
        out['label'] = c.label
        out['NAF'] = c.NAF
        out['links'] = [sorted(l) for l in D['links']]
        out['b0'] = {a: str(c.b0[a]) for a in FACT}
        a1[spec] = out
        zs = f"{out['z']:.4f}" if out['z'] is not None else 'n/a'
        say(f"  {c.label:42s} NAF {''.join(c.NAF):4s} status {out['status']} z* {zs:>12s} "
            f"certified {out['certified']!s:5s} alpha=0 {'excluded' if out['alpha0_certified'] else 'NOT certified'}"
            f"  links {out['links']}")
    cert = [s for s in a1 if a1[s]['certified'] and a1[s]['alpha0_certified']]
    uncert = [s for s in a1 if s not in cert]
    say(f'A1: {len(cert)} certified, {len(uncert)} not certified.')
    results['A1'] = {str(k): v for k, v in a1.items()}

    # ---------------------------------------------------------------------------------------- A2
    hdr('PART A2  democratic ansatz: the bases and every content A1 does not certify')
    a2_specs = [s for s in [(b, ()) for b in G.BASES]] + [s for s in uncert if s[1]]
    a2_specs = list(dict.fromkeys(a2_specs))
    say(f'{len(a2_specs)} contents; {NWORK} workers')
    a2 = {}
    done = ckpt_load(CKPT_A2)
    for spec, r in done.items():
        if spec in a2_specs:
            a2[spec] = r
            a2_line(r, ' (checkpoint)')
    todo = [s for s in a2_specs if s not in a2]
    with mp.Pool(NWORK) as pool:
        for r in pool.imap_unordered(a2_worker, todo):
            a2[r['spec']] = r
            ckpt_append(CKPT_A2, r)
            a2_line(r)
    for spec in a2_specs:
        r = a2[spec]
        for rho, v in sorted(r['rho'].items()):
            if v.get('active'):
                mx = v.get('max_minL')
                mxs = f'{mx:.4f}' if mx is not None else 'n/a'
                rr = v.get('ratioR')
                rrs = f'{rr:.3f}' if rr is not None else 'n/a'
                say(f"    {r['label']:40s} rho {rho:2d}: active {v['active']:3d} closure {v.get('closure', 0):.1e} "
                    f"solutions {v.get('nsol', 0):5d} max min L {mxs:>10s} max S_R/two-loop {rrs:>7s} "
                    f"X2 {v.get('x2', 0):.1e} LemmaP {v.get('lemP', 0):.1e}")
    results['A2'] = {str(k): v for k, v in a2.items()}

    # ---------------------------------------------------------------------------------------- A3
    hdr('PART A3  general 3x3 flavour matrices on the bases')
    tasks = [(b, gi) for b in G.BASES for gi in range(len(simplex_grid(6)))]
    a3 = {b: [] for b in G.BASES}
    done3 = {}
    if CKPT_A3.exists():
        for ln in CKPT_A3.read_text(encoding='utf-8').splitlines():
            rec = json.loads(ln)
            done3[(rec['base'], rec['gi'])] = rec['sols']
    for (base, gi), sols in sorted(done3.items()):
        a3[base] += sols
    say(f'{len(done3)} of {len(tasks)} tasks from the checkpoint')
    todo3 = [t for t in tasks if t not in done3]
    with mp.Pool(NWORK) as pool:
        for base, gi, sols in pool.imap_unordered(a3_worker, todo3):
            a3[base] += sols
            with open(CKPT_A3, 'a', encoding='utf-8') as fh:
                fh.write(json.dumps(Cm.conv({'base': base, 'gi': gi, 'sols': sols})) + '\n')
    for b in G.BASES:
        sols = a3[b]
        mx = max([s['minL'] for s in sols], default=None)
        rr = max([s['ratioR'] for s in sols if s['ratioR'] is not None], default=None)
        say(f"  {b}: {len(sols)} solutions; max min L {mx if mx is None else round(mx, 4)}; N_UV solutions "
            f"{sum(s['nuv'] for s in sols)}; max S_R/two-loop {rr if rr is None else round(rr, 4)}; "
            f"X2 {max([s['x2'] for s in sols], default=0):.1e}; LemmaP {max([s['lemP'] for s in sols], default=0):.1e}")
    results['A3'] = a3

    # ---------------------------------------------------------------------------------------- A4
    hdr('PART A4  candidates')
    cands = [(str(s), v) for s in a2 for v in a2[s]['nuv']] + [(b, s) for b in a3 for s in a3[b] if s['nuv']]
    say(f'{len(cands)} solutions satisfy N_UV.')
    results['A4'] = {'n_candidates': len(cands)}
    if cands:
        say('A4 is required: the full 2-1 system must be solved from these solutions (see REPORT). No verdict yet.')

    # ---------------------------------------------------------------------------------------- cross-checks
    hdr('CROSS-CHECKS X1-X5')
    zB0 = a1[('B0', ())]['z']
    line('X1 B0 z* = -3557/42', abs(zB0 + 3557 / 42) < 1e-6, f'{zB0:.10f} vs {-3557 / 42:.10f}')
    pred_cert = {('B0', ()): True, ('BSr', ()): False, ('BSc', ()): False}
    for cls in ('V1', 'V2', 'V3', 'V4', 'V5'):
        for N in NS_LIST:
            pred_cert[('B0', ((cls, N),))] = True
    for N in NS_LIST:
        pred_cert[('B0', (('V6', N),))] = False
    for b in ('BSr', 'BSc'):
        for cls in CLASSES:
            for N in NS_LIST:
                pred_cert[(b, ((cls, N),))] = False
    mism = [str(s) for s, p in pred_cert.items() if (s in cert) != p]
    line('X1 certification pattern as predicted (sec. 4.3)', not mism, f'{len(mism)} mismatches: {mism[:12]}')
    x2 = max([v.get('x2', 0) for r in a2.values() for v in r['rho'].values()] + [s['x2'] for b in a3 for s in a3[b]])
    line('X2 every A2/A3 solution obeys Lemma P, (B1)-(B4), (R_sigma)', x2 < 1e-8, f'max violation {x2:.1e}')
    b0_sols = [s['minL'] for s in a3['B0']] + [m for v in a2[('B0', ())]['rho'].values()
                                               for (g, m, *_) in v.get('sols', []) if g < len(simplex_grid(6))]
    b0_sols = b0_sols or [-np.inf]
    line('X2 on B0 every solution has min L below z*', max(b0_sols) < zB0, f'max {max(b0_sols):.4f} vs z* {zB0:.4f}')
    # X3: L <-> R images among the A3 solutions of each base
    grid = simplex_grid(6)
    mirror = {gi: next(gj for gj, g in enumerate(grid) if np.allclose(g, [grid[gi][0], grid[gi][2], grid[gi][1]]))
              for gi in range(len(grid))}
    for b in G.BASES:
        sols = a3[b]
        sig = {(s['grid'], round(s['L']['4'], 6), round(s['L']['L'], 6), round(s['L']['R'], 6), round(s['y2'], 6))
               for s in sols}
        miss = sum(1 for s in sols if (mirror[s['grid']], round(s['L']['4'], 6), round(s['L']['R'], 6),
                                       round(s['L']['L'], 6), round(s['y2'], 6)) not in sig)
        line(f'X3 {b}: L <-> R image found for every A3 solution', miss == 0, f'{miss} of {len(sols)} without image')
    for b in G.BASES:
        a3m = max(s['minL'] for s in a3[b])
        a2m = a2[(b, ())]['rho'].get(3, {}).get('max_minL')
        line(f'X4 {b}: A3 max min L >= A2 (rho = 3)', a2m is None or a3m >= a2m - 1e-8,
             f'A3 {a3m:.6f}, A2 {a2m if a2m is None else round(a2m, 6)}, difference {a3m - (a2m or 0):.2e}')
    line('X5 SPS-0 limit (K2)', all(abs(v['bound'] - v['shift']) < 1e-8 for v in results['K2'].values()))

    # ---------------------------------------------------------------------------------------- verdict
    hdr('VERDICT')
    und = [r['label'] for r in a2.values() if r['undecided']]
    excluded_t = [s for s in a2 if not a2[s]['nuv'] and not a2[s]['undecided']]
    all_ok = all((s in cert) or (s in a2 and not a2[s]['nuv'] and not a2[s]['undecided']) or
                 (s in a2 and a2[s]['undecided']) for s in a1)
    a3_ok = not any(s['nuv'] for b in a3 for s in a3[b])
    if cands:
        verdict = 'SPS-F-CANDIDATE (A4 required)'
    elif all_ok and a3_ok and not und:
        verdict = 'SPS-F-DEAD'
    elif all_ok and a3_ok:
        verdict = 'SPS-F-DEAD with residue'
    else:
        verdict = 'undetermined'
    say(f'certified by A1: {len(cert)}; EXCLUDED-T by A2: {len(excluded_t)}; UNDECIDED: {und}')
    say('VERDICT:', verdict)
    results['verdict'] = verdict
    results['undecided'] = und
    results['runtime_s'] = time.time() - T0
    Cm.save_json(Cm.HERE / 'spsf_results.json', results)
    say(f'run finished {time.strftime("%Y-%m-%d %H:%M:%S")} ({time.time() - T0:.0f} s)')


if __name__ == '__main__':
    mp.freeze_support()
    main()
