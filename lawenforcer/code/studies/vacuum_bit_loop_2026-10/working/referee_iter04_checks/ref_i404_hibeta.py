"""Referee (iteration 4), I4-04: is the worst-factor beta really 52 (53.3) in every case at M = 3 |V1|?

The draft's run 4 printed only the eight most frequent optimal contents (47 of 248 cases). ref_i404.py re-solved all
248 and found worst betas 52-128. Here, for every case: (a) the minimax IP with a 60 s limit and its status; (b) for
every case whose optimum exceeds 53.34, a feasibility IP with all three betas <= 53.34 (300 s limit): status 2
(infeasible) proves that no content within the draft's beta exists for that case.
Twist counts and indices: the draft's tableau functions (copied), which ref_i404.py T1/T2 showed equal to the
Weyl-character values for all 317 K-types x 16 sectors.
"""
import os
import sys
import math
import time
import itertools

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, os.path.join(SR, "studies/ng_v5_sector_energetics_2026-10-15/working"))
import nge_common as N          # noqa: E402
import nge_sectors as S         # noqa: E402
import numpy as np              # noqa: E402
from scipy.optimize import milp, LinearConstraint, Bounds   # noqa: E402

T0 = time.time()


def ssyt_contents(shape, nmax):
    cells = [(i, j) for i, row in enumerate(shape) for j in range(row)]
    out = []
    T = {}

    def rec(k):
        if k == len(cells):
            c = [0] * nmax
            for v in T.values():
                c[v - 1] += 1
            out.append(tuple(c))
            return
        i, j = cells[k]
        lo = 1
        if j > 0:
            lo = max(lo, T[(i, j - 1)])
        if i > 0:
            lo = max(lo, T[(i - 1, j)] + 1)
        for v in range(lo, nmax + 1):
            T[(i, j)] = v
            rec(k + 1)
        T.pop((i, j), None)
    rec(0)
    return out


_W = {}


def w4(lab):
    if lab not in _W:
        _W[lab] = ssyt_contents([lab[0] + lab[1] + lab[2], lab[1] + lab[2], lab[2]], 4)
    return _W[lab]


def Tcount(rep, sec):
    lab, tl, tr = rep
    e, fl, fr = N.SU4[sec[0]], N.SU2[sec[1]], N.SU2[sec[2]]
    p4 = [sum(n * x for n, x in zip(c, e)) % 3 for c in w4(lab)]
    pl = [((tl - k) * fl[0] + k * fl[1]) % 3 for k in range(tl + 1)]
    pr = [((tr - k) * fr[0] + k * fr[1]) % 3 for k in range(tr + 1)]
    c4, cl, cr = ([p.count(k) for k in range(3)] for p in (p4, pl, pr))
    untw = sum(c4[i] * cl[j] * cr[k] for i in range(3) for j in range(3) for k in range(3) if (i + j + k) % 3 == 0)
    return len(p4) * len(pl) * len(pr) - untw


def indices(rep, fermion):
    lab, tl, tr = rep
    eB = N.SU4['B']
    i3 = 0.0
    n_eff = 0.0
    for c in w4(lab):
        tw = sum(n * x for n, x in zip(c, eB)) % 3 != 0
        n0 = (1 if tw else 2) if fermion else 1
        i3 += ((c[0] - c[1]) / 2) ** 2 * n0
        n_eff += n0
    TL = sum(((tl - 2 * k) / 2) ** 2 for k in range(tl + 1))
    TR = sum(((tr - 2 * k) / 2) ** 2 for k in range(tr + 1))
    return (i3 * (tl + 1) * (tr + 1), TL * (tr + 1) * n_eff, TR * (tl + 1) * n_eff)


quad = lambda lab: lab[0] + 2 * lab[1] + 3 * lab[2]
FERM = [(lab, tl, tr) for lab in itertools.product(range(5), repeat=3) if sum(lab) <= 4 and quad(lab) % 2 == 1
        for tl in range(6) for tr in range(6) if (tl + tr) % 2 == 1]
BOS = [(lab, tl, tr) for lab in itertools.product(range(3), repeat=3) if sum(lab) <= 2 and quad(lab) % 2 == 0
       for tl in range(3) for tr in range(3) if (tl + tr) % 2 == 0 and (lab, tl, tr) != ((0, 0, 0), 0, 0)]
CONT = [(r, True) for r in FERM] + [(r, False) for r in BOS]
SECS = N.SECTORS
BII = ('B', 'I', 'I')
iB = SECS.index(BII)
OTH = [s for s in SECS if s != BII]
TT = np.array([[Tcount(r, s) for s in SECS] for r, f in CONT], float)
IDX = np.array([indices(r, f) for r, f in CONT])
BETA = IDX * np.array([(4.0 / 3.0 if f else 1.0 / 3.0) for r, f in CONT])[:, None]
DF0, DS1 = -0.002711403687, 0.008039174093
nvv = len(CONT)

carriers = [c for src in ('tsn', 'tst_z2') for c in S.load_carriers(src) if c['sigma'] >= S.SIGMA_HI]
cases = []
for c in carriers:
    for kL in (1.0, 2.0):
        for bid in (False, True):
            tab = S.sector_table(c['sigma'], c['rho'], c['gR'], c['g4'], orient=+1, kappaL=kL, tip='T1', bidoublet=bid,
                                 xl='portal')
            cases.append((c, kL, bid, {s: tab[s]['E'] for s in SECS}))


def rows_for(c, E, M):
    V1 = c['rho'] / c['gR'] ** 2
    pref = (2.0 * c['sigma'] / 3.0) ** 2
    shift = np.array([(8.0 * DF0 if f else 2.0 * DS1) * pref for r, f in CONT])
    A = np.array([shift * (TT[:, iB] - TT[:, SECS.index(s)]) for s in OTH])
    ub = np.array([E[s] - E[BII] - M * V1 for s in OTH])
    return A, ub


def minimax(c, E, M, tl):
    A, ub = rows_for(c, E, M)
    rows = [np.concatenate([A[i], [0.0]]) for i in range(len(OTH))]
    lbs, ubs = [-np.inf] * len(OTH), list(ub)
    for g in range(3):
        rows.append(np.concatenate([BETA[:, g], [-1.0]]))
        lbs.append(-np.inf)
        ubs.append(0.0)
    res = milp(np.concatenate([np.zeros(nvv), [1.0]]), constraints=LinearConstraint(np.array(rows), lbs, ubs),
               integrality=np.concatenate([np.ones(nvv), [0]]),
               bounds=Bounds(np.zeros(nvv + 1), np.concatenate([np.full(nvv, 20.0), [np.inf]])),
               options={'time_limit': tl, 'mip_rel_gap': 1e-6})
    if res.x is None:
        return None, res.status, None
    y = np.round(res.x[:nvv]).astype(int)
    return max(BETA.T @ y), res.status, getattr(res, 'mip_dual_bound', None)


def feasible_under(c, E, M, bcap, tl):
    A, ub = rows_for(c, E, M)
    rows = list(A) + [BETA[:, g] for g in range(3)]
    lbs = [-np.inf] * (len(OTH) + 3)
    ubs = list(ub) + [bcap] * 3
    res = milp(np.zeros(nvv), constraints=LinearConstraint(np.array(rows), lbs, ubs), integrality=np.ones(nvv),
               bounds=Bounds(np.zeros(nvv), np.full(nvv, 20.0)), options={'time_limit': tl})
    return res.status


stat = {}
hi = []
for k, (c, kL, bid, E) in enumerate(cases):
    t, st, db = minimax(c, E, 3.0, 60.0)
    stat[st] = stat.get(st, 0) + 1
    if t is not None and t > 53.34:
        hi.append((k, t, st, db))
print(f"minimax IPs at M = 3 (60 s limit): statuses {stat} (0 optimal, 1 time/iteration limit); "
      f"{len(hi)} cases with worst beta > 53.34  ({time.time() - T0:.0f} s)", flush=True)
proved, feas, unk = 0, 0, 0
for k, t, st, db in hi:
    c, kL, bid, E = cases[k]
    s2 = feasible_under(c, E, 3.0, 53.34, 300.0)
    if s2 == 2:
        proved += 1
    elif s2 == 0:
        feas += 1
    else:
        unk += 1
    print(f"   case {k:3d} sigma {c['sigma']:7.3f} kappa_L {kL:g} bidoublet {bid!s:5s}: minimax beta {t:7.2f} (status {st}, "
          f"dual bound {db}) ; feasibility with every beta <= 53.34: status {s2} "
          f"({'INFEASIBLE (proved)' if s2 == 2 else 'feasible' if s2 == 0 else 'undecided'})", flush=True)
print(f"\ncases with worst beta > 53.34: {len(hi)}; of these, no content with beta <= 53.34 exists (proved) in {proved}; "
      f"a content exists (solver had not found it) in {feas}; undecided {unk}  ({time.time() - T0:.0f} s)")
