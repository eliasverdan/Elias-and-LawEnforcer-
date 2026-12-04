"""gap1_lp.py -- OA gap sweep, Part 1: W_B (B-I-I) energetics with bulk fermions in the 36, 56 or 84 of SU(4).
Protocol: ../PROTOCOL.txt sec. 1 (sha256 in ../FREEZE.txt; checked at start). Run from this folder:
    python gap1_lp.py > gap1_lp_output.txt          controls, then the test
    python gap1_lp.py --controls-only               controls only (the pre-freeze run)
Decisive part: the record's I4-04 (vacuum_bit_loop_2026-10, ITER_04 l.153-260) already ran the full-model integer
program over 288 fermionic K-types with SU(4) Dynkin sum <= 4 (the 36, 36b and 84 among them). Only the 56 is
outside its menu; part_56() asks whether a 56 could enter I4-04's minimax-beta optimum, with I4-04's index formula.
Informational part: OA's "one LP" at the flat level, below.
Sectors (A, B, C, D) x (I, w) x (I, w) on M^4 x L(3,1). E(s) = -D tree(rank(s)) + sum_f c_f t_f(s), with t_f(s) the
number of weight components of field f twisted in s: a component is twisted iff <e_g, c> + 2 m_L e_L + 2 m_R e_R != 0
mod 3, c its SU(4) box-count weight from semistandard tableaux (as OA's v8_maxtwist.py). The margin is
m = min over the 15 other sectors of E(s) - E(B-I-I); a window is m > 0.
Stage 1 is NGE's relaxation (notes/ng_v5_sector_energetics_2026-10-15/working/nge_lp_check.py, copied, not
imported): c_f in [-1, 1] ('free'), or sign-restricted ('+1' standard orientation: bosons [0, 1], fermions [-1, 0];
'-1' flipped); D in [0, 1]; m <= 1.
Stage 2 uses NGE's per-component coefficients in units of Delta_V = 0.02482746 R^-4 (NGE l.88-89, l.269-274): gauge
vectors fixed at s_or per twisted component; scalars s_or c with c in [0, 2 Delta_S(0)/Delta_V]; fermions s_or c with
c <= 0 (free mass and multiplicity); D >= 0; m <= 1; s_or = +1 (standard) or -1 (flipped).
"""
import hashlib
import pathlib
import sys

import numpy as np
from scipy.optimize import linprog

HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'PROTOCOL.txt'
PROTO_SHA = 'b5ea85cd291b7666c1bd05b18f6cec1d42f5cb988399de5a4650d627c6f04e66'   # FREEZE.txt


def startup(controls_only):
    h = hashlib.sha256(PROTO.read_bytes()).hexdigest() if PROTO.exists() else None
    print('protocol sha256 =', h)
    if not controls_only and (PROTO_SHA is None or h != PROTO_SHA):
        print('ABORT: PROTOCOL.txt hash differs from the frozen hash', PROTO_SHA)
        sys.exit(2)
    print('script sha256 =', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())


E4 = {'A': (0, 0, 0, 0), 'B': (1, 1, 1, 0), 'C': (0, 0, 1, 2), 'D': (1, 1, 2, 2)}
SECT = [(a, eL, eR) for a in 'ABCD' for eL in (0, 1) for eR in (0, 1)]
BII = ('B', 0, 0)
DELTA_V, DELTA_S = 0.02482746, 0.01299472
KS = 2*DELTA_S/DELTA_V    # scalar bound per complex weight component (a relaxation for real fields)


def sname(s):
    return '%s-%s-%s' % (s[0], 'w' if s[1] else 'I', 'w' if s[2] else 'I')


def ssyt(shape, n=4):
    cells = [(r, c) for r, L in enumerate(shape) for c in range(L)]
    filling = {}

    def rec(i):
        if i == len(cells):
            cnt = [0]*n
            for v in filling.values():
                cnt[v - 1] += 1
            yield tuple(cnt)
            return
        r, c = cells[i]
        lo = 1
        if c > 0:
            lo = max(lo, filling[(r, c - 1)])
        if r > 0:
            lo = max(lo, filling[(r - 1, c)] + 1)
        for v in range(lo, n + 1):
            filling[(r, c)] = v
            yield from rec(i + 1)
        filling.pop((r, c), None)
    yield from rec(0)


SHAPE = {'1': (), '4': (1,), '4b': (1, 1, 1), '6': (1, 1), '10': (2,), '15': (2, 1, 1),
         '36': (3, 1, 1), '36b': (3, 2, 2), '56': (5,), '84': (4, 1)}
_W = {}


def weights(rep):
    if rep not in _W:
        s = SHAPE[rep]
        _W[rep] = list(ssyt(s)) if s else [(0, 0, 0, 0)]
    return _W[rep]


_T = {}


def twists(rep, jL2, jR2, s):
    """Number of weight components of (rep, 2jL+1, 2jR+1) twisted in sector s = (g4, eL, eR)."""
    key = (rep, jL2, jR2, s)
    if key not in _T:
        g4, eL, eR = s
        e = E4[g4]
        mL = [jL2 - 2*k for k in range(jL2 + 1)]          # 2m values
        mR = [jR2 - 2*k for k in range(jR2 + 1)]
        n = 0
        for c in weights(rep):
            base = sum(a*b for a, b in zip(e, c))
            for a in mL:
                for b in mR:
                    if (base + a*eL + b*eR) % 3:
                        n += 1
        _T[key] = n
    return _T[key]


def arena_rank(s):
    """X_R as (4,1,2) in the model convention, as nge_lp_check.py."""
    g4, eL, eR = s
    e = E4[g4]
    fR = (1, 2) if eR else (0, 0)
    ok = [[(e[I] + fR[a]) % 3 == 0 for a in range(2)] for I in range(4)]
    r = 0
    for I1 in range(4):
        for a1 in range(2):
            if ok[I1][a1]:
                r = max(r, 1)
                for I2 in range(4):
                    if I2 != I1 and ok[I2][1 - a1]:
                        r = 2
    return r


RANK = {s: arena_rank(s) for s in SECT}
# fields (SU(4) irrep, 2jL, 2jR, kind): V gauge vector, S scalar, F fermion
CONE = [('15', 0, 0, 'V'), ('1', 2, 0, 'V'), ('1', 0, 2, 'V'), ('4b', 0, 1, 'S'), ('4', 1, 0, 'S')]
PHI = [('1', 1, 1, 'S')]
F16 = [('4', 1, 0, 'F'), ('4b', 0, 1, 'F')]
BASES = {      # NGE's four contents (decisive)
    'cone': CONE,
    'cone + (1,2,2)': CONE + PHI,
    'cone + (1,2,2) + bulk 16': CONE + PHI + F16,
    'cone + (1,2,2) + (15,2,2) + bulk 16': CONE + PHI + [('15', 1, 1, 'S')] + F16,
}
INFO_BASES = {   # informational: the strict-K2 carrier content added
    'cone + (1,2,2) + (10,1,3) + bulk 16': CONE + PHI + [('10', 0, 2, 'S')] + F16,
    'cone + (1,2,2) + (10,1,3) + (6,1,1) + bulk 16': CONE + PHI + [('10', 0, 2, 'S'), ('6', 0, 0, 'S')] + F16,
}
# K-types of (Spin(6) x Spin(4))/Z2 with odd n-ality: 2jL + 2jR odd (as I4-04's menu, s4_perturbative_content.py)
NEW = [(r, jL, jR, 'F') for r in ('36', '36b', '56', '84') for (jL, jR) in ((0, 1), (1, 0), (1, 2), (2, 1))]
# I4-04's largest minimax-optimal worst-factor level-0 beta over its 248 cases (ITER_04 l.202: 52-128)
BETA_MAX_I404 = 128.0


def b3_dirac(rep, jL2, jR2):
    """I4-04's level-0 SU(3) beta coefficient in B-I-I for one massless 7D Dirac multiplet (s4_perturbative_content.py
    indices(): I_3 = sum over SU(4) weights of ((c1 - c2)/2)^2 N0, N0 = 1 twisted, 2 untwisted; b = (4/3) I)."""
    i3 = 0.0
    for c in weights(rep):
        tw = sum(a*b for a, b in zip(E4['B'], c)) % 3 != 0
        i3 += ((c[0] - c[1])/2)**2*(1 if tw else 2)
    return 4/3*i3*(jL2 + 1)*(jR2 + 1)


def bR_dirac(rep, jL2, jR2):
    """The same for SU(2)_R (I4-04's K1 control)."""
    neff = sum(1 if sum(a*b for a, b in zip(E4['B'], c)) % 3 else 2 for c in weights(rep))
    TR = sum(((jR2 - 2*k)/2)**2 for k in range(jR2 + 1))
    return TR*(jL2 + 1)*neff


def flabel(f):
    return '(%s,%d,%d)%s' % (f[0], f[1] + 1, f[2] + 1, f[3])


def fmt(m, nd=4):
    return 'None' if m is None else ('%+.' + str(nd) + 'f') % m


def stage1(content, ratio, mode):
    """NGE's relaxation. mode 'free', '+1' or '-1'. Returns the maximal margin (or None)."""
    nf = len(content)
    tree = {0: 0.0, 1: 1.0, 2: ratio}
    tB = [twists(r, a, b, BII) for (r, a, b, _) in content]
    A, bvec = [], []
    for s in SECT:
        if s == BII:
            continue
        row = np.zeros(nf + 2)
        for i, (r, a, b, _) in enumerate(content):
            row[i] = -(twists(r, a, b, s) - tB[i])
        row[nf] = tree[RANK[s]] - tree[RANK[BII]]
        row[nf + 1] = 1.0
        A.append(row)
        bvec.append(0.0)
    bounds = []
    for (_, _, _, kind) in content:
        if mode == 'free':
            bounds.append((-1, 1))
        else:
            sign = (1 if kind != 'F' else -1)*(1 if mode == '+1' else -1)
            bounds.append((0, 1) if sign > 0 else (-1, 0))
    bounds += [(0, 1), (None, 1.0)]
    c = np.zeros(nf + 2)
    c[-1] = -1.0
    res = linprog(c, A_ub=np.array(A), b_ub=np.array(bvec), bounds=bounds, method='highs')
    return res.x[-1] if res.status == 0 else None


def stage2(content, ratio, s_or):
    """Physical coefficients (units Delta_V). Returns (margin, witness dict) or (None, status)."""
    var = [i for i, f in enumerate(content) if f[3] != 'V']
    fixed = [i for i, f in enumerate(content) if f[3] == 'V']
    nv = len(var)
    tree = {0: 0.0, 1: 1.0, 2: ratio}
    tB = [twists(r, a, b, BII) for (r, a, b, _) in content]
    A, bvec, rows = [], [], []
    for s in SECT:
        if s == BII:
            continue
        dt = [twists(r, a, b, s) - tB[i] for i, (r, a, b, _) in enumerate(content)]
        row = np.zeros(nv + 2)
        for k, i in enumerate(var):
            row[k] = -s_or*dt[i]
        row[nv] = tree[RANK[s]] - tree[RANK[BII]]
        row[nv + 1] = 1.0
        A.append(row)
        bvec.append(s_or*sum(dt[i] for i in fixed))
        rows.append(s)
    bounds = [((0, KS) if content[i][3] == 'S' else (None, 0)) for i in var] + [(0, None), (None, 1.0)]
    c = np.zeros(nv + 2)
    c[-1] = -1.0
    res = linprog(c, A_ub=np.array(A), b_ub=np.array(bvec), bounds=bounds, method='highs')
    if res.status != 0:
        return None, res.status
    x = res.x
    slack = np.array(bvec) - np.array(A) @ x
    tight = [sname(rows[k]) for k in range(len(rows)) if slack[k] < 1e-7]
    wit = {'D': x[nv], 'tight': tight,
           'coeffs': {flabel(content[i]): x[k] for k, i in enumerate(var) if abs(x[k]) > 1e-9}}
    return x[-1], wit


def stage2_threshold(content, ratio, s_or, new_idx, eps=1e-6):
    """Smallest total |c| of the fermions new_idx (units Delta_V per twisted weight component) for which stage 2 has
    E(s) - E(B-I-I) >= eps in every other sector; None if no such coefficients exist."""
    var = [i for i, f in enumerate(content) if f[3] != 'V']
    fixed = [i for i, f in enumerate(content) if f[3] == 'V']
    nv = len(var)
    tree = {0: 0.0, 1: 1.0, 2: ratio}
    tB = [twists(r, a, b, BII) for (r, a, b, _) in content]
    A, bvec = [], []
    for s in SECT:
        if s == BII:
            continue
        dt = [twists(r, a, b, s) - tB[i] for i, (r, a, b, _) in enumerate(content)]
        row = np.zeros(nv + 1)
        for k, i in enumerate(var):
            row[k] = -s_or*dt[i]
        row[nv] = tree[RANK[s]] - tree[RANK[BII]]
        A.append(row)
        bvec.append(s_or*sum(dt[i] for i in fixed) - eps)
    bounds = [((0, KS) if content[i][3] == 'S' else (None, 0)) for i in var] + [(0, None)]
    c = np.zeros(nv + 1)
    for k, i in enumerate(var):
        if i in new_idx:
            c[k] = -1.0
    res = linprog(c, A_ub=np.array(A), b_ub=np.array(bvec), bounds=bounds, method='highs')
    return res.fun if res.status == 0 else None


def controls():
    print('CONTROLS')
    v8 = {('36', 0, 1): 54, ('36', 1, 0): 54, ('56', 0, 1): 90}
    ok1 = all(twists(r, a, b, BII) == v for (r, a, b), v in v8.items())
    mx = {('36', 0, 1): 72, ('56', 0, 1): 112}
    ok1 &= all(max(twists(r, a, b, s) for s in SECT if s != BII) == v for (r, a, b), v in mx.items())
    print('[%s] K-A1 twist counts reproduce OA v8_maxtwist (B-I-I 54/54/90; max of the others 72/112)'
          % ('PASS' if ok1 else 'FAIL'))
    ranks = (RANK[('A', 0, 0)], RANK[BII], RANK[('D', 0, 0)])
    ok2 = ranks == (2, 1, 0)
    print('[%s] K-A2 arena ranks A, B, D = %s (NGE: 2, 1, 0)' % ('PASS' if ok2 else 'FAIL', ranks))
    nge_rec = {'cone': (CONE, (0.0, 0.5, 0.7)),
               'cone + (1,2,2)': (CONE + PHI, (0.0, 0.5, 0.7)),
               'cone + (1,2,2) + bulk 16': (CONE + PHI + F16, (0.0, 0.5, 0.7)),
               'cone + (1,2,2) + (15,2,2) + bulk 16': (BASES['cone + (1,2,2) + (15,2,2) + bulk 16'], (0.0, 0.5, 0.7)),
               'cone + (6,1,1)': (CONE + [('6', 0, 0, 'S')], (1.0, 1.0, 1.0)),
               'cone + (10,1,3)': (CONE + [('10', 0, 2, 'S')], (1.0, 1.0, 1.0))}
    ok3 = True
    for name, (cont, exp) in nge_rec.items():
        got = [stage1(cont, r, 'free') for r in (4.0, 2.0, 1.2)]
        ok3 &= all(g is not None and abs(g - e) < 1e-9 for g, e in zip(got, exp))
        print('      %-40s %s   (NGE %s)' % (name, '  '.join('%+.4f' % x for x in got), exp))
    print('[%s] K-A3 NGE LP margins reproduced (stage 1, free)' % ('PASS' if ok3 else 'FAIL'))
    ok4 = all(twists('36', a, b, s) == twists('36b', a, b, s) for a in (0, 1, 2) for b in (0, 1, 2) for s in SECT)
    print('[%s] K-A4 the 36 and 36b have equal twist counts in every sector and spin' % ('PASS' if ok4 else 'FAIL'))
    r1 = {rep: 4*twists(rep, 0, 0, BII) - 3*twists(rep, 0, 0, ('D', 0, 0)) for rep in ('36', '56', '84')}
    ok5 = r1 == {'36': 36, '56': 72, '84': 108}
    print('[%s] K-A5 4t(B-I-I) - 3t(D-I-I) = %s (v8_twist_identity: +36, +72, +108)' % ('PASS' if ok5 else 'FAIL', r1))
    ok6 = True
    for name, cont in BASES.items():
        ms = [stage2(cont, 4.0, so)[0] for so in (1, -1)]
        ok6 &= all(m is not None and m < -1e-9 for m in ms)
        print('      %-40s stage 2 at V2/V1 = 4: standard %s, flipped %s' % (name, fmt(ms[0], 6), fmt(ms[1], 6)))
    print('[%s] K-A6 stage 2 without new fermions: no window for NGE\'s four bases, either orientation'
          % ('PASS' if ok6 else 'FAIL'))
    k7 = (bR_dirac('36', 2, 3), bR_dirac('36', 3, 2), b3_dirac('36', 0, 1))
    ok7 = abs(k7[0] - 675) < 1e-9 and abs(k7[1] - 360) < 1e-9 and abs(k7[2] - 52) < 1e-9
    print('[%s] K-A7 I4-04\'s index formula: SU(2)_R level-0 indices %g, %g for (36,3,4), (36,4,3) (I4-04 K1: 675, 360);'
          ' SU(3) b = %g for one (36,1,2) (ITER_04: 52)' % ('PASS' if ok7 else 'FAIL', k7[0], k7[1], k7[2]))
    return ok1 and ok2 and ok3 and ok4 and ok5 and ok6 and ok7


def part_56():
    """Decisive for Part 1: can a 56 K-type enter I4-04's minimax optimum?"""
    print()
    print('PART 1 (decisive): the 56 against I4-04\'s optimum. I4-04\'s menu has SU(4) Dynkin sum <= 4, so it holds the')
    print('36 (2,0,1), 36b (1,0,2) and 84 (3,1,0) but not the 56 (5,0,0). Level-0 SU(3) b of one Dirac multiplet:')
    rows = []
    for rep in ('36', '36b', '84', '56'):
        for jL2 in range(6):
            for jR2 in range(6):
                if (jL2 + jR2) % 2 == 1:
                    rows.append((b3_dirac(rep, jL2, jR2), rep, jL2, jR2))
    for rep in ('36', '36b', '84', '56'):
        mn = min(r for r in rows if r[1] == rep)
        print('  %-4s smallest K-type (%s,%d,%d): b_3 = %g' % (rep, rep, mn[2] + 1, mn[3] + 1, mn[0]))
    m56 = min(r[0] for r in rows if r[1] == '56')
    print('  I4-04\'s largest optimal worst-factor beta over its 248 cases: %g' % BETA_MAX_I404)
    covered = m56 > BETA_MAX_I404
    print('  every content holding a 56 has worst-factor beta >= %g %s %g, so it %s enter any case\'s optimum'
          % (m56, '>' if covered else '<=', BETA_MAX_I404, 'cannot' if covered else 'could'))
    return covered


def test():
    covered = part_56()
    print()
    print('INFORMATIONAL: OA\'s "one LP" at the flat level. Bases + each new fermion K-type singly, and + all 16')
    print('together; V2/V1 = 4, 2, 1.2. (I4-04 is the full-model computation; this LP does not replace it.)')
    worst1 = {m: (-np.inf, None) for m in ('free', '+1', '-1')}
    worst2 = {so: (-np.inf, None) for so in (1, -1)}
    win1, win2, win2_info = [], [], []
    for group, bases in (('decisive', BASES), ('informational', INFO_BASES)):
        for name, base in bases.items():
            print()
            print('  base [%s]: %s' % (group, name))
            for extra in [[f] for f in NEW] + [NEW]:
                cont = base + extra
                label = 'all 16 new fermions' if len(extra) > 1 else flabel(extra[0])
                line = []
                for ratio in (4.0, 2.0, 1.2):
                    for mode in ('free', '+1', '-1'):
                        m = stage1(cont, ratio, mode)
                        if group == 'decisive' and m is not None and m > worst1[mode][0]:
                            worst1[mode] = (m, (name, label, ratio))
                        if ratio == 4.0:
                            line.append('S1 %s %s' % (mode, fmt(m)))
                            if group == 'decisive' and mode != 'free' and m is not None and m > 1e-9:
                                win1.append((name, label, mode, m))
                    for so in (1, -1):
                        m, wit = stage2(cont, ratio, so)
                        if group == 'decisive' and m is not None and m > worst2[so][0]:
                            worst2[so] = (m, (name, label, ratio))
                        if ratio == 4.0:
                            line.append('S2 %s %s' % ('std' if so == 1 else 'flip', fmt(m, 6)))
                            if m is not None and m > 1e-7:
                                (win2 if group == 'decisive' else win2_info).append((name, label, so, m, wit))
                if len(extra) > 1 or any(t.split()[-1] != 'None' and float(t.split()[-1]) > 1e-9 for t in line):
                    print('    %-24s %s' % (label, '  '.join(line)))
    print()
    print('THRESHOLDS (informational): for each decisive base and each single new fermion whose stage 2 has a window at')
    print('V2/V1 = 4, the smallest |c| of that fermion (units Delta_V per twisted weight component) giving margin >= 1e-6')
    for name, base in BASES.items():
        for so in (1, -1):
            th = []
            for f in NEW:
                if (name, flabel(f), so) in {(w[0], w[1], w[2]) for w in win2}:
                    t = stage2_threshold(base + [f], 4.0, so, {len(base)})
                    th.append('%s %s' % (flabel(f), fmt(t, 4)))
            print('  %-40s %-8s %s' % (name, 'standard' if so == 1 else 'flipped', ', '.join(th) if th else 'none'))
    print()
    print('SUMMARY (decisive bases)')
    for mode, (m, where) in worst1.items():
        print('  stage 1 largest margin, mode %-4s: %+.6f at %s' % (mode, m, where))
    for so, (m, where) in worst2.items():
        print('  stage 2 largest margin, %-8s: %+.6f at %s' % ('standard' if so == 1 else 'flipped', m, where))
    print('  stage 1 sign-restricted windows at V2/V1 = 4:', win1 if win1 else 'none')
    print('  stage 2 windows at V2/V1 = 4:', 'none' if not win2 else '')
    for w in win2:
        print('    ', w)
    print('  stage 2 windows at V2/V1 = 4 on the informational bases:', 'none' if not win2_info else '')
    for w in win2_info:
        print('    ', w)
    flat = 'FLAT-WINDOW' if win2 else ('FLAT-RELAXED-ONLY' if win1 else 'FLAT-NO-WINDOW')
    print('INFORMATIONAL LP RESULT:', flat)
    print('VERDICT:', 'GAP1-COVERED' if covered else 'GAP1-56-OPEN')


def main():
    controls_only = '--controls-only' in sys.argv
    startup(controls_only)
    if not controls():
        print('VERDICT: GAP1-ERROR (a control failed)')
        return
    if controls_only:
        print('(controls only; the test was not run)')
        return
    test()


if __name__ == '__main__':
    main()
