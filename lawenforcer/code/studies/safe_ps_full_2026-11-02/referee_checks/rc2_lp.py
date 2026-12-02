"""rc2_lp.py -- referee check 2 (brief items 3, 4): the relaxation LP rebuilt from scratch.

Own pair rules (tensor-product rules), own F+/F- and link sets, own LP (scipy HiGHS), for all 225 contents of K_A1;
compared line by line with the A1 section of ../working/spsf_run_run3_partial_output.txt. Imports nothing from
../working/ (only rc_lib.exact_b, the referee's own b coefficients).
Also: B0's LP solved exactly by hand-derived caps in rational arithmetic, and sensitivity variants of B0's LP.
Run:  python -u rc2_lp.py > rc2_lp_out.txt
"""
import itertools
import pathlib
import re
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import linprog

import rc_lib as L

FACT = ('4', 'L', 'R')
DG = {'4': 15, 'L': 3, 'R': 3}
NS_LIST = (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64)
CLASSES = {'V1': [(2, 1), (1, 2)], 'V2': [(1, 1)], 'V3': [(2, 2)], 'V4': [(3, 1), (1, 3)], 'V5': [(3, 3)],
           'V6': [(2, 3), (3, 2)]}
# scalar multiplets: name -> (SU(4) rep, dL, dR, field, n_real, rtype)
SCAL = {'DR': ('10', 1, 3, 'complex', 60, 'complex'), 'DL': ('10b', 3, 1, 'complex', 60, 'complex'),
        'Phi': ('1', 2, 2, 'complex', 8, 'real'), 'Sr': ('15', 2, 2, 'real', 60, 'real'),
        'Sc': ('15', 2, 2, 'complex', 120, 'real')}
BASES = {'B0': ['DR', 'DL', 'Phi'], 'BSr': ['DR', 'DL', 'Phi', 'Sr'], 'BSc': ['DR', 'DL', 'Phi', 'Sc']}
CONJ = {'1': '1', '10': '10b', '10b': '10', '15': '15'}


def su4_has(r4, s4, target):
    """Does r4 x s4 contain target?  4x4 = 6+10 (10 sym), 4b x 4b = 6b+10b, 4 x 4b = 1+15."""
    if target == '10':
        return r4 == s4 == '4'
    if target == '10b':
        return r4 == s4 == '4b'
    if target in ('1', '15'):
        return r4 != s4
    return False


def su2_has(da, db, D):
    ja, jb, J = Fr(da - 1, 2), Fr(db - 1, 2), Fr(D - 1, 2)
    return abs(ja - jb) <= J <= ja + jb and (ja + jb - J).denominator == 1


def su2_sym(d, D):
    """symmetry of spin J inside j x j: (-1)^(2j - J)"""
    j2, J = d - 1, (D - 1) // 2
    return 1 if (j2 - J) % 2 == 0 else -1


def couplings(m, r, s):
    """kinds allowed for the unordered type pair (r, s): list of (kind, sym)."""
    s4m, dLm, dRm, field, _, _ = SCAL[m]
    if not (su2_has(r[1], s[1], dLm) and su2_has(r[2], s[2], dRm)):
        return []
    kinds = [('real', s4m)] if field == 'real' else [('holo', CONJ[s4m]), ('anti', s4m)]
    out = []
    for kind, target in kinds:
        if su4_has(r[0], s[0], target):
            sym = None
            if r == s:
                sym = su2_sym(r[1], dLm) * su2_sym(r[2], dRm)     # SU(4) part (10 or 10b) symmetric
            out.append((kind, sym))
    return out


class Content:
    def __init__(self, base, mult):
        N = {('4', 2, 1): 3, ('4b', 1, 2): 3}
        for cls, n in mult:
            for dL, dR in CLASSES[cls]:
                for r4 in ('4', '4b'):
                    N[(r4, dL, dR)] = N.get((r4, dL, dR), 0) + n
        self.N = N
        self.keys = sorted(N)
        self.mults = list(BASES[base])
        self.label = base + ('' if not mult else ' + ' + ' + '.join(f'{c}x{n}' for c, n in sorted(mult)))
        ferms = [(k, N[k]) for k in self.keys]
        scal = [((SCAL[m][0], SCAL[m][1], SCAL[m][2]), 2 if SCAL[m][3] == 'complex' else 1) for m in self.mults]
        self.b0, self.b1 = L.exact_b(ferms, scal)
        self.NAF = [a for a in FACT if self.b0[a] < 0]
        self.d = {k: 4 * k[1] * k[2] for k in self.keys}
        self.cas = {k: {'4': Fr(15, 8), 'L': L.cas_su2(k[1]), 'R': L.cas_su2(k[2])} for k in self.keys}
        # allowed pairs per multiplet
        self.pairs, self.fpm = [], []
        for m in self.mults:
            P, Fp, Fm = [], set(), set()
            for i, r in enumerate(self.keys):
                for s in self.keys[i:]:
                    cs = couplings(m, r, s)
                    if r == s:
                        cs = [(k, sy) for k, sy in cs if sy == 1 or (sy == -1 and N[r] >= 2)]
                    if cs:
                        P.append((r, s))
                        for kind, _ in cs:
                            if kind == 'holo':
                                Fp.update([r, s])
                            elif kind == 'anti':
                                Fm.update([r, s])
            self.pairs.append(P)
            self.fpm.append((Fp, Fm))
        self.links = []
        for i, m in enumerate(self.mults):
            Lk = set()
            for j, t in enumerate(self.mults):
                if SCAL[m][5] == 'complex':
                    Fp, Fm = self.fpm[i]
                    if any((r in Fp and s in Fm) or (r in Fm and s in Fp) for r, s in self.pairs[j]):
                        Lk.add(j)
                elif SCAL[t][5] == 'complex':
                    Fp, Fm = self.fpm[j]
                    if any((r in Fp and s in Fm) or (r in Fm and s in Fp) for r, s in self.pairs[i]):
                        Lk.add(j)
                else:
                    Es = {frozenset(p) for p in self.pairs[i]}
                    Et = {frozenset(p) for p in self.pairs[j]}
                    nodes = set(self.keys)
                    ok = any(frozenset((a, b)) in Es and frozenset((b, c)) in Et and frozenset((c, d)) in Es
                             and frozenset((d, a)) in Et for a, b, c, d in itertools.product(nodes, repeat=4))
                    if ok:
                        Lk.add(j)
            self.links.append(Lk)


def lp(c, variant=None):
    """variant: None, 'noB2' (delta := 0), 'noB1' (1/n := 0)."""
    wv = [(i, p) for i in range(len(c.mults)) for p in c.pairs[i]]
    nw = len(wv)

    def tvec(i, r):
        v = np.zeros(nw)
        for q, (j, p) in enumerate(wv):
            if j == i and r in p:
                v[q] += 1.0            # a diagonal pair (r, r) counted once
        return v
    tv = {(i, r): tvec(i, r) for i in range(len(c.mults)) for r in c.keys}
    Aub, bub = [], []
    for i, m in enumerate(c.mults):
        if not c.pairs[i]:
            continue
        Rs = sorted({x for p in c.pairs[i] for x in p})
        D = sum(c.d[r] * c.N[r] for r in Rs)
        phi = {r: (1.0 if (r, r) in c.pairs[i] else 0.5) for r in Rs}
        delta = 0.0 if i in c.links[i] else 1.0
        if variant == 'noB2':
            delta = 0.0
        ninv = 0.0 if variant == 'noB1' else 1.0 / SCAL[m][4]
        K = {}
        for f in FACT:
            vals = sorted(((float(c.cas[r][f]), phi[r]) for r in Rs), reverse=True)
            rem, tot = 1.0, 0.0
            for v, cap in vals:
                x = min(cap, rem)
                tot += x * v
                rem -= x
            K[f] = tot
        T = sum(tv[(i, r)] for r in c.keys)
        w = T * (ninv + delta / D)
        for j in c.links[i]:
            for r in Rs:
                w = w - phi[r] / c.d[r] * tv[(j, r)]
        Aub.append(np.concatenate([[-6 * K[f] for f in FACT], w, [0.0]]))
        bub.append(0.0)
    trow = {r: sum(tv[(i, r)] for i in range(len(c.mults))) for r in c.keys}
    for a in c.NAF:
        S = sum(float(c.cas[r][a]) * trow[r] for r in c.keys) / DG[a]
        Aub.append(np.concatenate([[-float(c.b1[(a, b)]) for b in FACT], -S, [1.0]]))
        bub.append(0.0)
    nv = 3 + nw + 1
    Aeq = np.zeros((1, nv))
    Aeq[0, :3] = 1
    cv = np.zeros(nv)
    cv[-1] = -1
    res = linprog(cv, A_ub=np.array(Aub), b_ub=bub, A_eq=Aeq, b_eq=[1.0],
                  bounds=[(0, None)] * (3 + nw) + [(None, None)], method='highs')
    z = -res.fun if res.status == 0 else None
    # alpha = 0: same constraints, alpha = 0, sum T = 1
    a0 = None
    rows0 = [row[3:3 + nw] for row in Aub[:len(Aub) - len(c.NAF)]]
    if nw:
        Ttot = sum(tv[k] for k in tv)
        r0 = linprog(np.zeros(nw), A_ub=np.array(rows0), b_ub=np.zeros(len(rows0)), A_eq=[Ttot], b_eq=[1.0],
                     bounds=[(0, None)] * nw, method='highs')
        a0 = r0.status
    return res.status, z, (res.x[:3] if res.status == 0 else None), a0


def specs():
    out = [(b, ()) for b in BASES]
    for b in BASES:
        for cls in CLASSES:
            for N in NS_LIST:
                out.append((b, ((cls, N),)))
    for b in BASES:
        for N in (1, 2):
            out.append((b, tuple((cls, N) for cls in CLASSES)))
    return out


# ------------------------------------------------------------------------------------------- the run's A1 lines
def main():
    log = (pathlib.Path(__file__).resolve().parent.parent / 'working' / 'spsf_run_run3_partial_output.txt').read_text()
    a1 = {}
    for ln in log.splitlines():
        mm = re.match(r'\s+(\S.*?)\s+NAF (\S+)\s+status (\d) z\*\s+(\S+) certified (\S+)\s+alpha=0 (excluded|NOT certified)'
                      r'\s+links (.*)$', ln)
        if mm:
            a1[mm.group(1).strip()] = (mm.group(2), int(mm.group(3)), None if mm.group(4) == 'n/a' else float(mm.group(4)),
                                       mm.group(5) == 'True', mm.group(6) == 'excluded', mm.group(7))
    print(f'parsed {len(a1)} A1 lines from run 3')

    ncert, mism = 0, []
    zs = []
    for sp in specs():
        c = Content(sp[0], sp[1])
        st, z, al, a0 = lp(c)
        cert = st == 0 and z < -1e-6 and a0 == 2
        ncert += cert
        links = str([sorted(l) for l in c.links])
        run = a1.get(c.label)
        if run is None:
            mism.append((c.label, 'missing in log'))
            continue
        naf = ''.join(c.NAF)
        agree = (naf == run[0] and st == run[1] and (z is None) == (run[2] is None) and
                 (z is None or abs(z - run[2]) < 1e-3) and cert == (run[3] and run[4]) and links == run[5])
        if not agree:
            mism.append((c.label, naf, st, z, cert, links, run))
        zs.append((c.label, z, cert))
        print(f'  {c.label:34s} NAF {naf:4s} status {st} z* {("%.4f" % z) if z is not None else "n/a":>12s} '
              f'certified {cert!s:5s} alpha0-LP-status {a0} links {links}  run3 {"AGREES" if agree else "DIFFERS"}')
    print(f'\nreferee: {ncert} certified of {len(specs())}; mismatches with run 3: {len(mism)}')
    for x in mism:
        print('  MISMATCH', x)
    cz = [(lab, z) for lab, z, ce in zs if ce]
    print('least negative certified z*:', max(cz, key=lambda t: t[1]))

    # ------------------------------------------------------------------------------------------- B0 exactly
    print('\nB0 by hand, exact arithmetic (PROTOCOL 4.2):')
    c = Content('B0', ())
    print('  pairs:', c.pairs, ' F+/F-:', c.fpm, ' links:', c.links)
    # caps: T_DR (1/60 + 1/24) <= 6 ch_R ; T_DL likewise ; T_Phi (1/8 - 1/16) <= 6 * (ch_L + ch_R)/2
    chR = {'4': Fr(15, 8), 'L': Fr(0), 'R': Fr(3, 4)}
    chL = {'4': Fr(15, 8), 'L': Fr(3, 4), 'R': Fr(0)}
    capDR = {f: 6 * chR[f] / (Fr(1, 60) + Fr(1, 24)) for f in FACT}
    capDL = {f: 6 * chL[f] / (Fr(1, 60) + Fr(1, 24)) for f in FACT}
    capPhi = {f: 6 * (chL[f] + chR[f]) / 2 / (Fr(1, 8) - Fr(1, 16)) for f in FACT}
    print('  T_DR <=', {f: str(v) for f, v in capDR.items()}, ' T_Phi <=', {f: str(v) for f, v in capPhi.items()})
    # S_R = (1/3)(3/4) t_psiR, t_psiR = T_DR + T_Phi/2
    LR = {f: c.b1[('R', f)] + Fr(1, 4) * (capDR[f] + capPhi[f] / 2) for f in FACT}
    LL = {f: c.b1[('L', f)] + Fr(1, 4) * (capDL[f] + capPhi[f] / 2) for f in FACT}
    print('  L_R <=', {f: str(v) for f, v in LR.items()}, ' L_L <=', {f: str(v) for f, v in LL.items()})
    # max over the simplex of min(L_L, L_R): both linear; the optimum is on a vertex of the arrangement
    cands = [np.array([1, 0, 0]), np.array([0, 1, 0]), np.array([0, 0, 1])]
    best = None
    pts = [(Fr(1), Fr(0), Fr(0)), (Fr(0), Fr(1), Fr(0)), (Fr(0), Fr(0), Fr(1))]
    # intersections of L_L = L_R with the simplex edges
    for (i, j) in ((0, 1), (0, 2), (1, 2)):
        # alpha = s e_i + (1-s) e_j
        def val(Lc, s):
            a = [Fr(0)] * 3
            a[i], a[j] = s, 1 - s
            return sum(Lc[f] * a[q] for q, f in enumerate(FACT))
        dA = val(LL, Fr(1)) - val(LR, Fr(1))
        dB = val(LL, Fr(0)) - val(LR, Fr(0))
        if dA != dB:
            s = dB / (dB - dA)
            if 0 <= s <= 1:
                a = [Fr(0)] * 3
                a[i], a[j] = s, 1 - s
                pts.append(tuple(a))
    for p in pts:
        v = min(sum(LL[f] * p[q] for q, f in enumerate(FACT)), sum(LR[f] * p[q] for q, f in enumerate(FACT)))
        if best is None or v > best[0]:
            best = (v, p)
    print(f'  exact z* = {best[0]} = {float(best[0]):.10f} at alpha (4, L, R) = {tuple(str(x) for x in best[1])};'
          f'  -3557/42 = {-3557 / 42:.10f}')
    st, z, al, a0 = lp(c)
    print(f'  referee linprog z* = {z:.10f} at alpha {np.round(al, 6)}')
    for var in ('noB2', 'noB1'):
        st, z, al, a0 = lp(c, var)
        print(f'  variant {var}: status {st} z* {z if z is None else round(z, 4)}')
    # where does the cap come from: shares of the Delta_R denominator 1/60 + 1/24
    print('  Delta_R cap denominator: 1/n = 1/60 (scalar wave function, B1) and 1/D = 1/24 (fermion wave function, B2):'
          f' shares {float(Fr(1, 60) / (Fr(1, 60) + Fr(1, 24))):.3f} / {float(Fr(1, 24) / (Fr(1, 60) + Fr(1, 24))):.3f}')


if __name__ == '__main__':
    main()
