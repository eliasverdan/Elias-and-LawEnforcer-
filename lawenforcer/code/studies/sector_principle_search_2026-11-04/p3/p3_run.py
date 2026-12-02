"""Test P3 (PROTOCOL_P3.txt): LP for a basin weight log w = sum c_f t_f - log vol(H)."""
import itertools
import numpy as np
from scipy.optimize import linprog

w = np.exp(2j * np.pi / 3)
SU4 = {'A': [1, 1, 1, 1], 'B': [w, w, w, 1], 'C': [1, 1, w, w.conjugate()], 'D': [w, w, w.conjugate(), w.conjugate()]}
SU2 = {'I': [1, 1], 'w': [w, w.conjugate()]}


def eq(a, b):
    return abs(a - b) < 1e-9


def blocks(h):
    """Sizes of the eigenvalue blocks of diag(h)."""
    out = []
    for x in h:
        for k, (y, n) in enumerate(out):
            if eq(x, y):
                out[k] = (y, n + 1); break
        else:
            out.append((x, 1))
    return [n for _, n in out]


def logvolH(h):
    """log vol(H)/vol(T) for H = commutant of diag(h) in SU(n): prod over blocks of SU(n_b)'s 2 pi / heights."""
    s = 0.0
    for n in blocks(h):
        for i in range(n):
            for j in range(i + 1, n):
                s += np.log(2 * np.pi / (j - i))
    return s


# weights of representations as lists of characters (functions of the three holonomies)
def fund(h): return list(h)
def afund(h): return [np.conj(x) for x in h]
def adj(h): return [h[i] * np.conj(h[j]) for i in range(len(h)) for j in range(len(h)) if i != j] + [1] * (len(h) - 1)
def sym2(h): return [h[i] * h[j] for i in range(len(h)) for j in range(i, len(h))]
def alt2(h): return [h[i] * h[j] for i in range(len(h)) for j in range(i + 1, len(h))]
def triv(h): return [1]


def tensor(*lists):
    return [np.prod(c) for c in itertools.product(*lists)]


FIELDS = {
    '(15,1,1)': lambda a, l, r: tensor(adj(a), triv(l), triv(r)),
    '(1,3,1)': lambda a, l, r: tensor(triv(a), sym2(l), triv(r)),
    '(1,1,3)': lambda a, l, r: tensor(triv(a), triv(l), sym2(r)),
    'X_R(4b,1,2)': lambda a, l, r: tensor(afund(a), triv(l), fund(r)),
    'X_L(4,2,1)': lambda a, l, r: tensor(fund(a), fund(l), triv(r)),
    '(1,2,2)': lambda a, l, r: tensor(triv(a), fund(l), fund(r)),
    '(15,2,2)': lambda a, l, r: tensor(adj(a), fund(l), fund(r)),
    '(10,1,3)': lambda a, l, r: tensor(sym2(a), triv(l), sym2(r)),
    '(6,1,1)': lambda a, l, r: tensor(alt2(a), triv(l), triv(r)),
}
P = ['(15,1,1)', '(1,3,1)', '(1,1,3)', 'X_R(4b,1,2)', 'X_L(4,2,1)', '(1,2,2)']
E = P + ['(15,2,2)', '(10,1,3)', '(6,1,1)']


def t(f, a, l, r):
    ch = FIELDS[f](np.array(SU4[a]), np.array(SU2[l]), np.array(SU2[r]))
    return sum(1 for x in ch if not eq(x, 1))


SECT = [(a, l, r) for a in 'ABCD' for l in 'Iw' for r in 'Iw']
NAME = {s: '%s-%s-%s' % s for s in SECT}
LV = {s: logvolH(SU4[s[0]]) + logvolH(SU2[s[1]]) + logvolH(SU2[s[2]]) for s in SECT}
BII = ('B', 'I', 'I')


def lp(fields, use_vol=True, sign=1):
    others = [s for s in SECT if s != BII]
    nf = len(fields)
    A, b = [], []
    for s in others:
        dt = [sign * (t(f, *BII) - t(f, *s)) for f in fields]
        dv = sign * (LV[BII] - LV[s]) if use_vol else 0.0
        # constraint: sum c dt - dv >= delta  ->  -sum c dt + delta <= -dv
        A.append([-x for x in dt] + [1.0]); b.append(-dv)
    res = linprog(c=[0.0] * nf + [-1.0], A_ub=A, b_ub=b, bounds=[(-1e3, 1e3)] * nf + [(None, 1.0)], method='highs')
    return res


def main():
    su4 = {k: np.exp(logvolH(v)) for k, v in SU4.items()}
    k1 = all(abs(su4[k] - v) / v < 0.01 for k, v in dict(A=5127, B=124, C=6.3, D=39.5).items())
    print('K1 vol(H) SU(4): %s : %s' % ({k: round(v, 2) for k, v in su4.items()}, k1))
    k2 = all(4 * t(f, 'B', 'I', 'I') == 3 * t(f, 'D', 'I', 'I') for f in P)
    print('K2 R1 identity on P: %s' % k2)
    print('twist table (t_f per sector) and log vol H:')
    for s in SECT:
        print('  %-6s %s  logvolH %.4f' % (NAME[s], [t(f, *s) for f in E], LV[s]))
    r3 = lp(P, use_vol=False)
    k3 = r3.status == 0 and -r3.fun <= 1e-9
    print('K3 linear-only LP on P: max delta %.3e : infeasible-as-strict %s' % (-r3.fun, k3))
    out = {}
    for lab, fl in (('P', P), ('E', E)):
        r = lp(fl)
        d = -r.fun if r.status == 0 else float('nan')
        out[lab] = d
        print('content %s: LP status %d, max delta %.6e%s' % (lab, r.status, d,
              ('; witness c = %s' % dict(zip(fl, np.round(r.x[:-1], 4)))) if d > 1e-9 else ''))
        rm = lp(fl, sign=-1)
        print('   (B-I-I as unique minimiser: max delta %.6e)' % (-rm.fun if rm.status == 0 else float('nan')))
    if not (k1 and k2 and k3):
        print('VERDICT: INCONCLUSIVE (controls)')
    else:
        print('VERDICT (P): %s ; (E): %s' % ('P3-CLOSED' if out['P'] <= 1e-9 else 'P3-WINDOW',
                                            'P3-CLOSED' if out['E'] <= 1e-9 else 'P3-WINDOW'))


if __name__ == '__main__':
    main()
