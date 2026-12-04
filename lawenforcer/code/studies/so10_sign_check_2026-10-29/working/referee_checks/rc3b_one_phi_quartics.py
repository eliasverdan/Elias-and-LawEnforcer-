"""rc3b_one_phi_quartics.py -- referee check 3b: do dimension-5 operators with ONE Phi (Phi_ab T_ab(Sigma), T a
54-valued (2,2) quartic) move eta_eff at first order in delta?  At Phi0 = ((a-b)/2) 1 + ((a+b)/2) S0, S0 = sign Phi0,
the 1-part is SO(10)-invariant (a shift of the lambda_R), so the question is the first-order slope of
tr(S0 T)/Q2^2 on the rank-one orbit. Bears on NOTE §4 ("SO(10) relations at matching hold up to O(M54^2/Lambda^2)").
Exact integer arithmetic (Python ints). Imports only ref_core, ref_arena. Output: rc3b_one_phi_quartics_output.txt."""
import sys, pathlib, itertools, time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_core as R
import ref_arena as A

OUT = open(HERE / 'rc3b_one_phi_quartics_output.txt', 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + '\n')


T0 = time.time()
PAIRS = [(a, b) for a in range(10) for b in range(10) if a != b]
PIDX = {p: k for k, p in enumerate(PAIRS)}
THREES = list(itertools.combinations(range(10), 3))
FOURS = list(itertools.combinations(range(10), 4))
S0 = [1] * 6 + [-1] * 4


def comp(sig, idx):
    k = R.POS[sum(1 << i for i in idx)]
    s = R.parity(list(idx))
    return s * int(sig[0][k]), s * int(sig[1][k])


def pairs_tensor(sig):
    sr = np.zeros((len(PAIRS), len(THREES)), dtype=object)
    si = np.zeros((len(PAIRS), len(THREES)), dtype=object)
    for p, (a, b) in enumerate(PAIRS):
        for t, M in enumerate(THREES):
            if a in M or b in M:
                sr[p, t] = 0; si[p, t] = 0
            else:
                sr[p, t], si[p, t] = comp(sig, [a, b] + list(M))
    return sr, si


def single_tensor(sig):
    tr_ = np.zeros((10, len(FOURS)), dtype=object)
    ti = np.zeros((10, len(FOURS)), dtype=object)
    for a in range(10):
        for f, F4 in enumerate(FOURS):
            if a in F4:
                tr_[a, f] = 0; ti[a, f] = 0
            else:
                tr_[a, f], ti[a, f] = comp(sig, [a] + list(F4))
    return tr_, ti


def cdot(Ar, Ai, Br, Bi):
    """(A B) for complex matrices given as (re, im) object arrays."""
    return Ar.dot(Br) - Ai.dot(Bi), Ar.dot(Bi) + Ai.dot(Br)


def ct(Ar, Ai):
    """conjugate transpose."""
    return Ar.T, -Ai.T


def tensors(sig):
    sr, si = pairs_tensor(sig)
    Nr, Ni = cdot(sr, -si, sr.T, si.T)                             # N = conj(s) s^T: N_(ab),(cd) = sum conj(S_abM) S_cdM
    Mr, Mi = cdot(sr, si, sr.T, si.T)                              # holomorphic M = s s^T
    tr_, ti = single_tensor(sig)
    Xr, Xi = cdot(tr_, -ti, tr_.T, ti.T)                           # X_ab = sum conj(Sigma_aF) Sigma_bF
    return (Nr, Ni), (Mr, Mi), (Xr, Xi)


def partial(Pr, Pi, kind):
    """10 x 10 from a 100 x 100 pair matrix P_(ac),(bd'): kind 'chain' T_ab = sum_c P_(ac),(bc)."""
    Tr = np.zeros((10, 10), dtype=object)
    Ti = np.zeros((10, 10), dtype=object)
    for a in range(10):
        for b in range(10):
            sr_, si_ = 0, 0
            for c in range(10):
                if c == a or c == b:
                    continue
                p, q = PIDX[(a, c)], PIDX[(b, c)]
                sr_ += Pr[p, q]; si_ += Pi[p, q]
            Tr[a, b], Ti[a, b] = sr_, si_
    return Tr, Ti


def structures(sig):
    (Nr, Ni), (Mr, Mi), (Xr, Xi) = tensors(sig)
    out = {}
    # T1 = X X (contains J J: the 45-current structure)
    out['X X'] = cdot(Xr, Xi, Xr, Xi)
    # T2 = sum_c (N N)_(ac),(bc)
    NN = cdot(Nr, Ni, Nr, Ni)
    out['N N chain'] = partial(*NN, 'chain')
    # T3 = sum_c (N N^T)_(ac),(bc)
    NNt = cdot(Nr, Ni, Nr.T, Ni.T)
    out['N N^T chain'] = partial(*NNt, 'chain')
    # T4 = sum_{cd} N_(ac),(bd) X_dc
    T4r = np.zeros((10, 10), dtype=object); T4i = np.zeros((10, 10), dtype=object)
    for a in range(10):
        for b in range(10):
            sr_, si_ = 0, 0
            for c in range(10):
                if c == a:
                    continue
                for d in range(10):
                    if d == b:
                        continue
                    p, q = PIDX[(a, c)], PIDX[(b, d)]
                    nr, ni, xr, xi = Nr[p, q], Ni[p, q], Xr[d, c], Xi[d, c]
                    sr_ += nr * xr - ni * xi; si_ += nr * xi + ni * xr
            T4r[a, b], T4i[a, b] = sr_, si_
    out['N X'] = (T4r, T4i)
    # T5 = sum_c (M M^dag)_(ac),(bc), holomorphic pair (2-index) times its conjugate
    MMd = cdot(Mr, Mi, *ct(Mr, Mi))
    out['M M^dag chain'] = partial(*MMd, 'chain')
    return out


def trS(T):
    Tr, Ti = T
    return sum(S0[a] * Tr[a, a] for a in range(10)), sum(S0[a] * Ti[a, a] for a in range(10))


def trI(T):
    Tr, Ti = T
    return sum(Tr[a, a] for a in range(10)), sum(Ti[a, a] for a in range(10))


PTS = [(1, 0), (1, 1), (1, 2), (2, 1), (1, 3)]
ZS = [0, 1, -1, 2, -2, 3]
dl = sp.Symbol('delta', real=True)
zz = sp.Symbol('zz')


def fit(vals, deg):
    rows = [[(x * x + y * y) ** 4, (x * x + y * y) ** 2 * x * x * y * y, (x * y) ** 4] if deg == 4
            else [(x * x + y * y) ** 2, x * x * y * y] for (x, y) in PTS]
    n = len(rows[0])
    sol = sp.Matrix(rows[:n]).LUsolve(sp.Matrix([sp.Integer(v) for v in vals[:n]]))
    ok = all(sum(sol[k] * rows[i][k] for k in range(n)) == sp.Integer(vals[i]) for i in range(len(PTS)))
    return (sum(sol[k] * dl ** k for k in range(n))), ok


data = {}
q2 = {}
okall = True
for zi in ZS:
    rowsS, rowsI, qv = {}, {}, []
    for (x, y) in PTS:
        sig = A.orbit_point(x, y, zi)
        qv.append(R.Q2(sig))
        st = structures(sig)
        for nm, T in st.items():
            rowsS.setdefault(nm, []).append(trS(T))
            rowsI.setdefault(nm, []).append(trI(T))
    f2, ok2 = fit(qv, 2)
    okall &= ok2
    q2[zi] = f2
    for nm in rowsS:
        fr, o1 = fit([v[0] for v in rowsS[nm]], 4)
        fi, o2 = fit([v[1] for v in rowsS[nm]], 4)
        gr, o3 = fit([v[0] for v in rowsI[nm]], 4)
        okall &= o1 and o2 and o3
        data.setdefault(nm, {})[zi] = (fr, fi, gr)
    say(f'   zeta = {zi} done ({time.time() - T0:.0f} s)')
say(f'PS-invariant fits in (s, p) close at the extra point for every structure and zeta: {okall}')
Q2poly = sp.interpolate([(zi, q2[zi]) for zi in ZS[:5]], zz)
say('\nfirst-order slopes d/d delta at D5 of tr(S0 T)/Q2^2 (Re, Im), of tr(T)/Q2^2 (the SO(10)-invariant part), and of '
    'tr(S0~ T)/Q2^2 with S0~ = S0 - 1/5 (the 54 part: what one Phi adds beyond SO(10)-invariant quartics):')
nonzero = []
for nm, byz in data.items():
    polys = [sp.interpolate([(zi, byz[zi][k]) for zi in ZS[:5]], zz) for k in range(3)]
    okz = all(sp.simplify(polys[k].subs(zz, 3) - byz[3][k]) == 0 for k in range(3))
    row = []
    for zn, zv in (('1', 1), ('sqrt2', sp.sqrt(2)), ('2', 2)):
        Q2f = sp.expand(Q2poly.subs(zz, zv))
        sl = [sp.nsimplify(sp.simplify(sp.diff(sp.expand(polys[k].subs(zz, zv)) / Q2f ** 2, dl).subs(dl, 0))) for k in range(3)]
        tl = sp.nsimplify(sl[0] - sl[2] / 5)                       # traceless S0 - 1/5: the 54 (PS-singlet) direction
        row.append(f'zeta {zn}: Re {sl[0]}, Im {sl[1]}, tr T {sl[2]}, tr(S0~ T) {tl}')
        if tl != 0 or sl[1] != 0:
            nonzero.append((nm, zn))
    say(f'   {nm:14s} (zeta-polynomial checked: {okz}): ' + ' | '.join(row))
say(f'\nVERDICT: one-Phi structures whose 54 part tr(S0~ T) has a non-zero first-order slope: {nonzero if nonzero else "none"}')
say(f'run time {time.time() - T0:.0f} s')
OUT.close()
