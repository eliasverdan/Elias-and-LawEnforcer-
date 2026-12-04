"""h22_post_referee_checks.py -- checks run AFTER the referee report (working/referee.txt), 14 Oct 2026.

Post hoc: no kill condition is attached to anything here. Each block re-checks a referee finding or extends one.
  Z  (F1) total zero modes per sector for several contents, with two weightings
  O  (F2) single vacuum orbit on the X_R arena: does the unbroken algebra act transitively on the arena's sphere?
  CS (F8) Chern-Simons invariants of the flat connections (lens space L(3,1)), per factor; lift independence
  T  (F3) tree level plus one loop over ALL 16 sectors for the cone content:
     V(s) = V_{r(s)} + sum_f Delta_f t_f(s), where r(s) is the largest Schmidt rank in the sector's X_R arena,
     V_0 = 0 > V_1 > V_2 (empty arena, rank-one only, spread possible), and Delta_f free per field (any signs).
     LP: can B-I-I be the strict unique global minimum for some (Delta, V_1, V_2)?  Also the referee's {A,B,D} toy.
  R  (F4) the E1 coefficient region where B-I-I is the strict unique maximum of Delta_V t_V + Delta_S t_S
Output: h22_post_referee_checks_output.txt beside this file.
"""
import os
import sys
import io
import itertools
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import h22_twist_identity as T          # noqa: E402  (numpy/scipy from SR/scripts/_deps)
import numpy as np                      # noqa: E402
from scipy.optimize import linprog      # noqa: E402

OUT = io.StringIO()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


SECT = T.SECTORS
NAME = T.name


def zero_modes(content, s, weights=None):
    tot = 0
    for k, f in content.items():
        w = 1 if weights is None else weights[k]
        tot += w * (T.dim(f) - T.twist(f, s))
    return tot


# ---------------------------------------------------------------------------------------------------------------- Z
def block_Z():
    say('=' * 100)
    say('Z (F1). Total zero modes sum_f (dim f - t_f(s)); minimum and maximum over the 16 sectors')
    say('=' * 100)
    G = {k: v for k, v in T.LINEAR_MENU.items() if k.startswith('gauge')}
    E1 = dict(G, **{'Delta_R (10,1,3)': ('10', '1', '3'), 'Delta_L (10b,3,1)': ('10b', '3', '1'),
                    'S6 (6,1,1)': ('6', '1', '1')})
    E2 = dict(E1, **{'Phi (1,2,2)': ('1', '2', '2')})
    E3 = dict(E1, **{'Sigma (15,2,2)': ('15', '2', '2')})
    E4 = dict(T.CONE, **{'Delta_R (10,1,3)': ('10', '1', '3')})
    contents = [('cone (Test S bulk)', T.CONE), ('cone + (1,2,2) + (15,2,2)', dict(T.CONE, **T.CONE_EXTRA)),
                ('E1 minimal linear arena', E1), ('E2 E1 + (1,2,2)', E2), ('E3 E1 + (15,2,2)', E3),
                ('full linear menu', T.LINEAR_MENU), ('E4 cone + bulk (10,1,3)', E4)]
    for label, c in contents:
        # weighting 1: one per counted component (complex for matter, adjoint weight for gauge)
        # weighting 2: real degrees of freedom (gauge 1 per adjoint weight; complex matter 2; the real (6,1,1) 1)
        w2 = {k: (1 if k.startswith('gauge') or k.startswith('S6') else 2) for k in c}
        for wl, w in [('per component', None), ('real d.o.f.', w2)]:
            z = {s: zero_modes(c, s, w) for s in SECT}
            order = sorted(z.items(), key=lambda kv: kv[1])
            mn = order[0][1]
            mins = [NAME(s) for s, v in order if v == mn]
            second = min(v for s, v in order if v > mn)
            mx = order[-1][1]
            maxs = [NAME(s) for s, v in order if v == mx]
            say('  %-28s %-14s min %3d at %-22s next %3d | max %3d at %s'
                % (label, wl, mn, ','.join(mins), second, mx, ','.join(maxs)))
    say('')
    say('  Constrained cone (TCS Prop. S3): a constant rank-one S = x x^T is invariant under g iff g x = +-x; for g of')
    say('  odd order iff g x = x. So the zero-mode variety of the cone in sector s is (4bar x 2)^g / {+-1}, of complex')
    say('  dimension dim(4bar x 2)^g = 8 - t_XR(s): the count follows the 4bar characters (R1 applies).')
    xr = T.CONE['X_R (4b,1,2)']
    say('  check: dim (4bar x 2)^g per sector: ' + ' '.join('%s %d' % (NAME(s), T.dim(xr) - T.twist(xr, s))
                                                         for s in SECT))
    say('')


# ---------------------------------------------------------------------------------------------------------------- O
W = np.exp(2j * np.pi / 3)


def su4_diag(e):
    return np.diag([W ** k for k in e])


def su2_diag(f):
    return np.diag([W ** k for k in f])


def gens_su(n):
    """Basis of su(n) as anti-Hermitian matrices."""
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex)
            m[i, j], m[j, i] = 1, -1
            out.append(m)
            m = np.zeros((n, n), complex)
            m[i, j], m[j, i] = 1j, 1j
            out.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1j
        m[k, k] = -1j * k
        out.append(m)
    return out


def centraliser(gens, g):
    """Real basis of {X in span(gens) : g X g^-1 = X}."""
    A = []
    for X in gens:
        Y = g @ X @ np.linalg.inv(g) - X
        A.append(np.concatenate([Y.real.ravel(), Y.imag.ravel()]))
    A = np.array(A).T
    _, s, vt = np.linalg.svd(A)
    null = vt[np.sum(s > 1e-9):]
    return [sum(c * X for c, X in zip(v, gens)) for v in null]


def block_O(rng):
    say('=' * 100)
    say('O (F2). Is the vacuum orbit unique on the X_R (4bar,1,2) arena? (orbit dim at a generic unit vector vs sphere)')
    say('=' * 100)
    g4, g2 = gens_su(4), gens_su(2)
    # X_R in 4bar x 2: an element (A4, AL, AR) acts on X (4x2 matrix) by X -> conj(A4) X + X AR^T (AL acts trivially)
    for s in SECT:
        e4, fL, fR = T.SU4[s[0]], T.SU2[s[1]], T.SU2[s[2]]
        c4 = centraliser(g4, su4_diag(e4))
        cR = centraliser(g2, su2_diag(fR))
        # arena: entries (i,a) with -e_i + f_a = 0 mod 3
        arena = [(i, a) for i in range(4) for a in range(2) if ((-e4[i] + fR[a]) % 3) == 0]
        if not arena:
            say('  %-8s arena empty (no X_R condensate)' % NAME(s))
            continue
        nC = len(arena)
        sphere_dim = 2 * nC - 1
        dims = []
        for _ in range(5):
            v = np.zeros((4, 2), complex)
            for (i, a) in arena:
                v[i, a] = rng.normal() + 1j * rng.normal()
            v /= np.linalg.norm(v)
            tang = []
            for X in c4:
                tang.append(np.conj(X) @ v)
            for X in cR:
                tang.append(v @ X.T)
            # U(1)_{B-L} is inside c4 (traceless diag); include also the U(1) of SU(2)_R: inside cR. Real span:
            M = np.array([np.concatenate([t.real.ravel(), t.imag.ravel()]) for t in tang]).T
            dims.append(np.linalg.matrix_rank(M, tol=1e-8))
        od = max(dims)
        say('  %-8s arena C^%d, sphere dim %2d, orbit dim %2d -> %s' %
            (NAME(s), nC, sphere_dim, od, 'single orbit per radius' if od == sphere_dim else 'a family of orbits'))
    say('')


# ---------------------------------------------------------------------------------------------------------------- CS
def cs_value(e, p=3):
    """CS of a diagonal flat SU(N) connection on L(p,1) with eigenvalue exponents e (mod p): -sum a_i^2/(2p) mod 1,
    a_i integer lifts with sum 0. Returns (value, lift-independent?)."""
    vals = set()
    n = len(e)
    for shifts in itertools.product(range(-2, 3), repeat=n):
        a = [e[i] + p * shifts[i] for i in range(n)]
        if sum(a) != 0:
            continue
        vals.add(Fraction(-sum(x * x for x in a), 2 * p) % 1)
    return vals


def block_CS():
    say('=' * 100)
    say('CS (F8). Chern-Simons invariants of the flat connections on L(3,1), per factor (mod 1)')
    say('=' * 100)
    cs4 = {}
    for k, e in T.SU4.items():
        v = cs_value(e)
        cs4[k] = v
        say('  SU(4) %-5s exponents %s : CS %s %s' % (k, e, sorted(str(x) for x in v),
                                                     '(lift independent)' if len(v) == 1 else '(LIFT DEPENDENT)'))
    cs2 = {}
    for k, f in T.SU2.items():
        v = cs_value(f)
        cs2[k] = v
        say('  SU(2) %-5s exponents %s : CS %s %s' % (k, f, sorted(str(x) for x in v),
                                                     '(lift independent)' if len(v) == 1 else '(LIFT DEPENDENT)'))
    integral = [NAME(s) for s in SECT if all(list(x)[0] == 0 for x in (cs4[s[0]], cs2[s[1]], cs2[s[2]]))]
    total = [NAME(s) for s in SECT if (list(cs4[s[0]])[0] + list(cs2[s[1]])[0] + list(cs2[s[2]])[0]) % 1 == 0]
    say('  integral in every factor: %s' % integral)
    say('  total CS integral (equal levels): %s' % total)
    say('')


# ---------------------------------------------------------------------------------------------------------------- T
def max_rank(arena):
    rows = {i for i, a in arena}
    if not arena:
        return 0
    for (i, a), (j, b) in itertools.combinations(arena, 2):
        if i != j and a != b:
            return 2
    return 1


def block_T():
    say('=' * 100)
    say('T (F3). Tree level (rank of the X_R arena) plus one loop (linear, one free coefficient per field)')
    say('=' * 100)
    r = {}
    for s in SECT:
        e4, fR = T.SU4[s[0]], T.SU2[s[2]]
        arena = [(i, a) for i in range(4) for a in range(2) if ((-e4[i] + fR[a]) % 3) == 0]
        r[s] = max_rank(arena)
    say('  largest Schmidt rank in the X_R arena: ' + ' '.join('%s %d' % (NAME(s), r[s]) for s in SECT))
    content = T.CONE
    keys = list(content.keys())
    tw = {s: np.array([T.twist(content[k], s) for k in keys], float) for s in SECT}
    target = ('B', 'I', 'I')
    # variables: Delta (len keys), V1, V2.  Constraints (A_ub x <= b_ub):
    #   V2 - V1 <= -1            (spread strictly deeper, normalised)
    #   V1 <= 0                  (condensation lowers the energy; V1 = 0 allowed as a relaxation)
    #   for s != target: [V_r(target) + D.t(target)] - [V_r(s) + D.t(s)] <= -1
    n = len(keys)

    def vrow(rr):
        z = np.zeros(2)
        if rr == 1:
            z[0] = 1
        elif rr == 2:
            z[1] = 1
        return z
    A, b = [], []
    A.append(np.concatenate([np.zeros(n), [-1, 1]]))
    b.append(-1)
    A.append(np.concatenate([np.zeros(n), [1, 0]]))
    b.append(0)
    for s in SECT:
        if s == target:
            continue
        row = np.concatenate([tw[target] - tw[s], vrow(r[target]) - vrow(r[s])])
        A.append(row)
        b.append(-1)
    res = linprog(np.zeros(n + 2), A_ub=np.array(A), b_ub=np.array(b), bounds=[(None, None)] * (n + 2),
                  method='highs')
    say('  LP over all 16 sectors, cone content (per-field Delta, any signs; 0 >= V1 > V2): B-I-I strict unique global'
        ' minimum possible: %s (linprog status %d)' % ('YES' if res.status == 0 else 'no', res.status))
    if res.status == 0:
        say('    witness Delta = %s, V1 = %.3f, V2 = %.3f' % (np.round(res.x[:n], 3), res.x[n], res.x[n + 1]))
    # the referee's toy over {A-I-I, B-I-I, D-I-I}
    sub = [('A', 'I', 'I'), ('B', 'I', 'I'), ('D', 'I', 'I')]
    A2, b2 = [A[0], A[1]], [b[0], b[1]]
    for s in sub:
        if s == target:
            continue
        A2.append(np.concatenate([tw[target] - tw[s], vrow(r[target]) - vrow(r[s])]))
        b2.append(-1)
    res2 = linprog(np.zeros(n + 2), A_ub=np.array(A2), b_ub=np.array(b2), bounds=[(None, None)] * (n + 2),
                   method='highs')
    say('  the same LP restricted to {A-I-I, B-I-I, D-I-I} (the referee toy): %s'
        % ('YES (a window exists)' if res2.status == 0 else 'no'))
    # which sectors block B-I-I: drop one sector at a time
    blockers = []
    for s0 in SECT:
        if s0 == target:
            continue
        A3, b3 = [A[0], A[1]], [b[0], b[1]]
        for s in SECT:
            if s in (target, s0):
                continue
            A3.append(np.concatenate([tw[target] - tw[s], vrow(r[target]) - vrow(r[s])]))
            b3.append(-1)
        res3 = linprog(np.zeros(n + 2), A_ub=np.array(A3), b_ub=np.array(b3), bounds=[(None, None)] * (n + 2),
                       method='highs')
        if res3.status == 0:
            blockers.append(NAME(s0))
    say('  sectors whose removal alone would let B-I-I win: %s' % (blockers if blockers else 'none (several block it)'))
    say('')


# ---------------------------------------------------------------------------------------------------------------- R
def block_R():
    say('=' * 100)
    say('R (F4). E1: the set of (Delta_V, Delta_S) for which B-I-I is the strict unique maximum')
    say('=' * 100)
    G = {k: v for k, v in T.LINEAR_MENU.items() if k.startswith('gauge')}
    E1 = dict(G, **{'Delta_R (10,1,3)': ('10', '1', '3'), 'Delta_L (10b,3,1)': ('10b', '3', '1'),
                    'S6 (6,1,1)': ('6', '1', '1')})
    tv = {s: (sum(T.twist(f, s) for k, f in E1.items() if k.startswith('gauge')),
              sum(T.twist(f, s) for k, f in E1.items() if not k.startswith('gauge'))) for s in SECT}
    angles = np.linspace(0, 2 * np.pi, 72001)
    win = []
    for th in angles:
        dv, ds = np.cos(th), np.sin(th)
        val = {s: dv * tv[s][0] + ds * tv[s][1] for s in SECT}
        b = val[('B', 'I', 'I')]
        if all(b > v + 1e-12 for s, v in val.items() if s != ('B', 'I', 'I')):
            win.append(th)
    win = np.array(win)
    if len(win):
        # report as Delta_V/Delta_S range with Delta_S > 0
        ratios = np.cos(win) / np.sin(win)
        say('  B-I-I strict unique max for Delta_S > 0 and Delta_V/Delta_S in (%.4f, %.4f) (angular scan, 72001 pts);'
            ' Delta_S < 0 never (it is then the minimum with the same window)' % (ratios.min(), ratios.max()))
        say('  all window angles have Delta_S > 0: %s' % bool((np.sin(win) > 0).all()))
    say('')


def main():
    rng = np.random.default_rng(20261015)
    say('h22_post_referee_checks.py (post hoc; checks of referee findings F1, F2, F3, F4, F8)')
    say('')
    block_Z()
    block_O(rng)
    block_CS()
    block_T()
    block_R()
    with open(os.path.join(HERE, 'h22_post_referee_checks_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())


if __name__ == '__main__':
    main()
