"""ref_orbits_more.py -- the reading V-EQ and its real variant beyond the record's 14 representatives (own code).
Part A: other placements and orbits of Sym^2(C^8) (f = 0.7; S2 draw 0 and referee draws 0, 1).
Part B: Yukawa loci for D5 and CB (real Yukawas; weak-pair degeneracies; one quark-lepton pair degenerate).
Usage (from referee_s2/): python ref_orbits_more.py > ref_orbits_more_run1_output.txt
"""
import sys, time
sys.dont_write_bytecode = True
import numpy as np
import ref_lib as R

T0 = time.time()
say = lambda *a: print(*a, flush=True)
say('ref_orbits_more started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
n = R.N1
rng = np.random.default_rng(4242)
c4 = np.eye(4)
e2 = np.eye(2)


def kronH(colour_sym, weak_sym):
    """H = colour (x) weak as an 8 x 8 matrix in the index i = 2 I + t."""
    return np.kron(colour_sym, weak_sym).astype(complex)


def outer(v):
    return np.outer(v, v)


def crand(shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


L3 = outer(c4[3])                                   # lepton colour line
eps = np.array([[0, 1], [-1, 0]])
CASES = []
w = np.array([np.cos(np.pi / 7), np.exp(0.3j) * np.sin(np.pi / 7)])
CASES.append(('D5, SU(2)_R-rotated (w generic)', kronH(L3, outer(w))))
CASES.append(('D5 orbit on e_R e_R', kronH(L3, outer(e2[1]))))
c = np.cos(0.3) * c4[3] + np.sin(0.3) * c4[2]
CASES.append(('D5 orbit, colour mixed (lepton/quark, 0.3)', kronH(outer(c), outer(e2[0]))))
CASES.append(('D5 orbit on a quark colour (u_R u_R)', kronH(outer(c4[0]), outer(e2[0]))))
CASES.append(('CB orbit, heterotic placement h = sigma_1', kronH(L3, np.array([[0, 1], [1, 0]]))))
hr = crand((2, 2)); hr = hr + hr.T
CASES.append(('CB class, random complex rank-2 h', kronH(L3, hr)))
CASES.append(('CB(0.1)', kronH(L3, np.diag([1, 0.1]))))
CASES.append(('CB(0.9 e^{0.7i})', kronH(L3, np.diag([1, 0.9 * np.exp(0.7j)]))))
H = kronH(L3, outer(e2[0])) + 0.1 * kronH(outer(c4[0]), outer(e2[0]))
CASES.append(('D5 + 0.1 u_R u_R', H))
v1 = R.ev8(3, 0); v2 = R.ev8(2, 1)
CASES.append(('D5 + 0.1 (nu_R d_R^2 sym)', outer(v1) + 0.1 * (np.outer(v1, v2) + np.outer(v2, v1))))
v = crand(8)
CASES.append(('random rank one', outer(v)))
v, u = crand(8), crand(8)
CASES.append(('random rank two', outer(v) + outer(u)))
X = crand((8, 8))
CASES.append(('random generic', X + X.T))
a23 = np.zeros((4, 4)); a23[2, 3], a23[3, 2] = 1, -1
CASES.append(('(6,1,1) on colours 2,3 (with lepton)', kronH(a23, eps)))
CASES.append(('D5 + 0.3 (6,1,1)_{23}', kronH(L3, outer(e2[0])) + 0.3 * kronH(a23, eps)))
# random G_PS-type rotations of D5 that keep the lepton colour: SU(3) x U(1) on colour, SU(2)_R
U3 = np.linalg.qr(crand((3, 3)))[0]
Uc = np.eye(4, dtype=complex); Uc[:3, :3] = U3; Uc[3, 3] = np.exp(0.4j)
W2 = np.linalg.qr(crand((2, 2)))[0]
G = np.kron(Uc, W2)
CASES.append(('D5 rotated by SU(3) x U(1) x U(2)_R (aligned)', G @ kronH(L3, outer(e2[0])) @ G.T))
CASES.append(('CB rotated by SU(3) x U(1) x U(2)_R (aligned)', G @ kronH(L3, e2) @ G.T))
U4 = np.linalg.qr(crand((4, 4)))[0]
G2 = np.kron(U4, W2)
CASES.append(('D5 rotated by random U(4) x U(2)_R (misaligned)', G2 @ kronH(L3, outer(e2[0])) @ G2.T))
CASES.append(('CB rotated by random U(4) x U(2)_R (misaligned)', G2 @ kronH(L3, e2) @ G2.T))

DR = [('s2', 0, R.ysm_draw_s2(0)), ('ref', 0, R.ysm_draw_ref(0)), ('ref', 1, R.ysm_draw_ref(1))]
GAPS = []


def gap_line():
    g = np.array(GAPS)
    return ('real closure: smallest accepted s.v. %.1e, largest rejected %.1e, generators outside Cl %.1e ; complex '
            'closure: smallest accepted %.1e, largest rejected %.1e' % (g[:, 0].min(), g[:, 1].max(), g[:, 2].max(),
                                                                        g[:, 3].min(), g[:, 4].max()))
say('\n== Part A: other orbits and placements, V-EQ at f = 0.7 ==')
for lab, H in CASES:
    H = (H + H.T) / 2
    DM = R.majorana_L(H / np.linalg.norm(H))
    A = R.commutant_in_A(DM, R.A_PS)
    tk = np.linalg.svd(H, compute_uv=False)
    rk = int(np.sum(tk > 1e-9 * tk[0]))
    st = R.stab_dim(DM)
    res = []
    for (src, k, yk) in DR:
        D = R.D_full(H, 0.7, yk)
        h = R.hodge_ref(D, A, rng=np.random.default_rng(55 + k))
        Qr, inf = R.real_closure_in(h['Q'], h['gens'], n)
        GAPS.append((inf['acc_min'], inf['rej_max'], inf['gens_outside_Cl'], h['gap_closure']['acc_min'],
                     h['gap_closure']['rej_max']))
        res.append('(%d,%d|%d) C:%s R:%s b:%s' % (h['dimClp'], h['dimCl'], Qr.shape[0], 'Y' if h['holds'] else 'n',
                                               'Y' if (h['holds'] and Qr.shape[0] == 2 * h['dimCl']) else 'n',
                                               'Y' if (h['r2'] < 1e-9 or h['r2abs'] < 1e-20) else 'n'))
    say('  %-48s Takagi rank %d, stab %2d, dim A_EQ %2d : %s' % (lab, rk, st, len(A), ' ; '.join(res)))
say('  (format: (dim Cl\', dim Cl | dim_R Cl_R) C: complex (a), R: real (a), b: second order)  time %.0f s'
    % (time.time() - T0))
say('  gaps: ' + gap_line())
GAPS.clear()

say('\n== Part B: Yukawa loci, V-EQ at f = 0.7 (D5 and CB) ==')
O = R.orbits14()


def locus(kind, j):
    r = np.random.default_rng(9000 + j)
    cg = lambda: complex(r.normal(), r.normal())
    ph = lambda: np.exp(1j * r.uniform(0, 2 * np.pi))
    if kind == 'real generic':
        return tuple(r.normal(size=4))
    if kind == '|y_u| = |y_d| (phases differ)':
        yu = cg(); return (yu, cg(), abs(yu) * ph(), cg())
    if kind == 'y_u = y_d':
        yu = cg(); return (yu, cg(), yu, cg())
    if kind == '|y_nu| = |y_e| (phases differ)':
        yn = cg(); return (cg(), yn, cg(), abs(yn) * ph())
    if kind == 'y_nu = y_e':
        yn = cg(); return (cg(), yn, cg(), yn)
    if kind == 'one q-l pair: |y_nu| = |y_u|':
        yu = cg(); return (yu, abs(yu) * ph(), cg(), cg())
    if kind == 'both q-l pairs (DDS locus)':
        yu, yd = cg(), cg(); return (yu, abs(yu) * ph(), yd, abs(yd) * ph())
    raise ValueError(kind)


for kind in ('real generic', '|y_u| = |y_d| (phases differ)', 'y_u = y_d', '|y_nu| = |y_e| (phases differ)',
             'y_nu = y_e', 'one q-l pair: |y_nu| = |y_u|', 'both q-l pairs (DDS locus)'):
    for name in ('D5', 'CB'):
        H = O[name]
        A = R.commutant_in_A(R.majorana_L(H / np.linalg.norm(H)), R.A_PS)
        res = []
        for j in range(4):
            yk = locus(kind, j)
            D = R.D_full(H, 0.7, yk)
            h = R.hodge_ref(D, A, rng=np.random.default_rng(77 + j))
            Qr, inf = R.real_closure_in(h['Q'], h['gens'], n)
            GAPS.append((inf['acc_min'], inf['rej_max'], inf['gens_outside_Cl'], h['gap_closure']['acc_min'],
                         h['gap_closure']['rej_max']))
            res.append('(%d,%d|%d)%s%s' % (h['dimClp'], h['dimCl'], Qr.shape[0], 'C' if h['holds'] else '-',
                                           'R' if (h['holds'] and Qr.shape[0] == 2 * h['dimCl']) else '-'))
        say('  %-32s %-3s %s' % (kind, name, ' '.join(res)))
say('  (format: (dim Cl\', dim Cl | dim_R Cl_R), C = complex (a) holds, R = real (a) holds)')
say('  gaps: ' + gap_line())
GAPS.clear()

say('\n== Part C: the 14 representatives with the coordinate real closure (S2 draw 0, f = 0.7) ==')
for name, H in O.items():
    A = R.commutant_in_A(R.majorana_L(H / np.linalg.norm(H)), R.A_PS)
    D = R.D_full(H, 0.7, R.ysm_draw_s2(0))
    h = R.hodge_ref(D, A, rng=np.random.default_rng(3))
    Qr, inf = R.real_closure_in(h['Q'], h['gens'], n)
    GAPS.append((inf['acc_min'], inf['rej_max'], inf['gens_outside_Cl'], h['gap_closure']['acc_min'],
                 h['gap_closure']['rej_max']))
    extra = ''
    if name in ('D5', 'CB', 'CB(1/2)'):
        extra = (' ; dist(P_lep_anti) %.1e, dist(i P_lep_anti) %.1e, dist(i 1) %.1e, dist(i P_part) %.1e, '
                 'dist(i P_quark_anti) %.1e' % (R.dist_in_coords(R.P_lep_anti, h['Q'], Qr),
                                                R.dist_in_coords(1j * R.P_lep_anti, h['Q'], Qr),
                                                R.dist_in_coords(1j * np.eye(n), h['Q'], Qr),
                                                R.dist_in_coords(1j * R.P_part, h['Q'], Qr),
                                                R.dist_in_coords(1j * (R.P_anti - R.P_lep_anti), h['Q'], Qr)))
    say('  %-11s (dim Cl\', dim Cl | dim_R Cl_R) = (%d, %d | %d) complex (a) %s, real (a) %s%s'
        % (name, h['dimClp'], h['dimCl'], Qr.shape[0], h['holds'], h['holds'] and Qr.shape[0] == 2 * h['dimCl'], extra))
say('  gaps: ' + gap_line())
say('\ndone %.0f s ; finished (UTC) %s' % (time.time() - T0, time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())))
