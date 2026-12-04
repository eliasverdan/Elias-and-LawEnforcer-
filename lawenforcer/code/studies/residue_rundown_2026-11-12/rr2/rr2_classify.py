# rr2_classify.py - item RR2, step S1 (classification) and controls C-a, C-c. numpy only.
# Run:  python rr2_classify.py > rr2_classify_runN_output.txt
import sys
import numpy as np
from rr2_common import *

rng = np.random.default_rng(20261112)
FAIL = []


def say(*a):
    print(*a); sys.stdout.flush()


def check(label, cond, detail=''):
    say('  [%s] %s %s' % ('PASS' if cond else 'FAIL', label, detail))
    if not cond:
        FAIL.append(label)
    return cond


def commutant_dim(gens, n):
    """Dimension of {A in End_R(R^n): [A, g] = 0 for all g in gens} and a basis."""
    rows = []
    for g in gens:
        cols = []
        for k in range(n * n):
            A = np.zeros(n * n); A[k] = 1.0; A = A.reshape(n, n)
            cols.append((A @ g - g @ A).reshape(-1))
        rows.append(np.array(cols).T)
    N = null_space(np.vstack(rows).astype(complex))
    return N.shape[1], [np.real(N[:, k]).reshape(n, n) for k in range(N.shape[1])]


say('=' * 110)
say('RR2 S1: classification. Vector generators from the record\'s Cl(10) (copy of fsk_run.py cl_euclid).')
say('=' * 110)

# ---------------------------------------------------------------------------------------------------------------
# controls C-a (record T2) and the vector action of the antipode
# ---------------------------------------------------------------------------------------------------------------
say('\n-- control C-a (record null-direction test T2) --')
check('omega^2 = -1', np.max(np.abs(OMEGA @ OMEGA + I32)) < 1e-12)
w = np.linalg.eigvals(OMEGA)
check('omega eigenspaces 16 (+i) and 16 (-i)', int(np.sum(np.abs(w - 1j) < 1e-9)) == 16 and int(np.sum(np.abs(w + 1j) < 1e-9)) == 16)
for eps, want in ((1, 0), (-1, 0), (1j, 16), (-1j, 16)):
    d = null_space(eps * OMEGA - I32).shape[1]
    check('eps = %s: invariant dimension %d (record: %d)' % (str(eps), d, want), d == want)
check('omega = G6 G4', np.max(np.abs(OMEGA - G6 @ G4)) < 1e-12)
Rz = vec_action(OMEGA, 0)
check('omega covers -1 in SO(10)', np.max(np.abs(Rz + np.eye(10))) < 1e-12)

# ---------------------------------------------------------------------------------------------------------------
# subalgebras on the vector representation
# ---------------------------------------------------------------------------------------------------------------
E = {p: (Ev, S) for (p, Ev, S) in SO_BASIS}
so6_vec = [E[p][0][:6, :6] for p in E if p[1] <= 6]
so4_vec = [E[p][0][6:, 6:] for p in E if p[0] >= 7]
# complex structure J on R^6 as in quotient_report l.197: J = (1/2)(G12 + G34 + G56) on spinors; vector: E12 + E34 + E56
Jv = E[(1, 2)][0] + E[(3, 4)][0] + E[(5, 6)][0]
J6 = Jv[:6, :6]
check('J6^2 = -1 on R^6', np.max(np.abs(J6 @ J6 + np.eye(6))) < 1e-12)
# u(3) = centraliser of J in so(6); su(3) = its traceless part (remove J itself)
cb, idx6 = centraliser([Jv], block=6)
u3 = [vec_element(cb[:, k], idx6)[:6, :6] for k in range(cb.shape[1])]
u3_spin = [spin_element(np.real(cb[:, k]), idx6) for k in range(cb.shape[1])]
say('  dim centraliser of J in so(6) = %d (u(3) expected 9)' % len(u3))
# su(3): remove the component along J (orthogonal projection in the trace form)
su3 = []
for A in u3:
    c = np.trace(A.T @ J6) / np.trace(J6.T @ J6)
    B = A - c * J6
    if np.max(np.abs(B)) > 1e-9:
        su3.append(B)
r_su3 = np.linalg.matrix_rank(np.array([B.reshape(-1) for B in su3]), tol=1e-9)
check('su(3) has dimension 8', r_su3 == 8, '(rank %d)' % r_su3)
# su(2)_L and su(2)_R in so(4): L acts non-trivially on G4 = +1 (record: s3 = +1 <-> (2,1))
P4p = P4(1); P4m = P4(-1)
so4_spin = [(p, E[p][1]) for p in E if p[0] >= 7]
M_L = np.array([(S @ P4m).reshape(-1) for (p, S) in so4_spin]).T      # combos vanishing on G4 = -1  -> su(2)_L
M_R = np.array([(S @ P4p).reshape(-1) for (p, S) in so4_spin]).T      # combos vanishing on G4 = +1  -> su(2)_R
nL = null_space(M_L); nR = null_space(M_R)
check('su(2)_L and su(2)_R each of dimension 3', nL.shape[1] == 3 and nR.shape[1] == 3)


def so4_combo(co):
    co = np.real(co) if np.max(np.abs(np.imag(co))) < 1e-9 else co
    return sum(np.real(c) * E[p][0][6:, 6:] for c, (p, S) in zip(co, so4_spin))


# make real bases
def real_basis(N):
    M = np.hstack([np.real(N), np.imag(N)])
    u, s, vh = np.linalg.svd(M, full_matrices=False)
    r = int(np.sum(s > 1e-9))
    return u[:, :r]


bL = real_basis(nL); bR = real_basis(nR)
su2L = [so4_combo(bL[:, k]) for k in range(bL.shape[1])]
su2R = [so4_combo(bR[:, k]) for k in range(bR.shape[1])]
check('real bases of su(2)_L, su(2)_R have 3 elements', len(su2L) == 3 and len(su2R) == 3)
su2D = [a + b for a, b in zip(su2L, su2R)]     # placeholder; the diagonal su(2) is built below as so(3) fixing an axis
so3_axis = [E[(8, 9)][0][6:, 6:], E[(8, 10)][0][6:, 6:], E[(9, 10)][0][6:, 6:]]   # so(3) fixing axis 7

say('\n-- S1a: Pati-Salam --')
d6, _ = commutant_dim(so6_vec, 6); d4, _ = commutant_dim(so4_vec, 4)
check('commutant of so(6) in End(R^6) has dimension 1', d6 == 1, '(%d)' % d6)
check('commutant of so(4) in End(R^4) has dimension 1', d4 == 1, '(%d)' % d4)
say('  => orthogonal elements commuting with SO(6) x SO(4): (s6, s4), s6, s4 = +-1  [A from the two dimensions].')
for s6 in (1, -1):
    for s4 in (1, -1):
        fixed_cover = (s6 == 1 and s4 == 1)
        fixed_N = (s6 == s4)
        say('     (%+d, %+d): fixed points on S^5 x S^3: %s; acts on N as %s' % (
            s6, s4, 'all' if fixed_cover else 'none',
            'the identity' if fixed_N else 'a FREE involution (N -> RP^5 x RP^3)'))
say('  => K1: no non-free Gamma has a centraliser containing Pati-Salam.')

say('\n-- S1b: Standard Model, record embedding --')
d6s, B6 = commutant_dim(su3, 6)
d4s, B4 = commutant_dim(su2L, 4)
check('commutant of su(3)_c in End_R(R^6) has dimension 2 (span{1, J})', d6s == 2, '(%d)' % d6s)
span6 = np.array([np.eye(6).reshape(-1), J6.reshape(-1)])
res6 = max(np.linalg.norm(b.reshape(-1) - span6.T @ np.linalg.lstsq(span6.T, b.reshape(-1), rcond=None)[0]) for b in B6)
check('  it is span{1, J}', res6 < 1e-9, '(residual %.1e)' % res6)
check('commutant of su(2)_L in End_R(R^4) has dimension 4 (quaternions)', d4s == 4, '(%d)' % d4s)
# the commutant of su(2)_L is spanned by 1 and su(2)_R
span4 = np.array([np.eye(4).reshape(-1)] + [b.reshape(-1) for b in su2R])
res4 = max(np.linalg.norm(b.reshape(-1) - span4.T @ np.linalg.lstsq(span4.T, b.reshape(-1), rcond=None)[0]) for b in B4)
check('  it is span{1, su(2)_R}', res4 < 1e-9, '(residual %.1e)' % res4)
# orthogonal elements: cos t + sin t J ; q0 + q.I  (I_k = normalised su(2)_R generators, I_k^2 = -1)
Ik = []
for b in su2R:
    n2 = -np.trace(b @ b) / 4.0
    Ik.append(b / np.sqrt(n2))
check('normalised su(2)_R generators square to -1', all(np.max(np.abs(I @ I + np.eye(4))) < 1e-9 for I in Ik))
say('  eigenvalues of g6 = cos t + sin t J and distance of its spectrum from {+1, -1}:')
worst6 = []
for t in np.linspace(0, 2 * np.pi, 721):
    g6 = np.cos(t) * np.eye(6) + np.sin(t) * J6
    ev = np.linalg.eigvals(g6)
    dist = min(np.min(np.abs(ev - 1)), np.min(np.abs(ev + 1)))
    worst6.append((t, dist, min(abs(np.sin(t)), 1.0)))
ok6 = all(abs(d - 2 * min(abs(np.sin(t / 2)), abs(np.cos(t / 2)))) < 1e-9 for (t, d, _) in worst6)
check('spec(g6) = {e^{it} x3, e^{-it} x3}: distance to {+-1} = 2 min(|sin t/2|, |cos t/2|), zero only at t = 0, pi', ok6)
bad4 = 0; n4 = 0
for _ in range(20000):
    q = rng.standard_normal(4); q /= np.linalg.norm(q)
    g4 = q[0] * np.eye(4) + q[1] * Ik[0] + q[2] * Ik[1] + q[3] * Ik[2]
    ev = np.linalg.eigvals(g4)
    dist = min(np.min(np.abs(ev - 1)), np.min(np.abs(ev + 1)))
    want = min(np.sqrt(2 - 2 * q[0]), np.sqrt(2 + 2 * q[0]))       # |e^{i phi} -+ 1| with cos phi = q0
    n4 += 1
    if abs(dist - want) > 1e-7 or abs(abs(np.linalg.det(g4)) - 1) > 1e-9:
        bad4 += 1
check('unit quaternion q on the right: spec = {q0 +- i|q_vec|} x2, an eigenvalue +-1 only for q = +-1 (20000 random q)', bad4 == 0)
say('  => an element of O(6) x O(4) commuting with SU(3)_c x SU(2)_L is (e^{it}, q); it fixes a point of')
say('     S^5 x S^3 iff e^{it} = 1 and q = 1; its product with z = (-1,-1) does iff e^{it} = -1 and q = -1.')
say('  => K2: the only such elements with a fixed point on N are 1 and z, which act trivially on N.   [A + C]')
say('     With U(1)_Y added, q is restricted to exp(phi T3R): the same conclusion.')
# cross-check by brute force on a grid: g = (e^{it}, q) fixed point on N  <=>  common eigenvalue +1 or common -1
cnt = 0; nonfree = 0
for t in np.linspace(0, 2 * np.pi, 49):
    for ph in np.linspace(0, 2 * np.pi, 49):
        for ax in range(3):
            g6 = np.cos(t) * np.eye(6) + np.sin(t) * J6
            g4 = np.cos(ph) * np.eye(4) + np.sin(ph) * Ik[ax]
            e6 = np.linalg.eigvals(g6); e4 = np.linalg.eigvals(g4)
            fp = (np.min(np.abs(e6 - 1)) < 1e-9 and np.min(np.abs(e4 - 1)) < 1e-9) or \
                 (np.min(np.abs(e6 + 1)) < 1e-9 and np.min(np.abs(e4 + 1)) < 1e-9)
            triv = (np.max(np.abs(g6 - np.eye(6))) < 1e-9 and np.max(np.abs(g4 - np.eye(4))) < 1e-9) or \
                   (np.max(np.abs(g6 + np.eye(6))) < 1e-9 and np.max(np.abs(g4 + np.eye(4))) < 1e-9)
            cnt += 1
            if fp and not triv:
                nonfree += 1
check('grid of %d elements (e^{it}, exp(phi I_k)): none is non-free on N except 1 and z' % cnt, nonfree == 0)

say('\n-- S1c: other embeddings of su(3) + su(2) + u(1) in so(6) + so(4) --')
say('  [A] su(3) in su(4) = so(6) is unique up to conjugacy (4 = 3 + 1). Its centraliser in so(6) + so(4) is')
say('      u(1)_J + su(2)_L + su(2)_R. An su(2) in su(2)_L + su(2)_R is L, R (exchanged by O(4)) or the DIAGONAL')
say('      so(3) fixing an axis of R^4. So besides the record embedding there is one: weak su(2) = so(3)_diag.')
# check: centraliser of su(3) in so(6)+so(4)
su3_10 = []
for B in su3:
    T = np.zeros((10, 10)); T[:6, :6] = B; su3_10.append(T)
cball, idxall = centraliser(su3_10)
check('centraliser of su(3) in so(6) + so(4) has dimension 1 + 6 = 7', cball.shape[1] == 7, '(%d)' % cball.shape[1])
d4d, B4d = commutant_dim(so3_axis, 4)
check('commutant of so(3)_diag in End(R^4) has dimension 2 (diag(a, b, b, b))', d4d == 2, '(%d)' % d4d)
say('  => orthogonal elements commuting with SU(3) x SO(3)_diag: (e^{it}, diag(s, s\', s\', s\')). Non-free on N:')
say('     (1, diag(1,-1,-1,-1)) fixed locus S^5 x S^0, and (1, diag(-1,1,1,1)) fixed locus S^5 x S^2; both reverse')
say('     the orientation of S^3 (class B).')
# family content under su(3) + so(3)_diag + u(1)_J : is the record's 16 self-conjugate?
Pfam = (I32 - 1j * OMEGA) / 2            # eps = -i: omega = +i
wv, V = np.linalg.eigh(Pfam); Vfam = V[:, wv > 0.5]
# algebra: centraliser of J (u(3)) in so(6), plus so(3)_diag
so3d_10 = []
for A in so3_axis:
    T = np.zeros((10, 10)); T[6:, 6:] = A; so3d_10.append(T)
# coefficient basis for u(3) + so(3)_diag over SO_BASIS
pairs = [p for (p, _, _) in SO_BASIS]
cols = []
cbJ, idxJ = centraliser([Jv], block=6)
for k in range(cbJ.shape[1]):
    v = np.zeros(len(SO_BASIS)); v[idxJ] = np.real(cbJ[:, k]); cols.append(v)
for p in ((8, 9), (8, 10), (9, 10)):
    v = np.zeros(len(SO_BASIS)); v[pairs.index(p)] = 1.0; cols.append(v)
alg_diag = np.array(cols).T; idx_full = list(range(len(SO_BASIS)))
sc_diag = self_conjugate(alg_diag, idx_full, Vfam, rng, on64=False)
check('the record\'s 16 is SELF-CONJUGATE (vectorlike) under SU(3) x SO(3)_diag x U(1)_J', sc_diag)
# and under the record embedding su(3) + su(2)_L + u(1)_Y it is complex: build Y = (B-L)/2 + T3R up to normalisation;
# here it suffices that it is complex under su(3) + su(2)_L + u(1)_J + u(1)_R (a larger abelian part).
cols = []
for k in range(cbJ.shape[1]):
    v = np.zeros(len(SO_BASIS)); v[idxJ] = np.real(cbJ[:, k]); cols.append(v)
so4_pairs = [p for (p, S) in so4_spin]
for k in range(3):
    v = np.zeros(len(SO_BASIS))
    for c, p in zip(bL[:, k], so4_pairs):
        v[pairs.index(p)] = c
    cols.append(v)
alg_L = np.array(cols).T
sc_L = self_conjugate(alg_L, idx_full, Vfam, rng, on64=False)
check('positive control: the 16 is NOT self-conjugate under SU(3) x SU(2)_L x U(1)_J (record embedding)', not sc_L)
cols_ps = [np.eye(len(SO_BASIS))[:, k] for k in range(len(SO_BASIS))]
sc_PS = self_conjugate(np.array(cols_ps).T, idx_full, Vfam, rng, on64=False)
check('positive control: the 16 is NOT self-conjugate under Pati-Salam', not sc_PS)

say('\n-- control C-c (record N3, FREE): lifts c omega W_B, invariant dimensions --')
Jspin = 0.5 * (G10[0] @ G10[1] + G10[2] @ G10[3] + G10[4] @ G10[5])
# exp((2 pi/3) J) with J^2 not a multiple of 1: use eigen-decomposition
wj, Vj = np.linalg.eig(Jspin)
Lw = Vj @ np.diag(np.exp((2 * np.pi / 3) * wj)) @ np.linalg.inv(Vj)
check('L = exp((2pi/3) J) has order 6', np.max(np.abs(np.linalg.matrix_power(Lw, 6) - I32)) < 1e-9 and
      np.max(np.abs(np.linalg.matrix_power(Lw, 3) - I32)) > 1e-3)
WB = -Lw
check('-L has order 3', np.max(np.abs(np.linalg.matrix_power(WB, 3) - I32)) < 1e-9)
RW = vec_action(WB, 0)
ev = np.linalg.eigvals(RW[:6, :6])
check('W_B has no eigenvalue 1 on R^6 (free on S^5)', np.min(np.abs(ev - 1)) > 0.5)
dims = []
for k in range(6):
    c = np.exp(1j * np.pi * (2 * k + 1) / 6)       # c^6 = -1
    U = c * OMEGA @ WB
    dims.append(null_space(U - I32).shape[1])
say('  invariant dimensions over the six c with c^6 = -1: %s (record quotient_report l.205-210: 4, 6, 6, 4, 6, 6)' % dims)
check('multiset {4,4,6,6,6,6} reproduced', sorted(dims) == [4, 4, 6, 6, 6, 6])

say('\n-- S1d: the non-free involution classes of O(6) x O(4) modulo z --')
say('  g = (diag(1^p, -1^(6-p)), diag(1^q, -1^(4-q))); z g has (p, q) -> (6-p, 4-q).')
say('  class A: det g6 = det g4 = +1;  B: det g6 det g4 = -1;  C: det g6 = det g4 = -1.')
say('  %-8s %-5s %-22s %-22s %-34s %-10s %s' % ('(p,q)', 'class', 'fixed locus of g', 'fixed locus of z g',
                                           'centraliser algebra', 'dim', 'contains su(3)_c / an su(2) factor'))
seen = set(); nclass = 0
for p in range(0, 7):
    for q in range(0, 5):
        if (p, q) in seen or (6 - p, 4 - q) in seen:
            continue
        seen.add((p, q))
        if (p, q) in ((6, 4), (0, 0)):
            continue                    # trivial on N
        f1 = 'S^%d x S^%d' % (p - 1, q - 1) if (p >= 1 and q >= 1) else 'none'
        f2 = 'S^%d x S^%d' % (5 - p, 3 - q) if (p <= 5 and q <= 3) else 'none'
        if f1 == 'none' and f2 == 'none':
            say('  %-8s %-5s %-22s %-22s %s' % ('(%d,%d)' % (p, q), '-', f1, f2, 'FREE on N (RP^5 x RP^3): not in the class'))
            continue
        d6_, d4_ = (-1) ** (6 - p), (-1) ** (4 - q)
        cl = 'A' if (d6_ == 1 and d4_ == 1) else ('C' if (d6_ == -1 and d4_ == -1) else 'B')
        g = np.diag([1.0] * p + [-1.0] * (6 - p) + [1.0] * q + [-1.0] * (4 - q))
        c6, i6 = centraliser([g], block=6); c4, i4 = centraliser([g], block=4)
        alg = 'so(%d)+so(%d) + so(%d)+so(%d)' % (p, 6 - p, q, 4 - q)
        has3 = c6.shape[1] in (9, 15)
        g4 = g[6:, 6:]
        hasL = all(np.max(np.abs(a @ g4 - g4 @ a)) < 1e-9 for a in su2L)
        hasR = all(np.max(np.abs(a @ g4 - g4 @ a)) < 1e-9 for a in su2R)
        nclass += 1
        say('  %-8s %-5s %-22s %-22s %-34s %-10s %s / %s' % ('(%d,%d)' % (p, q), cl, f1, f2, alg,
                                                      '%d+%d' % (c6.shape[1], c4.shape[1]),
                                                      'yes' if has3 else 'no', 'yes' if (hasL or hasR) else 'no'))
        if has3 and (hasL or hasR):
            FAIL.append('involution (%d,%d) keeps su(3) and an su(2) factor: contradicts K2' % (p, q))
say('  non-free involution classes: %d. None keeps both su(3)_c and an su(2) factor of so(4).' % nclass)
say('  (dim c6 in {9, 15} is the test for "contains su(3)": the centralisers of elements of O(6) are sums of')
say('   so(m+), so(m-) and u(k) with m+ + m- + 2 sum k = 6, and only u(3) (9) and so(6) (15) contain an su(3). [A])')

say('\n' + '=' * 110)
say('S1 SUMMARY: %s' % ('ALL CHECKS PASS' if not FAIL else 'FAILURES: %s' % FAIL))
say('=' * 110)
