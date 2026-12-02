# Q4 step 1: parameter counts by Jacobian rank at random points, and the seesaw algebra for V2.
# Run: py -3.11 q4_count.py > q4_count_output.txt
# PRE-REGISTERED (before the first run): rank on the 13 stage-1 observables = min(hand count, 13) for a (13), b2 (12),
# b (11), d (11), c (13), cb2 (10); r0: 10 on the 12 CP-even ones. On the extended set of 24 invariants (below) the rank
# equals the hand count in every case (a 16, c 13). Seesaw: V2 closes under D R^-1 D^T (zeros at (2,3), (3,3) kept) [H];
# with M_R free in V2 the light matrix is an ARBITRARY V2 matrix (map R -> m_nu bijective), so the tie to M_nuD is lost;
# with M_R in the ring, m_nu(1,3)/m_nu(2,2) = (c_D/a0_D)^2 is inherited from the Dirac matrix.
# Extended invariants (24): 12 singular values of M_u, M_d, M_e, M_nuD; for each of the pairs (u,d), (u,e), (u,nuD) three
# moduli and the Jarlskog invariant of W_u^dagger W_x. These are invariants of the tied model under a common left unitary
# and independent right unitaries; they are NOT all observable (only the first 13 are, at stage 1).
import numpy as np, sympy as sp
from q4_engine import CASES, start, target, spectra, ckm, obs13
rng = np.random.default_rng(4401); tg = target('2e16GeV')
def inv24(x, build):
    Ms = build(x); m, W = spectra(Ms); out = list(np.log(m.ravel()))
    for k in (1, 2, 3):
        V, J = ckm(W[0], W[k]); out += list(np.log(V)) + [J / np.prod(V)]
    return np.array(out)
def inv13(x, build):
    Mu, Md, Me, Mn = build(x); o = obs13(Mu, Md, Me); return np.append(np.log(o[:12]), o[12] / np.prod(o[9:12]))
def rank(f, x, tol=1e-7):
    n = len(x); f0 = f(x); Jm = np.zeros((len(f0), n))
    for i in range(n):
        h = 1e-6; e = np.zeros(n); e[i] = h; Jm[:, i] = (f(x + e) - f(x - e)) / (2 * h)
    sv = np.linalg.svd(Jm, compute_uv=False); return int((sv > tol * sv[0]).sum()), sv
print('Jacobian ranks at 60 random points per sub-case (30 informed hierarchical starts, 30 uniform in the box).')
print('rank13 = stage-1 observables (CP-even 12 for r0); rank24 = extended invariants. Histogram rank: count.')
for name, (build, bnd, cp_even, nh, lay) in CASES.items():
    h13, h24 = {}, {}; svs = None
    for t in range(60):
        x = start(name, tg, rng, 0 if t < 30 else 2)
        f13 = (lambda y: inv13(y, build)[:12]) if cp_even else (lambda y: inv13(y, build))
        try:
            r13, s13 = rank(f13, x); r24, s24 = rank(lambda y: inv24(y, build), x)
        except Exception: continue
        h13[r13] = h13.get(r13, 0) + 1; h24[r24] = h24.get(r24, 0) + 1
        if t == 31: svs = s24
    print(f'  {name:4s} raw {len(bnd):2d}  hand {nh:2d}   rank13 {dict(sorted(h13.items()))}   rank24 {dict(sorted(h24.items()))}')
    print(f'        singular values (extended set, one uniform point), relative: {np.array2string(svs / svs[0], precision=1, max_line_width=180)}')
print('\nRephasings checked by rank: redundant complex parametrisation of case a (A, B all complex, r, rho complex: 20 raw).')
def b_red(x):
    from q4_engine import Tm, four
    A = Tm(np.exp(x[0:4] + 1j * x[4:8])); B = Tm(np.exp(x[8:12] + 1j * x[12:16]))
    Mu, Md, Me, Mn = four(A, B, 1.0, np.exp(x[18] + 1j * x[19])); rr = np.exp(x[16] + 1j * x[17]); return Mu, rr * Md, rr * Me, Mn
h = {}
for t in range(30):
    x = np.concatenate([rng.uniform(-6, 3, 4), rng.uniform(0, 6.28, 4), rng.uniform(-6, 3, 4), rng.uniform(0, 6.28, 4), [rng.uniform(-5, 0), rng.uniform(0, 6.28), rng.uniform(-2, 2), rng.uniform(0, 6.28)]])
    r24, s = rank(lambda y: inv24(y, b_red), x); h[r24] = h.get(r24, 0) + 1
print('  rank24 of the 20-parameter redundant form:', dict(sorted(h.items())), ' (hand: 20 - 3 rephasings P A P - arg r = 16)')
# ---- seesaw algebra (symbolic)
d0, d1, d2, cd, R0, R1, R2, cR = sp.symbols('d0 d1 d2 c_D R0 R1 R2 c_R')
D = sp.Matrix([[d2, d1, cd], [d1, d0, 0], [cd, 0, 0]]); R = sp.Matrix([[R2, R1, cR], [R1, R0, 0], [cR, 0, 0]])
m = sp.simplify(D * R.inv() * D.T)
print('\nSeesaw with V2 Dirac and V2 Majorana matrices, m = D R^-1 D^T (symbolic):')
for (i, j) in ((1, 2), (2, 2), (0, 2), (1, 1), (0, 1), (0, 0)): print(f'  m[{i+1},{j+1}] = {sp.factor(m[i, j])}')
print('  zeros at (2,3) and (3,3) kept:', m[1, 2] == 0 and m[2, 2] == 0)
Jac = sp.Matrix([m[0, 2], m[1, 1], m[0, 1], m[0, 0]]).jacobian([cR, R0, R1, R2])
print('  det of d(m13, m22, m12, m11)/d(c_R, R0, R1, R2) =', sp.factor(Jac.det()), ' (non-zero: R -> m is locally bijective onto V2)')
print('  m13/m22 =', sp.factor(m[0, 2] / m[1, 1]), ';  with ring M_R (c_R = R0): ', sp.factor((m[0, 2] / m[1, 1]).subs(cR, R0)))
mr = sp.simplify(m.subs(cR, R0))
print('  ring M_R, ring D (c_D = d0): m13 - m22 =', sp.simplify((mr[0, 2] - mr[1, 1]).subs(cd, d0)), ' (the seesaw lemma of the note)')
print('  ring M_R, V2 D: a3/a0 of m_nu = m13/m22 - 1 =', sp.factor((mr[0, 2] / mr[1, 1] - 1)), '= (c_D/d0)^2 - 1')
