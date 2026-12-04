"""ref_check_D.py -- REFEREE check D for Test FPS: independent validation and spot values (no engine import).
Output: ref_check_D_output.txt (and ref_check_D.json) in this folder."""
import sys, math, json, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import ref_indep as R

OUT = open(HERE / 'ref_check_D_output.txt', 'w', encoding='utf-8', newline='\n')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + '\n')
    OUT.flush()


rng = np.random.default_rng(777)
t0 = time.time()
res = {}


def rsym():
    A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    return (A + A.T) / 2


def rc4():
    return rng.normal(size=4) + 1j * rng.normal(size=4)


# ------------------------------------------------------------------ 1. vertices vs the independent L evaluator
alpha = 0.83
one = np.ones(1, complex)
I1 = np.eye(1, dtype=complex)
errs = []
for _ in range(4):
    Tb, T, e = rsym(), rsym(), rc4()
    pb, p, k = rng.normal(size=4), rng.normal(size=4), rng.normal(size=4)
    brute = R.multilinear_cuberoot(lambda c: R.lagrangian([(c[0], Tb, pb, one)], [(c[1], T, p, one)],
                                                          [(c[2], e, k, I1)], alpha), 3)
    ana = R.V3(Tb, pb, T, p, e, k, alpha)
    errs.append(abs(brute - ana) / abs(brute))
say(f'1a cubic hbar-h-A vertex (hand-derived) vs independent L evaluator: max rel err {max(errs):.2e}')
res['V3_err'] = max(errs)
errs = []
for _ in range(4):
    Tb, T, e1, e2 = rsym(), rsym(), rc4(), rc4()
    pb, p, k1, k2 = (rng.normal(size=4) for _ in range(4))
    u, v = rng.normal(size=2) + 1j * rng.normal(size=2), rng.normal(size=2) + 1j * rng.normal(size=2)
    M1, M2 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)), rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    brute = R.multilinear_cuberoot(lambda c: R.lagrangian([(c[0], Tb, pb, u)], [(c[1], T, p, v)],
                                                          [(c[2], e1, k1, M1), (c[3], e2, k2, M2)], alpha), 4)
    ana = (u @ M1 @ M2 @ v) * R.Q4(Tb, T, e1, e2, alpha) + (u @ M2 @ M1 @ v) * R.Q4(Tb, T, e2, e1, alpha)
    errs.append(abs(brute - ana) / abs(brute))
say(f'1b slot-ordered quartic (with the non-abelian dipole) vs L evaluator: max rel err {max(errs):.2e}')
res['Q4_err'] = max(errs)
legs = [(rc4(), rng.normal(size=4)) for _ in range(3)]
brute = R.multilinear_cuberoot(lambda c: R.lagrangian([], [], [(c[i], legs[i][0], legs[i][1], R.T_SU2[i])
                                                               for i in range(3)], alpha, with_ym=True, nc=2), 3)
ana = R.EPS3[0, 1, 2] * R.YM3(legs[0][0], legs[0][1], legs[1][0], legs[1][1], legs[2][0], legs[2][1])
say(f'1c Yang-Mills cubic (hand-derived, f = eps) vs L evaluator: rel err {abs(brute - ana) / abs(brute):.2e}')
res['YM3_err'] = float(abs(brute - ana) / abs(brute))

# ------------------------------------------------------------------ 2. propagator: Pi/(q^2-1) inverts the FP form
B = []
for a in range(4):
    for b in range(a, 4):
        T = np.zeros((4, 4), complex)
        if a == b:
            T[a, a] = 1
        else:
            T[a, b] = T[b, a] = 1 / math.sqrt(2)
        B.append(T)
B = np.array(B)
perr = []
for _ in range(3):
    q = rng.normal(size=4) * 1.3
    K = np.array([[R.multilinear_cuberoot(lambda c: R.lagrangian([(c[0], B[I], -q, one)], [(c[1], B[J], q, one)],
                                                                   [], 0.0), 2) for J in range(10)]
                  for I in range(10)])
    Kinv = np.linalg.inv(K)                     # <c_J cbar_I> = i Kinv[J, I]  with K[I, J] = coef of cbar_I c_J
    prop = np.einsum('Jab,JI,Irs->abrs', B, Kinv.T, B)
    Pi = R.Pi_up(q) / (R.dot(q, q) - 1.)
    perr.append(np.abs(prop - Pi).max() / np.abs(Pi).max())
say(f'2 propagator from my L evaluator vs explicit Pi^(ab,rs)/(q^2 - m^2), off shell: max rel err {max(perr):.2e}')
res['prop_err'] = max(perr)

# ------------------------------------------------------------------ 3. polarisations
pm = 1.7
E = math.sqrt(pm * pm + 1)
Rot = R.Ry(0.7) @ np.array([[1, 0, 0, 0], [0, math.cos(0.4), -math.sin(0.4), 0], [0, math.sin(0.4), math.cos(0.4), 0],
                            [0, 0, 0, 1]])
p = Rot @ np.array([E, 0, 0, pm])
eps = R.pol_spin2(Rot, pm, E)
transv = max(np.abs(R.uT(p, eps[i])).max() for i in range(5))
trl = max(abs(R.tr(eps[i])) for i in range(5))
G = np.array([[R.ddot(np.conj(eps[i]), eps[j]) for j in range(5)] for i in range(5)])
compl = np.einsum('lab,lcd->abcd', eps, np.conj(eps))
cerr = np.abs(compl - R.Pi_up(p)).max()
say(f'3 spin-2 polarisations (sympy CG): transverse {transv:.1e}, traceless {trl:.1e}, '
    f'|eps*.eps - 1| {np.abs(G - np.eye(5)).max():.1e}, completeness vs Pi {cerr:.1e}')
res['pol'] = [float(transv), float(trl), float(np.abs(G - np.eye(5)).max()), float(cerr)]

# ------------------------------------------------------------------ 4. d-function orthogonality
worst = 0.
for lam in range(-4, 5):
    for mu in (-2, 0, 2):
        Js = [J for J in range(13) if J >= max(abs(lam), abs(mu))]
        for J in Js:
            for Jp in Js:
                v = np.sum(R.WT * R.dfun(J, lam, mu) * R.dfun(Jp, lam, mu))
                worst = max(worst, abs(v - (2 / (2 * J + 1) if J == Jp else 0)))
say(f'4 my Wigner d (explicit sum): orthogonality worst error {worst:.1e}')
res['dorth'] = worst

# ------------------------------------------------------------------ 5. Ward identities of my amplitudes
th5 = np.array([0.4, 1.3, 2.2])
wmax = 0.
for rs in (3., 10., 30.):
    for al in (0., 1.0, 1.42, -0.7):
        P, _ = R.annihilation(rs, th5, al)
        Pw, _ = R.annihilation(rs, th5, al, ward='k1')
        u1 = np.abs(Pw['A1'] + Pw['A2']).max() / np.abs(P['A1'] + P['A2']).max()
        Mc = R.colour_matrix_su2(P['A1'], P['A2'], P['S'])
        Mw = R.colour_matrix_su2(Pw['A1'], Pw['A2'], Pw['S'])
        su2 = np.abs(Mw).max() / np.abs(Mc).max()
        wmax = max(wmax, u1, su2)
say(f'5 Ward identities of my amplitudes (U(1) sum and the full SU(2) colour matrix, e1 -> k1): worst {wmax:.1e}')
res['ward'] = wmax
# current conservation of my hbar-h-V current
P12 = None

say(f'   ({time.time() - t0:.0f} s)')

# ------------------------------------------------------------------ 6. spot values of F (U(1), SU(2)) and hh(s)
spots = []
for rs in (3.0, 4.0, 5.0, 10.0):
    for al in (0.0, 1.0, 1.42):
        fu, argu = R.F_u1(rs, al)
        fs, args = R.F_su2(rs, al)
        fh = R.F_hh(rs, al)
        spots.append({'rs': rs, 'alpha': al, 'F_U1': fu, 'arg_U1': [int(x) for x in argu], 'F_SU2': fs,
                      'arg_SU2': [int(x) for x in args], 'F_hh_TR1': fh})
        say(f'6 sqrt s/m = {rs:5.1f} alpha = {al:4.2f}: F_U(1) = {fu:.6e} (J,l1,l2,s1,s2 idx {argu}); '
            f'F_SU(2) = {fs:.6e} ({args}); F_hh(TR=1) = {fh:.6e}')
res['spots'] = spots
say(f'   ({time.time() - t0:.0f} s)')

# ------------------------------------------------------------------ 7. growth exponents (my code)
def expo(f, a, b):
    return math.log(f(b) / f(a)) / math.log(b / a)


for al in (0.0, 1.0, 1.42):
    ng = expo(lambda x: R.F_u1(x, al)[0], 100., 1000.)
    nh = expo(lambda x: R.F_hh(x, al), 100., 1000.)
    say(f'7 growth exponents over sqrt s in [100, 1000] at alpha = {al}: gamma-gamma {ng:.3f}, hh(s) {nh:.3f}')
    res[f'expo_{al}'] = (ng, nh)
# locate the alpha where the hh(s) E^8 term cancels: fit the coefficient of E^8 at large E
xs = np.array([300., 1000.])
def hh_e8(al):
    f = [R.F_hh(x, al) for x in xs]
    return f
al_grid = np.round(np.arange(0.90, 1.101, 0.01), 3)
best = min(al_grid, key=lambda a: expo(lambda x: R.F_hh(x, a), 100., 1000.))
say(f'7 hh(s): the alpha in [0.90, 1.10] (step 0.01) with the smallest growth exponent: {best:+.2f}, exponent '
    f'{expo(lambda x: R.F_hh(x, best), 100., 1000.):.3f}')
res['alpha_PR_ref'] = float(best)
say(f'   ({time.time() - t0:.0f} s)')

# ------------------------------------------------------------------ 8. unitarity scales (my code)
eu = {}
for name, Ff, g, al in (('U1 g=1 alpha=0', lambda x: R.F_u1(x, 0.0)[0], 1.0, 0.0),
                        ('U1 g=1 alpha=1.420', lambda x: R.F_u1(x, 1.420)[0], 1.0, 1.420),
                        ('U1 g=0.3 alpha=1.192', lambda x: R.F_u1(x, 1.192)[0], 0.3, 1.192),
                        ('SU2 g=0.539608 alpha=1.247902', lambda x: R.F_su2(x, 1.2479024325749306)[0],
                         0.539608364813417, 1.2479024325749306),
                        ('hh U1 g=1 alpha=1.420', lambda x: R.F_hh(x, 1.420), 1.0, 1.420)):
    v = R.unitarity_scale(Ff, g, lo=2.0001, hi=30., ngrid=60)
    eu[name] = v
    say(f'8 E_U [{name}] = {v:.5f} m   ({time.time() - t0:.0f} s)')
res['EU'] = eu

# ------------------------------------------------------------------ 9. couplings
cpl = {}
for mu in (1e3, 1e13, 4.52e13, 1e17):
    c = R.couplings_indep(mu)
    cpl[mu] = c
    say(f'9 couplings at mu = {mu:.3e} GeV: ' + ', '.join(f'{k} = {v:.4f}' for k, v in c.items()))
res['couplings'] = {str(k): v for k, v in cpl.items()}
say(f'9 Lambda3/m at 1e17 GeV: {(2.435e18 / 1e17) ** (1 / 3):.4f}; Lambda5/m at 1e13, 1e15, 1e17: '
    f'{(2.435e18 / 1e13) ** 0.2:.3f}, {(2.435e18 / 1e15) ** 0.2:.3f}, {(2.435e18 / 1e17) ** 0.2:.3f}')

say(f'done ({time.time() - t0:.0f} s)')
(HERE / 'ref_check_D.json').write_text(json.dumps(res, indent=1, default=float), encoding='utf-8')
OUT.close()
