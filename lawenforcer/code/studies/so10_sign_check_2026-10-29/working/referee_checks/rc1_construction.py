"""rc1_construction.py -- referee check 1: the independent construction (ref_core) and its sanity controls.
Output: rc1_construction_output.txt. Nothing from the authors' scripts is imported."""
import sys, pathlib, itertools
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_core as R

out = open(HERE / 'rc1_construction_output.txt', 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    out.write(s + '\n')


RES = []


def check(name, ok, detail=''):
    RES.append(bool(ok))
    say(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f'  ({detail})' if detail else ''))


rng = np.random.default_rng(777)
# --- Lambda^5 and so(10)
v = (rng.integers(-3, 4, size=R.D).astype(np.int64), rng.integers(-3, 4, size=R.D).astype(np.int64))
sv = R.cstar(R.cstar(v))
check('star^2 = -1 on Lambda^5', np.array_equal(sv[0], -v[0]) and np.array_equal(sv[1], -v[1]))
check('every generator commutes with star', all(np.array_equal(R.act(g, R.star(v[0])), R.star(R.act(g, v[0])))
                                                 for g in range(45)))
cas = sum(R.act(g, R.act(g, v[0])) for g in range(45))
check('Casimir sum_g L_g^2 = -25 on Lambda^5 (the 126 and 126bar both have C2 = 25)', np.array_equal(cas, -25 * v[0]))
# commutation relations [L_ab, L_bc] = +-L_ac (structure check on a vector)
ok = True
for (a, b, c) in [(0, 1, 2), (3, 5, 9), (2, 6, 8)]:
    gab, gbc, gac = R.GENS.index((min(a, b), max(a, b))), R.GENS.index((min(b, c), max(b, c))), R.GENS.index((a, c))
    com = R.act(gab, R.act(gbc, v[0])) - R.act(gbc, R.act(gab, v[0]))
    ok &= np.array_equal(com, R.act(gac, v[0])) or np.array_equal(com, -R.act(gac, v[0]))
check('so(10) brackets close ([L_ab, L_bc] = +-L_ac)', ok)
say(f'   D5 lies in the star eigenspace with eigenvalue i^{R.LAMK} (the "126" here); 4d duality of D5 on 6789 = {R.DSIGN:+d}')
check('D5 in the 126', R.in126(R.D5))
# --- PS blocks: ranks of the combinatorial projectors on random 126 elements
pts = [R.rand126(rng) for _ in range(140)]
rk = {}
for nm, f in (('S', R.PS2), ('Delta', R.PD2), ('L', R.PL2), ('15', R.P15x2)):
    M = np.array([f(z)[0] + 1j * f(z)[1] for z in pts])
    rk[nm] = np.linalg.matrix_rank(M)
tot = all(np.array_equal(sum(f(z)[0] for f in (R.PS2, R.PD2, R.PL2, R.P15x2)), 2 * z[0]) for z in pts[:5])
check('PS blocks of the 126: (6,1,1) 6, Delta 30, L 30, (15,2,2) 60, summing to the identity', rk == {
    'S': 6, 'Delta': 30, 'L': 30, '15': 60} and tot, str(rk))
check('each block projector preserves the 126', all(R.in126(f(z)) for f in (R.PS2, R.PD2, R.PL2, R.P15x2)
                                                    for z in pts[:5]))
# SU(2) triplet test: D5 is annihilated by the anti-self-dual so(4) generators? use Casimirs of so(4) halves
def su2_casimir(z, sgn):
    """sum over the three 't Hooft generators (L67 + sgn L89 etc.) squared (my generator convention)."""
    pairs = [((6, 7), (8, 9)), ((6, 8), (7, 9)), ((6, 9), (7, 8))]
    tot = np.zeros_like(z[0])
    for (p, q), s2 in zip(pairs, (sgn, -sgn, sgn)):
        gp, gq = R.GENS.index(p), R.GENS.index(q)
        def T(x):
            return R.act(gp, x) + s2 * R.act(gq, x)
        tot = tot + T(T(z[0]))
    return tot
c_plus, c_minus = su2_casimir(R.D5, 1), su2_casimir(R.D5, -1)
say('   D5 under the two su(2) halves of so(4) (4 x Casimir; -8 = triplet, 0 = singlet):',
    'plus', 'triplet' if np.array_equal(c_plus, -8 * R.D5[0]) else ('singlet' if not np.any(c_plus) else 'mixed'),
    '| minus', 'triplet' if np.array_equal(c_minus, -8 * R.D5[0]) else ('singlet' if not np.any(c_minus) else 'mixed'))
# --- Clifford algebra
okc = all(np.allclose(R.GAM[a] @ R.GAM[b] + R.GAM[b] @ R.GAM[a], 2 * (a == b) * np.eye(32)) for a in range(10)
          for b in range(10))
check('Cl(10) on the Fock space: {G_a, G_b} = 2 delta_ab', okc)
Cs = {}
for eps in (1, -1):
    C, nz = R.solve_C(eps)
    okeq = all(np.allclose(C @ R.GAM[a], eps * R.GAM[a].T @ C) for a in range(10))
    Cs[eps] = C
    say(f'   C with C G_a = {eps:+d} G_a^T C: nullspace dim {nz}; relation holds {okeq}; C^T = {"+" if np.allclose(C.T, C) else "-" if np.allclose(C.T, -C) else "?"}C')
# which Weyl half: the one whose square contains D5
SUB5 = [R.MEM[k] for k in range(R.D)]
d5c = R.D5[0] + 1j * R.D5[1]


def Bmap(C, psi, chi):
    out = np.zeros(R.D, dtype=complex)
    for k, I in enumerate(SUB5):
        out[k] = psi @ (C @ R.gprod(I)) @ chi
    return out


vac = np.zeros(32, complex); vac[0] = 1
full = np.zeros(32, complex); full[31] = 1
choice = None
for eps, C in Cs.items():
    for nm, w in (('vacuum |00000>', vac), ('filled |11111>', full)):
        b = Bmap(C, w, w)
        if np.abs(b).max() < 1e-12:
            continue
        k0 = np.argmax(np.abs(d5c))
        ratio = b[k0] / d5c[k0]
        prop = np.allclose(b, ratio * d5c)
        say(f'   eps {eps:+d}, w = {nm}: B(w, w) proportional to D5: {prop} (factor {np.round(ratio, 6)})')
        if prop and choice is None:
            choice = (eps, nm, w)
check('a pure spinor w1 with B(w1, w1) proportional to D5 exists in this construction', choice is not None,
      f'{choice[:2] if choice else None}')
