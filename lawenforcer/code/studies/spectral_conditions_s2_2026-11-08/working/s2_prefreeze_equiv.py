"""s2_prefreeze_equiv.py -- Test S2, pre-freeze machinery test (no decisive quantity): the faster commutant_basis
(einsum assembly, Laplacian fast path) against commutant_basis_ref (the version the controls run 1 used), on inputs
that are not record orbits: random kinematic operators, f = 0 Dirac blocks, and random symmetric (non-orbit) Majorana
blocks with their own equalizers; one and three families. Compares dim Cl', the structure dims and the times.
Usage: python s2_prefreeze_equiv.py > s2_prefreeze_equiv_run1_output.txt   (from working/)
"""
import sys
import time
import hashlib
import pathlib

sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s2_lib as L


def say(*a):
    print(*a, flush=True)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def cg(rng, shape=None):
    if shape is None:
        return complex(rng.normal(), rng.normal())
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


T0 = time.time()
say('s2_prefreeze_equiv.py started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
say('source_sha256 s2_prefreeze_equiv.py =', sha(__file__))
say('source_sha256 s2_lib.py             =', sha(HERE / 's2_lib.py'))
rng = np.random.default_rng(2468)
A_SM = L.equalizer(L.maj_L(L.orbit_reps()['D5']))
cases = []
# one family: random kinematic operators on A_PS and A_SM
for t in range(4):
    Y = cg(rng, (32, 32))
    D = Y + Y.conj().T
    D = (D + L.Jc(D)) / 2
    D = (D - L.gF @ D @ L.gF) / 2
    cases.append(('random kinematic, A_PS', D, L.piA_PS, L.N1))
    cases.append(('random kinematic, A_SM', D, A_SM, L.N1))
# one family: f = 0 Dirac blocks
for t in range(3):
    yuk = L.ps_yukawas(cg(rng), cg(rng), cg(rng), cg(rng))
    D = L.D_F(None, 0.0, yuk, 'E')
    cases.append(('f = 0, A_PS', D, L.piA_PS, L.N1))
    cases.append(('f = 0, A_SM', D, A_SM, L.N1))
# one family: random symmetric (non-orbit) Majorana blocks with their own equalizers (small algebras, big Cl')
for t in range(3):
    X = rng.normal(size=(8, 8))
    H = X + X.T
    H[:, :] = 0.0
    H[0, 0], H[2, 2], H[1, 3], H[3, 1] = 1.0, 0.6, 0.3, 0.3          # a sparse non-orbit block
    H = H + 0.05 * t * (X + X.T)
    Aeq = L.equalizer(L.maj_L(H / np.linalg.norm(H)))
    D = L.D_F(H, 0.7, L.ps_yukawas(cg(rng), cg(rng), cg(rng), cg(rng)), 'E')
    cases.append(('random block %d, its equalizer (dim %d)' % (t, len(Aeq)), D, Aeq, L.N1))
# three families: f = 0 on A_SM (x) 1_3 and A_PS (x) 1_3; one random block with its equalizer
for t in range(2):
    Ys = tuple(cg(rng, (3, 3)) for _ in range(4))
    D3 = L.D_F3(None, 0.0, None, Ys, 'E')
    cases.append(('3 fam, f = 0, A_SM', D3, L.lift3(A_SM), L.N3))
    cases.append(('3 fam, f = 0, A_PS', D3, L.lift3(L.piA_PS), L.N3))
X = rng.normal(size=(8, 8))
H = np.zeros((8, 8))
H[0, 0], H[2, 2], H[1, 3], H[3, 1] = 1.0, 0.6, 0.3, 0.3
Aeq3 = L.lift3(L.equalizer(L.maj_L(H / np.linalg.norm(H))))
D3 = L.D_F3(H, 0.7, np.diag([0.01, 0.1, 1.0]).astype(complex), tuple(cg(rng, (3, 3)) for _ in range(4)), 'E')
cases.append(('3 fam, random block, its equalizer', D3, Aeq3, L.N3))

ok = True
for (lab, D, Ab, n) in cases:
    S, _ = L.generators(D, Ab)
    t1 = time.time()
    B1, i1 = L.commutant_basis(S, n, np.random.default_rng(11))
    s1 = L.structure(B1, n, np.random.default_rng(12))
    t1 = time.time() - t1
    t2 = time.time()
    B2, i2 = L.commutant_basis_ref(S, n, np.random.default_rng(11))
    s2 = L.structure(B2, n, np.random.default_rng(12))
    t2 = time.time() - t2
    same = (len(B1) == len(B2) and s1[:2] == s2[:2] and s1[3] and s2[3])
    ok = ok and same
    say('  %-42s n %2d: new (dim Cl\' %4d, dim Cl %4d, ok %s, %.1f s) ref (%4d, %4d, ok %s, %.1f s) -> %s'
        % (lab, n, s1[0], s1[1], s1[3], t1, s2[0], s2[1], s2[3], t2, 'SAME' if same else 'DIFFERENT'))
say('\nSUMMARY equivalence: %s ; time %.0f s ; finished (UTC) %s' % ('PASS' if ok else 'FAIL', time.time() - T0,
                                                                  time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())))
