"""s2_controls.py -- Test S2, pre-freeze controls and machinery tests (8 Nov 2026). No decisive quantity:
no Majorana orbit is combined with the Hodge or second-order test here (f = 0 everywhere a condition is evaluated,
or a random non-orbit operator).

K1  Dabrowski-Sitarz control on A_SM, f = 0, T3A's 121-point grid: holds at 77 of 121, by the rule "all four Yukawas
    nonzero and not both quark-lepton pairs degenerate" (T3A's corrected rule = DDS arXiv:1703.05279 Remark 17);
    both Hodge implementations (T3A's double commutant, and the structure method) agree point by point.
K2a T3A's A_PS result at f = 0: holds at 1 of 121 (r_u = r_d = 0, dims 32/32).
K3  first-order equalizers: 24 (nu_R line = D5), 13 (the record's Schmidt-rank-two line = E), 40 (Dirac block alone:
    fst_check3's D_dir, and the T3A Dirac block at r = 0).
K4  analytic point: A_PS, f = 0, r_u = r_d = 0: Cl = (1_c (x) M4_w on particles) + (M4_c (x) 1_w on antiparticles),
    dim Cl = dim Cl' = 32, Hodge holds; the second-order identity (b) holds.
K6  orbit identity: stabiliser dimensions in su(4)+su(2)_L+su(2)_R against the record (heterotic gate NOTE sec. 3.1
    table + 3 for su(2)_L; GL-S is_D5_S: 12 for D5; LK 6 + 3).
K7  implementation cross-check on random kinematic operators (not orbit-based) on A_PS and A_SM.
K8  three families, f = 0 (DS arXiv:1806.07282 sec. 4.2): A_SM (x) 1_3 with generic complex 3x3 Yukawas -> Hodge
    holds; with diagonal (unmixed) lepton Yukawas -> fails. Timing of the n = 96 machinery.
K9  the carrier construction: dims of the eight assignments on Pi_F and Pi_C (Test MC C2: 40, 40, 165 x 4, 257 x 2);
    Pi_C's 40 equals span(A_PS).

Usage: python s2_controls.py > s2_controls_run1_output.txt   (from working/; OMP/OPENBLAS/MKL threads = 2)
"""
import sys
import time
import hashlib
import pathlib

sys.dont_write_bytecode = True
import numpy as np
import scipy

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s2_lib as L


def say(*a):
    print(*a, flush=True)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


T0 = time.time()
say('s2_controls.py  started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
say('python', sys.version.split()[0], 'numpy', np.__version__, 'scipy', scipy.__version__)
say('source_sha256 s2_controls.py =', sha(__file__))
say('source_sha256 s2_lib.py      =', sha(HERE / 's2_lib.py'))
say('record fst_check.py sha256   =', sha(L.REC_SCRIPTS / 'fst_check.py'))
rng = np.random.default_rng(20261108)
RES = {}

GRID = [-1.0, -0.5, -0.3, -0.0584, 0.0, 0.2, 1 / 3, 0.6, 1.0, 1.2835, 2.0]


def yuk_T3A(ru, rd, yu=1.0, yd=0.37):
    return (yu * (1 + ru), yu * (1 - 3 * ru), yd * (1 + rd), yd * (1 - 3 * rd))


# ---------------------------------------------------------------------------------------------------- K3 equalizers
say('\n==== K3 first-order equalizers ====')
R = L.orbit_reps()
DM_D5 = L.maj_L(R['D5'])
DM_E = L.maj_L(R['E'])
A_SM = L.equalizer(DM_D5)
A_E = L.equalizer(DM_E)
y_rec = np.random.default_rng(1).normal(size=4)                # fst_check3 l.11-17: rng(1), y = rng.normal(size=4)
D_dir = sum(1j * y_rec[b] * np.kron(L.I8, L.g4[b]) for b in range(4))
eq_dir = L.equalizer(D_dir)
eq_dir2 = L.equalizer(L.D_F(None, 0.0, yuk_T3A(0.0, 0.0), 'L'))
k3 = (len(A_SM), len(A_E), len(eq_dir), len(eq_dir2))
RES['K3'] = k3 == (24, 13, 40, 40)
say('equalizer dims: nu_R line (D5) %d (24); Schmidt-rank-two line (E) %d (13); fst_check3 D_dir %d (40); T3A Dirac '
    'block at r = 0 %d (40) -> %s' % (k3 + ('PASS' if RES['K3'] else 'FAIL',)))
# the equalizer of the Majorana block equals its commutant in A_PS (argued in PROTOCOL sec. 2.4); check on D5 and E
c_D5 = L.commutant_in(DM_D5, L.piA_PS)
c_E = L.commutant_in(DM_E, L.piA_PS)
say('commutant of D_M in A_PS: D5 %d, E %d (equal to the equalizers: %s)' % (len(c_D5), len(c_E),
                                                                        (len(c_D5), len(c_E)) == (24, 13)))

# ---------------------------------------------------------------------------------------------------- K1 DS control
say('\n==== K1 DS control: A_SM, f = 0, T3A grid (121 points), both implementations ====')
t1 = time.time()
n_ok, n_agree, n_rule = 0, 0, 0
tab = []
for ru in GRID:
    row = ''
    for rd in GRID:
        D = L.D_F(None, 0.0, yuk_T3A(ru, rd), 'E')
        h = L.hodge(D, A_SM, L.Jc, L.N1, rng)
        ok3, dS, dC = L.hodge_T3A(D, A_SM)
        agree = (h['holds'] == ok3) and (h['dim_Clp'] == dS) and (h['dim_Cl'] == dC)
        n_agree += agree
        n_ok += h['holds']
        zero = any(abs(x) < 1e-12 for x in yuk_T3A(ru, rd))
        both_deg = (ru in (0.0, 1.0)) and (rd in (0.0, 1.0))
        rule = (not zero) and (not both_deg)
        n_rule += (rule == h['holds'])
        row += '+' if h['holds'] else '.'
    tab.append('%+7.4f %s' % (ru, row))
for t in tab:
    say('   ' + t)
RES['K1'] = (n_ok == 77 and n_agree == 121 and n_rule == 121)
say('holds at %d of 121 (77); implementations agree at %d of 121 (dims and verdict); corrected DS rule matches at %d '
    'of 121 -> %s  (%.0f s)' % (n_ok, n_agree, n_rule, 'PASS' if RES['K1'] else 'FAIL', time.time() - t1))

# ---------------------------------------------------------------------------------------------------- K2a / K4
say('\n==== K2a T3A A_PS at f = 0 (121 points) and K4 the analytic point ====')
t1 = time.time()
held = []
for ru in GRID:
    for rd in GRID:
        D = L.D_F(None, 0.0, yuk_T3A(ru, rd), 'E')
        h = L.hodge(D, L.piA_PS, L.Jc, L.N1, rng)
        if h['holds']:
            held.append((ru, rd, h['dim_Clp'], h['dim_Cl']))
RES['K2a'] = (len(held) == 1 and held[0][:2] == (0.0, 0.0) and held[0][2:] == (32, 32))
say('A_PS, f = 0: holds at %d of 121: %s -> %s (%.0f s)' % (len(held), held, 'PASS' if RES['K2a'] else 'FAIL',
                                                              time.time() - t1))
D = L.D_F(None, 0.0, yuk_T3A(0.0, 0.0), 'E')
h = L.hodge(D, L.piA_PS, L.Jc, L.N1, rng)
ok3, dS, dC = L.hodge_T3A(D, L.piA_PS)
o = L.cond_orders(D, L.piA_PS, L.Jc)
# the hand computation: Cl = (1_c (x) M4_w)_particles + (M4_c (x) 1_w)_antiparticles
Cl_hand = [L.P4 @ np.kron(L.I8, X) @ L.P4 for X in [np.eye(4)[:, [i]] @ np.eye(4)[[j], :] for i in range(4)
                                                      for j in range(4)]]
Cl_hand += [L.P4b @ np.kron(Y, L.I4) @ L.P4b for Y in [np.eye(8)[:, [i]] @ np.eye(8)[[j], :] for i in range(8)
                                                         for j in range(8)]]
Sgen, _ = L.generators(D, L.piA_PS)
Cp_basis, _ = L.commutant_basis(Sgen, L.N1, rng)
# Cl is the commutant of Cl'; check that every element of the hand algebra commutes with Cl', and dims
hand_comm = max(L.fro(a @ b - b @ a) for a in Cl_hand for b in Cp_basis)
hand_dim = np.linalg.matrix_rank(np.array([x.ravel() for x in Cl_hand]), tol=1e-8)
RES['K4'] = (h['holds'] and ok3 and h['dim_Clp'] == 32 and h['dim_Cl'] == 32 and dS == 32 and dC == 32 and o['okb']
             and hand_comm < 1e-9 and hand_dim == 32)
say('K4: structure method holds %s (Cl\' %d, Cl %d); T3A method holds %s (%d, %d); second-order identity residual %.1e '
    '(rank %d); hand algebra (complex dim %d) commutes with the computed Cl\' (max %.1e) -> %s'
    % (h['holds'], h['dim_Clp'], h['dim_Cl'], ok3, dS, dC, o['r2'], o['rank2'], hand_dim, hand_comm,
       'PASS' if RES['K4'] else 'FAIL'))

# ---------------------------------------------------------------------------------------------------- K6 stabilisers
say('\n==== K6 orbit identity: stabiliser dims in su(4)+su(2)_L+su(2)_R (21) ====')
REC_STAB = {'D5': 12, 'CB': 12, 'KB': 9, 'S8': 10, 'T(01)': 8, 'T(23)': 8, 'LK': 9}
ok6 = True
for k, H in R.items():
    st = L.stabiliser_dim(L.maj_L(H / np.linalg.norm(H)))
    ten, six = L.sym_parts(H)
    tk, rk = L.schmidt(H)
    rec = REC_STAB.get(k)
    if rec is not None:
        ok6 = ok6 and (st == rec)
    say('  %-11s stab %2d (record %s); Takagi rank %d, values %s; |(6,1,1)|^2/|H|^2 = %.4f'
        % (k, st, rec if rec is not None else '-', rk, np.round(tk[:rk] / tk[0], 4), np.linalg.norm(six) ** 2 /
           np.linalg.norm(H) ** 2))
RES['K6'] = ok6
say('K6 -> %s' % ('PASS' if ok6 else 'FAIL'))

# ---------------------------------------------------------------------------------------------------- K7 cross-check
say('\n==== K7 implementation cross-check on random kinematic operators (not orbit-based) ====')
n7, a7 = 0, 0
for trial in range(12):
    Y = rng.normal(size=(32, 32)) + 1j * rng.normal(size=(32, 32))
    D = Y + Y.conj().T
    D = (D + L.Jc(D)) / 2
    D = (D - L.gF @ D @ L.gF) / 2                              # odd, Hermitian, J-real
    if trial % 3 == 1:                                         # sparser: keep only the particle-particle blocks
        D = L.P4 @ D @ L.P4 + L.P4b @ D @ L.P4b
    if trial % 3 == 2:
        D = L.P4 @ D @ L.P4 + L.Jc(L.P4 @ D @ L.P4)
        D = (D + D.conj().T) / 2
    for Ab, nm in ((L.piA_PS, 'A_PS'), (A_SM, 'A_SM')):
        h = L.hodge(D, Ab, L.Jc, L.N1, rng)
        ok3, dS, dC = L.hodge_T3A(D, Ab)
        agree = (h['holds'] == ok3 and h['dim_Clp'] == dS and h['dim_Cl'] == dC)
        n7 += 1
        a7 += agree
        say('  trial %2d %s: structure (%d, %d, %s) T3A (%d, %d, %s) struct_ok %s -> %s'
            % (trial, nm, h['dim_Clp'], h['dim_Cl'], h['holds'], dS, dC, ok3, h['struct_ok'], agree))
RES['K7'] = (a7 == n7)
say('K7: %d of %d agree -> %s' % (a7, n7, 'PASS' if RES['K7'] else 'FAIL'))

# ---------------------------------------------------------------------------------------------------- K8 three families
say('\n==== K8 three families, f = 0 (DS 1806.07282): generic 3x3 Yukawas on A_SM (x) 1_3 ====')
A_SM3 = L.lift3(A_SM)


def cgauss(shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


ok8 = True
for trial in range(3):
    Ys = tuple(cgauss((3, 3)) for _ in range(4))
    t1 = time.time()
    D3 = L.D_F3(None, 0.0, None, Ys, 'E')
    h = L.hodge(D3, A_SM3, L.Jc3, L.N3, rng)
    say('  generic trial %d: Cl\' %d, Cl %d, holds %s, struct_ok %s, U %d (%.1f s)'
        % (trial, h['dim_Clp'], h['dim_Cl'], h['holds'], h['struct_ok'], h['U'], time.time() - t1))
    ok8 = ok8 and h['holds'] and h['struct_ok']
# DS negative control: lepton Yukawas diagonal (no lepton mixing): Y_nu Y_nu^* and Y_e Y_e^* commute -> not M_{4g}
Ynu = np.diag(cgauss(3))
Ye = np.diag(cgauss(3))
Ys = (cgauss((3, 3)), Ynu, cgauss((3, 3)), Ye)
t1 = time.time()
h = L.hodge(L.D_F3(None, 0.0, None, Ys, 'E'), A_SM3, L.Jc3, L.N3, rng)
say('  unmixed leptons: Cl\' %d, Cl %d, holds %s (expect False) (%.1f s)' % (h['dim_Clp'], h['dim_Cl'], h['holds'],
                                                                           time.time() - t1))
ok8 = ok8 and (not h['holds'])
RES['K8'] = ok8
say('K8 -> %s' % ('PASS' if ok8 else 'FAIL'))
# timing of the second-order test at n = 96 on A_PS (x) 1_3 (f = 0)
t1 = time.time()
o = L.cond_orders(L.D_F3(None, 0.0, None, Ys, 'E'), L.lift3(L.piA_PS), L.Jc3)
say('  timing: cond_orders on A_PS (x) 1_3 at n = 96: %.1f s (r1 %.2e, r2 %.2e)' % (time.time() - t1, o['r1'], o['r2']))

# ---------------------------------------------------------------------------------------------------- K9 carriers
say('\n==== K9 carriers (Test MC C2): dims of the eight assignments on Pi_F and Pi_C ====')
import itertools
ok9 = True
CARR = {}
for sp in ('Pi_F', 'Pi_C'):
    dims = []
    for e in itertools.product('PA', repeat=3):
        eps = dict(zip('clr', e))
        B = L.carrier_algebra(sp, eps)
        dims.append(len(B))
        if len(B) == 40:
            CARR[(sp, ''.join(e))] = B
    say('  %s: %s' % (sp, sorted(dims)))
    ok9 = ok9 and sorted(dims) == [40, 40, 165, 165, 165, 165, 257, 257]
# Pi_C's 40s: one equals span(A_PS)
QPS = np.array([L.vecR(x) for x in L.real_span(L.piA_PS)])
for key, B in CARR.items():
    QB = np.array([L.vecR(x) for x in B])
    same = np.linalg.matrix_rank(np.vstack([QPS, QB]), tol=1e-8) == 40
    say('  carrier %s (dim 40) equals span(A_PS): %s' % (key, same))
    if key[0] == 'Pi_C':
        ok9 = ok9  # recorded only
RES['K9'] = ok9 and any(np.linalg.matrix_rank(np.vstack([QPS, np.array([L.vecR(x) for x in B])]), tol=1e-8) == 40
                        for key, B in CARR.items() if key[0] == 'Pi_C')
say('K9 -> %s' % ('PASS' if RES['K9'] else 'FAIL'))

say('\nSUMMARY s2_controls: %s ; time %.0f s ; finished (UTC) %s'
    % (RES, time.time() - T0, time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())))
