"""s2_k0_record.py -- Test S2 control K0 (pre-freeze, no decisive quantity): s2_lib rebuilds the record's objects.

Imports the record's dt_fin (which calls jl_common.finite_objects(): fst_check2 and fst_check3 run at import, about
five minutes; fst_check2 writes fst_state.npy into the current directory, which is working/) and compares:
  the real structure C, the 40 operators of A_PS, the states psiL/psiR, the Dirac block and the Majorana line
  (dt_fin.dirac, dt_fin.D_MAJ, fst_check3.D_maj), T3A's D_F = DF_of(r_u, r_d, f) in both forms, the equalizer A_SM,
  the PS generators; and runs T3A's Hodge test with the record's objects at three f = 0 points against s2_lib.
Usage: python s2_k0_record.py > s2_k0_record_run1_output.txt   (from working/)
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


T0 = time.time()
say('s2_k0_record.py started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
say('source_sha256 s2_k0_record.py =', sha(__file__))
say('source_sha256 s2_lib.py       =', sha(HERE / 's2_lib.py'))
for f in ('dt_fin.py', 'jl_common.py', 'fst_check2.py', 'fst_check3.py', 'dt3a_run.py'):
    say('record sha256 %-14s = %s' % (f, sha(L.REC_SCRIPTS / f)))
say('(jl_common.py expected 125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69, dt_common.ENGINE_SHA)')
say('importing the record (dt_fin -> jl_common.finite_objects) ...')
# run 1 failed here: pt_engine puts scripts/_deps (numpy 2.5.3 / scipy 1.18.1 wheels for Python 3.12) first on
# sys.path, and that scipy cannot load under Python 3.11. Importing the system scipy first keeps it in sys.modules.
import scipy
import scipy.integrate
import scipy.optimize
import scipy.linalg
import scipy.special
say('system scipy %s from %s' % (scipy.__version__, pathlib.Path(scipy.__file__).parent))
import dt_fin as FN
say('record loaded, %.0f s' % (time.time() - T0))
F3 = FN.F3
ok = True


def chk(tag, val, tol=1e-12):
    global ok
    good = val < tol
    ok = ok and good
    say('  %-62s max diff %.2e -> %s' % (tag, val, 'PASS' if good else 'FAIL'))


chk('real structure C', float(np.max(np.abs(FN.Cm - L.Cm))))
chk('A_PS: the 40 operators piA', max(float(np.max(np.abs(a - b))) for a, b in zip(F3.piA, L.piA_PS)))
chk('psiL, psiR (all I, s)', max(float(np.max(np.abs(FN.psiL(I, s) - L.psiL(I, s)))) +
                                 float(np.max(np.abs(FN.psiR(I, s) - L.psiR(I, s)))) for I in range(4) for s in range(2)))
chk('Majorana line: maj_L(D5) vs fst_check3.D_maj', float(np.max(np.abs(F3.D_maj - L.maj_L(L.orbit_reps()['D5'])))))
chk('Majorana line: maj_L(D5) vs dt_fin.D_MAJ (menu projection)',
    float(np.max(np.abs(FN.D_MAJ - L.maj_L(L.orbit_reps()['D5'])))))


def DF_rec(ru, rd, f, yu=1.0, yd=0.37):
    """dt3a_run.DF_of, verbatim."""
    DL = yu * FN.dirac(np.diag([1 + ru, 1 + ru, 1 + ru, 1 - 3 * ru]), 0, 0) \
        + yd * FN.dirac(np.diag([1 + rd, 1 + rd, 1 + rd, 1 - 3 * rd]), 1, 1) + f * FN.D_MAJ
    return DL, FN.beta @ DL


worst = 0.0
for (ru, rd, f) in ((0.2, 0.6, 0.0), (-0.0584, 1.2835, 0.7), (1 / 3, -1.0, 0.7), (0.0, 0.0, 0.7)):
    DLr, DEr = DF_rec(ru, rd, f)
    yuk = (1 + ru, 1 - 3 * ru, 0.37 * (1 + rd), 0.37 * (1 - 3 * rd))
    DLm = L.D_F(L.orbit_reps()['D5'], f, yuk, 'L')
    DEm = L.D_F(L.orbit_reps()['D5'], f, yuk, 'E')
    worst = max(worst, float(np.max(np.abs(DLr - DLm))), float(np.max(np.abs(DEr - DEm))))
chk('T3A D_F (Krein and Euclidean forms) at four points', worst)
# A_SM: the record's equalizer (dt3a_run.equalizer_basis on F3.D_maj) against s2_lib.equalizer
piA = list(F3.piA)
piAo = [F3.opp(b) for b in piA]


def equalizer_basis(Dm):
    rows = []
    for a in piA:
        Da = Dm @ a - a @ Dm
        rows.append(np.concatenate([(Da @ bo - bo @ Da).ravel() for bo in piAo]))
    Mx = np.array(rows).T
    Mr = np.vstack([Mx.real, Mx.imag])
    u_, s_, vt_ = np.linalg.svd(Mr, full_matrices=False)
    rank = int(np.sum(s_ > 1e-9 * max(1.0, s_[0])))
    return vt_[rank:].T


XSM = equalizer_basis(F3.D_maj)
ASM_rec = [sum(x[k] * piA[k] for k in range(40)) for x in XSM.T]
ASM_mine = L.equalizer(L.maj_L(L.orbit_reps()['D5']))
QA = np.array([L.vecR(x) for x in L.real_span(ASM_rec)])
QB = np.array([L.vecR(x) for x in L.real_span(ASM_mine)])
r_joint = np.linalg.matrix_rank(np.vstack([QA, QB]), tol=1e-8)
say('  A_SM: record %d, s2_lib %d, joint span %d -> %s' % (len(ASM_rec), len(ASM_mine), r_joint,
                                                           'PASS' if (len(ASM_rec) == len(ASM_mine) == r_joint == 24)
                                                           else 'FAIL'))
ok = ok and (len(ASM_rec) == len(ASM_mine) == r_joint == 24)
# the PS generators
G_rec = list(FN.F['so6']) + list(FN.F['suL']) + list(FN.F['suR'])
r_g = np.linalg.matrix_rank(np.array([L.vecR(x) for x in G_rec + L.PS_GENS]), tol=1e-8)
say('  PS generators: record 21, s2_lib 21, joint span %d -> %s' % (r_g, 'PASS' if r_g == 21 else 'FAIL'))
ok = ok and r_g == 21
# T3A's hodge with the record's objects at three f = 0 points, against s2_lib (both methods)
rng = np.random.default_rng(7)
for (ru, rd) in ((0.2, 0.6), (0.0, 0.0), (-1.0, 0.6)):
    DLr, DEr = DF_rec(ru, rd, 0.0)
    r3 = L.hodge_T3A(DEr, ASM_rec, FN.Jc, 32)
    hm = L.hodge(DEr, ASM_mine, L.Jc, 32, rng)
    agree = (r3[0] == hm['holds'] and r3[1] == hm['dim_Clp'] and r3[2] == hm['dim_Cl'])
    ok = ok and agree
    say('  A_SM, f = 0, (r_u, r_d) = (%+.3f, %+.3f): record objects + T3A test %s ; s2_lib structure (%s, %d, %d) -> %s'
        % (ru, rd, r3, hm['holds'], hm['dim_Clp'], hm['dim_Cl'], 'PASS' if agree else 'FAIL'))
say('\nSUMMARY K0: %s ; time %.0f s ; finished (UTC) %s' % ('PASS' if ok else 'FAIL', time.time() - T0,
                                                         time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())))
