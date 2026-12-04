"""s2_diag_veqf.py -- Test S2, post-freeze diagnostic (deviation D2; no change to the frozen code or verdicts).

Part V's sub-reading V-EQF (A = the first-order equalizer of the full D_F) gave MIXED for (b) at D5, CB, CB(1/2), LK.
The residual r2 = max|[[D,a], J[D,b]J^-1]| / s_D^2 is relative to s_D = max|[D, a]|. If A commutes with D, s_D is at
round-off and the ratio is meaningless. This script recomputes, for every orbit and the same 24 draws at f = 0.7:
  - the absolute s_D and the absolute second-order residual z = max|[[D,a], J[D,b]J^-1]|;
  - whether A_EQF lies inside A_EQ(H) (the equalizer of the Majorana block alone);
and reads (b) with a scale-aware absolute criterion: holds iff z < 1e-9 |D|^2 s_A^2 (Frobenius norms).
Usage: python s2_diag_veqf.py > s2_diag_veqf_run1_output.txt   (from working/)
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


def cg(rng):
    return complex(rng.normal(), rng.normal())


def ysm_draw(k):
    rng = np.random.default_rng(20261108 + k)
    return L.ps_yukawas(cg(rng), cg(rng), cg(rng), cg(rng))


T0 = time.time()
say('s2_diag_veqf.py started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
say('source_sha256 s2_diag_veqf.py =', sha(__file__))
say('source_sha256 s2_lib.py       =', sha(HERE / 's2_lib.py'))
R = L.orbit_reps()
for o, H in R.items():
    Aeq = L.equalizer(L.maj_L(H / np.linalg.norm(H)))
    QE = np.array([L.vecR(x) for x in L.real_span(Aeq)])
    sds, zs, holds, inside, dims = [], [], 0, 0, set()
    for k in range(24):
        D = L.D_F(H, 0.7, ysm_draw(k), 'E')
        Af = L.equalizer(D)
        dims.add(len(Af))
        dA = [D @ a - a @ D for a in Af]
        JdA = [L.Jc(x) for x in dA]
        sD = max(L.fro(x) for x in dA)
        z = max(L.fro(x @ y - y @ x) for x in dA for y in JdA)
        sA = max(1.0, max(L.fro(a) for a in Af))
        nD = L.fro(D)
        ok = z < 1e-9 * nD ** 2 * sA ** 2
        holds += ok
        QF = np.array([L.vecR(x) for x in L.real_span(Af)])
        r = np.linalg.matrix_rank(np.vstack([QE, QF]), tol=1e-8)
        inside += (r == QE.shape[0])
        sds.append(sD)
        zs.append(z)
    say('  %-11s dim A_EQF %s (A_EQ %d): A_EQF inside A_EQ at %d of 24; |[D, a]| max over the basis in [%.1e, %.1e]; '
        'absolute second-order residual in [%.1e, %.1e]; (b) holds by the absolute criterion at %d of 24'
        % (o, sorted(dims), len(Aeq), inside, min(sds), max(sds), min(zs), max(zs), holds))
say('done, %.0f s ; finished (UTC) %s' % (time.time() - T0, time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())))
