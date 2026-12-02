"""Referee r4a: T2 resummed flows recomputed with the referee's own RK4 loop and a different step pattern.

For each kappa: N uniform RK4 steps (the record engine's one-loop beta for lambda, Y, g; no mass blocks) from t = 0 to
the code's t_D5 (gw_run1.json), so the step pattern differs from the code's (h = -0.5 then an Illinois secant on a
partial step). At the end point:
  - R(QD5) (should be ~0 if the code's t_D5 is right);
  - one extra beta call: the instantaneous slopes dR/dt along D5, the colour-rank-4 decuplet C4, E and the spread
    point; a Newton estimate of the crossing t* = t_end - R/(dR/dt);
  - the H block, the portal block, g and yM are saved to the scratchpad for r4b (the GW point, the identity
    dQ/dt = 2B with an independent spectrum, arena probes).
Usage: python r4a_t2_flows.py kappa:N[,kappa:N ...]
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '8')
os.environ.setdefault('OMP_NUM_THREADS', os.environ['OPENBLAS_NUM_THREADS'])
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402
from ro_common import PI16  # noqa: E402

OUTDIR = pathlib.Path(os.environ.get('REF_SCRATCH', str(_REPO / "scratch/gw_referee")))
OUTDIR.mkdir(parents=True, exist_ok=True)
T0 = time.time()
RUN = json.loads((W/'gw_run1.json').read_text(encoding='utf-8'))


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def R_of(q, LH):
    qq = np.kron(q, q)
    return float(qq @ (LH @ qq))/24/float(q @ q)**2


named = EC.named_points()
DIRS = {'D5': EC.QD5, 'C4': EC.q_of_H(named['C4_decuplet']), 'E': EC.q_of_H(named['E']),
        'spread': EC.q_of_H(named['spread'])}

E = GC.setup_engine()
eng = E['eng']
log(f"engine set up (Yukawa choice {E['choice']}); OPENBLAS threads {os.environ['OPENBLAS_NUM_THREADS']}")

for item in sys.argv[1].split(','):
    ks, ns = item.split(':')
    kap, N = float(ks), int(ns)
    t_code = RUN['T2'][f'{kap:.6f}']['t_D5']
    h = t_code/N
    lam = E['lam_spec'] + kap*E['lam_X']
    Y, g = E['Y0'].copy(), E['g0'].copy()
    t = 0.0
    log(f'kappa {kap}: {N} uniform RK4 steps of h = {h:.6f} to the code t_D5 = {t_code:.9f}')
    for s in range(N):
        k1 = eng.beta(lam, Y, g)
        accL, accY, accg = k1[0].copy(), k1[1].copy(), k1[2].copy()
        st = (lam + 0.5*h*k1[0]/PI16, Y + 0.5*h*k1[1]/PI16, g + 0.5*h*k1[2]/PI16)
        del k1
        k2 = eng.beta(*st)
        accL += 2*k2[0]; accY += 2*k2[1]; accg += 2*k2[2]
        st = (lam + 0.5*h*k2[0]/PI16, Y + 0.5*h*k2[1]/PI16, g + 0.5*h*k2[2]/PI16)
        del k2
        k3 = eng.beta(*st)
        accL += 2*k3[0]; accY += 2*k3[1]; accg += 2*k3[2]
        st = (lam + h*k3[0]/PI16, Y + h*k3[1]/PI16, g + h*k3[2]/PI16)
        del k3
        k4 = eng.beta(*st)
        del st
        accL += k4[0]; accY += k4[1]; accg += k4[2]
        del k4
        lam = lam + h*accL/(6*PI16)
        Y = Y + h*accY/(6*PI16)
        g = g + h*accg/(6*PI16)
        del accL
        t += h
        LH = GC.Hblock(lam)
        log(f'  step {s + 1}/{N}: t = {t:+.6f}, R(D5) = {R_of(EC.QD5, LH):+.6e}')
        del LH
    LH = GC.Hblock(lam)
    LP = GC.Pblock(lam)
    R_end = R_of(EC.QD5, LH)
    dl, _, _ = eng.beta(lam, Y, g)
    BH = GC.Hblock(dl)
    del dl
    slopes = {n: R_of(q, BH)/PI16 for n, q in DIRS.items()}
    Rs = {n: R_of(q, LH) for n, q in DIRS.items()}
    t_star = t - R_end/slopes['D5']
    yM = GC.yM_of(Y)
    res = dict(kappa=kap, N=N, h=h, t_end=t, t_code=t_code, R_D5_end=R_end, dRdt=slopes, R_end=Rs, t_newton=t_star,
               dt_newton_minus_code=t_star - t_code, g=g.tolist(), yM=yM,
               code=dict(g=RUN['T2'][f'{kap:.6f}'].get('g_at_t'), yM=RUN['T2'][f'{kap:.6f}'].get('yM_at_t')))
    np.save(OUTDIR/f'T2ref_{kap:.6f}_LH.npy', LH)
    np.save(OUTDIR/f'T2ref_{kap:.6f}_LP.npy', LP)
    np.save(OUTDIR/f'T2ref_{kap:.6f}_BH.npy', BH)
    (OUTDIR/f'T2ref_{kap:.6f}.json').write_text(json.dumps(res, indent=1), encoding='utf-8')
    log(f'  end: R(D5) = {R_end:+.3e}; dR/dt {slopes}; Newton crossing t* = {t_star:.9f} (code {t_code:.9f}, diff '
        f'{t_star - t_code:+.2e}); g {np.round(g, 10).tolist()} (code {res["code"]["g"]}); yM {yM:.10f} (code {res["code"]["yM"]})')
    log(f'  4 dR/dt(D5) = dQ_D5/dt = {4*slopes["D5"]:.6f} (code 2B = {2*RUN["T2"][f"{kap:.6f}"]["analytic"]["B"]:.6f})')
    del lam, Y, g, LH, LP, BH
log('done')
