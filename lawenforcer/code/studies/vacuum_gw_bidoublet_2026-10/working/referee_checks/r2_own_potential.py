"""Referee check r2: the referee's own 80-field potential (r_own.py) against bd_common.Pot80 on the saved kappa_ref
states (t1 and t_D5), with and without the block masses; plus the checks that make r_own independent:
  - own bases = the record's (ro_common Hbasis, Cb) coordinates;
  - own generators leave the run quartic lam(t) invariant (H, phi and the portal), and two wrong representations do not;
  - the run Yukawa tensor Y(t) has the two-coupling form (yM, yD) of r_own.yukawa_tensor;
  - the sparse convention of D3 (drop <= 1e-15 max|lam|) against every nonzero entry.
Usage: python r2_own_potential.py > r2_own_potential_output.txt
"""
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '6')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W.parents[1]/'vacuum_gw_2026-10'/'working'))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
sys.path.insert(0, str(HERE))
import r_own as RO  # noqa: E402
sys.path.insert(0, str(W))
import bd_common as BC  # noqa: E402  (only Pot80 / Lsparse for the comparison, and the record's bases)
from ro_common import Hbasis, Cb  # noqa: E402

T0 = time.time()
SCR = BC.SCR
OUT = {}


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


log('bases: own H basis vs ro_common.Hbasis, own Cb vs ro_common.Cb')
dH = float(np.max(np.abs(RO.HB - np.array(Hbasis))))
dC = float(np.max(np.abs(RO.CB - np.array(Cb))))
log(f'  max |own - record|: H basis {dH:.1e}, phi basis {dC:.1e}')
OUT['basis_diff'] = [dH, dC]

R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
rk = R['T2']['1.070000']
rng = np.random.default_rng(31337)
Y0 = BC.EC.MODEL.build_Y(BC.EC.G_COUP, BC.EC.YM, True, False)      # the record's matching-scale Yukawas (choice (True, False))
yM0, yD0, res0 = RO.couplings_of(Y0)
log(f'record Y0: yM0 = {yM0:.12f} (own {RO.YM0:.12f}), yD0 = {yD0:.12f} (own {RO.YD0:.12f}), form residual {res0:.1e}')
for tag in ('t1', 'tD5'):
    Z = np.load(SCR/f'bd_lam_{tag}_1.070000.npz')
    lam, Y, g, m, t = Z['lam'], Z['Y'], Z['g'], Z['m'], float(Z['t'])
    log(f'=== state {tag}: t = {t:.10f}, g = {g}, u = {m}')
    # Yukawa form
    yM, yD, res = RO.couplings_of(Y)
    log(f'  Yukawa two-coupling form: yM = {yM:.12f}, yD = {yD:.12f}, max residual {res:.1e} (relative); '
        f'gw yM_of = {BC.GC.yM_of(Y):.12f}')
    # invariance of the run quartic under the own generators (and under two wrong representations)
    Ld = RO.sp.csr_matrix(lam.reshape(6400, 6400))

    def g4(x):
        xx = np.kron(x, x)
        return (Ld @ xx).reshape(80, 80) @ x/6
    for lab, (sgn, cj) in (('own rep (U_L Phi U_R^dag)', (-1, False)), ('wrong: Phi U_R (sign)', (+1, False)),
                           ('wrong: Phi U_R^T', (-1, True))):
        TH, GR = RO.generators(sign_phiR=sgn, conjR=cj)
        worst = 0.0
        for _ in range(4):
            x = rng.normal(size=80)
            gx = g4(x)
            for X in range(21):
                v = TH[X] @ x
                worst = max(worst, abs(gx @ v)/(np.linalg.norm(gx)*np.linalg.norm(v)))
        log(f'  invariance of lam(t) under {lab}: max |dV4|/(|grad| |dx|) = {worst:.1e}')
        OUT[f'{tag}_inv_{lab}'] = worst
    TH = RO.TH
    cl = max(float(np.max(np.abs(TH[X] + TH[X].T))) for X in range(21))
    gram = np.array([[np.trace(TH[X].T @ TH[Y_]) for Y_ in range(21)] for X in range(21)])
    log(f'  own generators antisymmetric to {cl:.1e}; Gram tr(th_X^T th_Y) diagonal by group: '
        f'{np.round(np.diag(gram)[[0, 15, 18]], 6).tolist()}, off-diagonal max {np.max(np.abs(gram - np.diag(np.diag(gram)))):.1e}')
    # the sparse convention against all nonzeros
    Ls = BC.Lsparse(lam)
    log(f'  bd_common.Lsparse: {BC.GAP_LOG[-1]}')
    # comparison points
    pts = {}
    if tag == 't1':
        xv = np.array(rk['a']['x_vac'])
        x1 = Z['x1']
        pts['x_vac'] = xv
        pts['GW point along x1'] = rk['a']['radial']['s']*x1
        pts['D5 at 0.5 s_vac'] = 0.5*np.linalg.norm(xv)*BC.ND5
    else:
        pts['D5 rho*'] = rk['b']['ref']['s']*BC.ND5
        p1 = json.loads((W/'p1_valley.json').read_text(encoding='utf-8'))['1.070000']
        pts['D5 at 2 m_sc radius'] = rk['b']['rungs'][1]['radial']['s']*BC.ND5
        pts['x_vac (case a) at mu*'] = np.array(rk['a']['x_vac'])
    for i in range(3):
        z = rng.normal(size=80)
        pts[f'random{i} |x|=0.3'] = 0.3*z/np.linalg.norm(z)
    z = rng.normal(size=80)
    pts['random beyond the wall |x|=2'] = 2.0*z/np.linalg.norm(z)
    z = np.concatenate([np.zeros(72), rng.normal(size=8)])
    pts['pure phi |x|=0.2'] = 0.2*z/np.linalg.norm(z)
    for mlab, mm in (('M2 = 0', None), ('M2 = 2 m_sc u(t)', 2*rk['b']['m_sc']*np.asarray(m))):
        M2 = None if mm is None else BC.M2_of(mm)
        own = RO.Own(lam, yM, yD, g, t, M2=M2, L=Ld)
        refp = BC.Pot80(Ls, Y, g, t, Y0, M2=M2)
        log(f'  -- {mlab}: V0 own {own.V0:+.10e}, Pot80 {refp.V0:+.10e}')
        X = np.array(list(pts.values())).T
        Vo, Go, parts = own.batch(X, parts=True)
        Vr, Gr = refp.batch(X)
        for j, nm in enumerate(pts):
            pr = dict((n_, v_) for n_, v_, _ in refp.parts(X[:, j]))
            dv = abs(Vo[j] - Vr[j])/max(abs(Vr[j]), 1e-300)
            gsc = max(float(np.max(np.abs(Gr[:, j]))), abs(Vr[j])/max(np.linalg.norm(X[:, j]), 1e-300))
            dg = float(np.max(np.abs(Go[:, j] - Gr[:, j])))/gsc
            dp = {k_: abs(parts[k_][j] - pr[k2])/max(abs(Vr[j]), 1e-300)
                  for k_, k2 in (('tree', 'tree'), ('scal', 'scal'), ('vec', 'vec'), ('ferm', 'ferm'))}
            log(f'     {nm:32s} V own {Vo[j]:+.12e} Pot80 {Vr[j]:+.12e} rel {dv:.1e}; |dgrad|/max(|grad|, |V|/|x|) {dg:.1e}; '
                f'|grad| {np.max(np.abs(Gr[:, j])):.1e}; parts |d|/|V| '
                + ', '.join(f'{k_} {v_:.0e}' for k_, v_ in dp.items()) + f'; wall {parts["wall"][j]:.3e}')
            OUT[f'{tag}|{mlab}|{nm}'] = dict(V_own=float(Vo[j]), V_ref=float(Vr[j]), rel=dv, grad_rel=dg)
        # gradient of the own potential against own central differences (2 points)
        for nm in list(pts)[:2]:
            x = pts[nm]
            v_, g_ = own(x)
            worst = 0.0
            x = x*1.3 + 0.01*rng.normal(size=80)          # off the stationary point
            v_, g_ = own(x)
            for _ in range(4):
                d = rng.normal(size=80)
                d /= np.linalg.norm(d)
                h = 1e-6*np.linalg.norm(x)
                fd = (own(x + h*d)[0] - own(x - h*d)[0])/(2*h)
                worst = max(worst, abs(fd - g_ @ d)/max(abs(fd), abs(g_ @ d), 1e-300))
            log(f'     own gradient vs central differences near {nm} (x 1.3, perturbed): max rel {worst:.1e}')
    del lam, Ld, Ls
(HERE/'r2_own_potential.json').write_text(json.dumps(OUT, indent=1), encoding='utf-8')
log('done')
