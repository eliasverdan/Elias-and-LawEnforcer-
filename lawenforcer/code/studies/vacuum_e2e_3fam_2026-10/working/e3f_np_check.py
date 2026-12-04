"""E3F N4 check: the runs made with numpy 2.3.5 (before e3f_deps) against numpy 2.5.3 from scripts/_deps.

(a) T2(0): lam_spec (H block, portal) and one beta call (H block of beta(lam_spec)), and B0, against the stored engine
    n1 run 1 tensors; (b) T2(0) and P-H: the N1 ray criteria at kappa_ref recomputed from the stored tensors under
    numpy 2.5.3 against e3f_bands_N1_R_run6.json; (c) P-H: one N2 flow at kappa = 1.07 (n_RK4 = 2) against engine n2
    run 2 (Q_D5, Q_C4, u, g(w), yhat(w), and the H block). Tensors of (c) go to SCRATCH/np_check/.
Usage: python e3f_np_check.py <run_id>
"""
import sys
import time
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e3f_deps  # noqa: E402,F401  (numpy 2.5.3, scipy 1.18.1 from scripts/_deps; before numpy)
import numpy as np  # noqa: E402
import e3f_common as C  # noqa: E402
import ro_common as RC  # noqa: E402
import e2e_common as EC  # noqa: E402

T0 = time.time()
RUN = sys.argv[1]
JS = HERE / f'e3f_np_check_run{RUN}.json'
OUT = dict(protocol_sha256=C.protocol_sha(), numpy=np.__version__, numpy_file=np.__file__, checks=[])
TOL = 1e-10


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def check(name, ok, detail=''):
    OUT['checks'].append(dict(name=name, ok=bool(ok), detail=str(detail)))
    log(('[PASS] ' if ok else '[FAIL] ') + name + ' | ' + str(detail))
    C.jdump(JS, OUT)


assert np.__version__ == '2.5.3' and 'scripts' in np.__file__ and '_deps' in np.__file__, np.__file__
log(f'numpy {np.__version__} from {np.__file__}')
G3 = np.array([C.G_COUP]*3)
ENG = json.loads((HERE / 'e3f_engine_n1_run1.json').read_text(encoding='utf-8'))['textures']
# (a)
eng = C.engine48()
name = 'T2(0)'
F, D, _ = C.texture(name)
Y = C.yukawa48(F, D)
lam = C.lam_spec_of(eng, Y)
d = C.tdir(name)
sH = np.load(d / 'spec_H.npy')
e1 = float(np.max(np.abs(C.H_block(lam) - sH))/np.max(np.abs(sH)))
pt = np.load(d / 'portal.npy')
e2 = float(np.max(np.abs(C.portal_block(lam) - pt))/np.max(np.abs(pt)))
check('(a) T2(0): lam_spec H block and portal, numpy 2.5.3 vs stored (2.3.5)', max(e1, e2) < TOL, f'{e1:.1e}, {e2:.1e}')
b = C.H_block(eng.beta(lam, Y, G3)[0])
P = np.load(d / 'P_H.npy')
e3 = float(np.max(np.abs(b - P))/np.max(np.abs(P)))
del b, P
check('(a) T2(0): beta(lam_spec) H block, numpy 2.5.3 vs stored P (2.3.5)', e3 < TOL, f'{e3:.1e}')
B0, _ = RC.mass_beta_matrix(eng, C.MODEL, lam, Y, G3)
e4 = float(np.max(np.abs(B0 - np.array(ENG[name]['B0'])))/np.max(np.abs(B0)))
check('(a) T2(0): mass_beta_matrix B0, numpy 2.5.3 vs stored', e4 < TOL, f'{e4:.1e}')
del lam, Y
# (b)
bands = json.loads((HERE / 'e3f_bands_N1_R_run6.json').read_text(encoding='utf-8'))['textures']
for name in ('P-H', 'T2(0)'):
    d = C.tdir(name)
    cp = C.cfg('R')
    t = cp['t']
    k = C.KAP_REF
    LH = (np.load(d / 'spec_H.npy') + k*np.load(d / 'X_H.npy')
          + t*(np.load(d / 'P_H.npy') + k*np.load(d / 'Q_H.npy') + k*k*np.load(d / 'R_H.npy'))/C.P16)
    e = ENG[name]
    u = (np.eye(3) + t*(np.array(e['B0']) + k*np.array(e['dB']))/C.P16) @ np.array([1.0, 1.0, 0.0])
    u[2] = 0.0
    fd = C.family_data(name)
    yh = np.array(fd['yhat'])
    pot = C.NLLPot(LH, u, np.load(d / 'portal.npy'), C.G_COUP, C.G_COUP, yh, yh, cp['w']**2, cp['mu2'])
    r = C.ray_criteria(pot, cp['w']/fd['yhat_max'])
    ref = bands[name]['points'][f'{k:.7f}']
    pairs = [('m0sq', r['tune']['m0sq'], ref['tune']['m0sq']), ('d2', r['tune']['d2'], ref['tune']['d2']),
             ('V_D5', r['tune']['V_D5'], ref['tune']['V_D5']), ('V0', r['V0'], ref['V0'])]
    pairs += [(f'min {x}', r['ray_mins'][x]['V'], ref['ray_mins'][x]['V']) for x in C.RAY_NAMES]
    dev = {a: abs(p - q)/max(abs(q), 1e-300) for a, p, q in pairs}
    check(f'(b) {name}: N1 ray criteria at kappa_ref, numpy 2.5.3 (full-arena rays) vs bands run 6 (2.3.5)',
          max(dev.values()) < 1e-8 and r['RC'] == ref['RC'], {a: f'{v:.1e}' for a, v in dev.items()} | dict(RC=r['RC']))
    del LH, pot
# (c)
name = 'P-H'
F, D, _ = C.texture(name)
Y0 = C.yukawa48(F, D)
lam_spec = C.lam_spec_of(eng, Y0)
lam = C.lam0_full(lam_spec, np.load(C.tdir(name) / 'X_H.npy'), C.KAP_REF)
del lam_spec
cp = C.cfg('R')
t_end = cp['t']
Y, g, m = Y0.copy(), G3.copy(), np.array([1.0, 1.0, 0.0])
nstep = 2
h = t_end/nstep
for s in range(nstep):
    accL = np.zeros_like(lam)
    accY = np.zeros_like(Y)
    accg = np.zeros_like(g)
    accm = np.zeros(3)
    lam_s, Y_s, g_s, m_s = lam, Y, g, m
    for wgt, fac in ((1, 0.5), (2, 0.5), (2, 1.0), (1, None)):
        dl, dY, dg = eng.beta(lam_s, Y_s, g_s)
        Bm, _ = RC.mass_beta_matrix(eng, C.MODEL, lam_s, Y_s, g_s)
        dm = Bm @ m_s
        accL += wgt*dl
        accY += wgt*dY
        accg += wgt*dg
        accm += wgt*dm
        if fac is not None:
            lam_s = lam + fac*h*dl/C.P16
            Y_s = Y + fac*h*dY/C.P16
            g_s = g + fac*h*dg/C.P16
            m_s = m + fac*h*dm/C.P16
        del dl
    lam = lam + h*accL/(6*C.P16)
    Y = Y + h*accY/(6*C.P16)
    g = g + h*accg/(6*C.P16)
    m = m + h*accm/(6*C.P16)
    del accL, lam_s
fl = json.loads((HERE / 'e3f_engine_n2_run2.json').read_text(encoding='utf-8'))['textures'][name]['flows']['k1.0700_n2']
qD5 = C.MODEL.q_of_H(EC.named_points()['D5'])
qC4 = C.MODEL.q_of_H(EC.named_points()['C4_decuplet'])
Hd = np.load(C.tdir(name) / 'N2_k1.0700_n2_H.npy')
eH = float(np.linalg.norm(C.H_block(lam) - Hd)/np.linalg.norm(Hd))
YM, _ = C.majorana_family_matrix(Y)
yw = np.linalg.svd(YM, compute_uv=False)
dev = dict(Q_D5=abs(RC.quartic_value(lam, qD5) - fl['Q_D5'])/abs(fl['Q_D5']),
           Q_C4=abs(RC.quartic_value(lam, qC4) - fl['Q_C4'])/abs(fl['Q_C4']),
           u=float(np.max(np.abs(m - np.array(fl['u']))/np.abs(np.array(fl['u'])))),
           g=float(np.max(np.abs(g - np.array(fl['g_w'])))), yhat=float(abs(yw[0] - fl['yhat_w'][0])/fl['yhat_w'][0]), H=eH)
check('(c) P-H: one N2 flow at 1.07 (n_RK4 = 2), numpy 2.5.3 vs engine n2 run 2 (2.3.5)', max(dev.values()) < TOL,
      {a: f'{v:.1e}' for a, v in dev.items()})
log('done')
C.jdump(JS, OUT)
