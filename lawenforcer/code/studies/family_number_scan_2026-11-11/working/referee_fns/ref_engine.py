"""Referee of scoping FNS, engine side (one process). Read-only use of the engine and of working/fns_*.py.
Writes only into working/referee_fns/ (ref_engine_out.txt, ref_engine.json).
Parts:
  A  the general-N routines (gls_rg.GLS.beta_gy / beta_c / cw_AB, which take a family list of any length) with a
     fourth family of zero couplings against three families: is an added family inert?
  C  N = 2 final point (Lambda_b 2.3e15, stored sAF, a, y, s): GL-JN's record without ORDER, against the stored one.
  B  N = 4 final point (Lambda_b 1.25e15, stored inputs): record without ORDER, against the stored one.
  D  N = 4, the added family's threshold moved from M_Z to 1 TeV (fns_sm.MZ set to 1000 in this process only):
     fit re-solved at the stored sAF and Lambda_b, record without ORDER.
  E  N = 4 final point: GL-JN's order_check with OTHER seeds (seed 4242, kseed 987) and 16 random starts.
"""
import sys, os, time, json, math, pathlib, traceback
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
NOTES = WORK.parents[1]
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
GLJN = NOTES / 'gl_joint_nt_2026-11-10' / 'gljn'
sys.path.insert(0, str(GLJN)); sys.path.insert(0, str(GLMF / 'glhe')); sys.path.insert(0, str(WORK))
LOG = open(HERE / 'ref_engine_out.txt', 'a', encoding='utf-8', newline='\n', buffering=1)


def log(*a):
    s = time.strftime('%H:%M:%S', time.gmtime()) + ' ' + ' '.join(str(x) for x in a)
    LOG.write(s + '\n'); LOG.flush(); print(s, flush=True)


import numpy as np
t0 = time.time()
import glhe_lib as HE
import gljn_eng as EN
import fns_sm as FS
import fns_eng as FE
R = HE.make_HR('191')
log(f'=== referee engine start; engine loaded {time.time() - t0:.0f} s; K {R.S.K}')
OUTD = WORK / 'out'
RES = {}


def save():
    (HERE / 'ref_engine.json').write_text(json.dumps(HE.clean(RES), indent=1, default=float), encoding='utf-8',
                                          newline='\n')


KEYS = ('conv', 'k', 'B', 'MWR', 'RG', 'Mh', 'Mh_dK1', 'dK1_over_K', 'long_lived', 'iv_CW', 'N1', 'N3', 'N4', 'S3')

# ----------------------------------------------------------------------------------------------------------- A
try:
    S = R.S; hs = R.hs
    rng = np.random.default_rng(20261111)
    g = {'4': 0.62, 'L': 0.58, 'R': 0.58}
    fam3 = [{'f': 4.6e-10, 'y': 0.0, 's': 0.0}, {'f': 6e-4, 'y': 0.0, 's': 0.0}, {'f': 0.0745, 'y': 0.44, 's': 0.0077}]
    zero = {'f': 0.0, 'y': 0.0, 's': 0.0}
    fam4 = fam3 + [dict(zero)]; fam5 = fam4 + [dict(zero)]
    _, by3, r3 = S.beta_gy(g, fam3); _, by4, r4 = S.beta_gy(g, fam4); _, by5, r5 = S.beta_gy(g, fam5)
    dY = max(abs(by3[i][s] - by4[i][s]) for i in range(3) for s in S.names)
    dY5 = max(abs(by3[i][s] - by5[i][s]) for i in range(3) for s in S.names)
    add4 = max(abs(by4[3][s]) for s in S.names)
    c = rng.normal(size=S.K) * 0.05
    bc3 = S.beta_c(c, g, fam3); bc4 = S.beta_c(c, g, fam4)
    dC = float(np.abs(bc3 - bc4).max()); sc = float(np.abs(bc3).max())
    A3, B3, _ = S.cw_AB(c, g, fam3); A4, B4, _ = S.cw_AB(c, g, fam4)
    # the engine's polynomial Yukawa beta on three slots against the general routine on four families
    f3 = np.array([[d['f'], d['y'], d['s']] for d in fam3])
    py = hs.PY.beta16(f3, (g['4'] ** 2, g['L'] ** 2, g['R'] ** 2)) / (16 * math.pi ** 2)
    dP = max(abs(py[i][j] - by4[i][s]) for i in range(3) for j, s in enumerate(S.names))
    # the family number in the fast quartic beta: FastBeta against GLS.beta_c with four families
    v = np.concatenate([[g['4'], g['L'], g['R']], f3.reshape(-1)])
    fb = hs.FB.beta(c, v)
    dF = float(np.abs(fb - bc4).max())
    RES['A'] = dict(dYukawa_3vs4=dY, dYukawa_3vs5=dY5, beta_of_added=add4, dquartic_3vs4=dC, quartic_scale=sc,
                    dA=abs(A3 - A4), dB=abs(B3 - B4), dPoly_vs_general4=dP, dFastBeta_vs_general4=dF,
                    proj_res=(r3, r4))
    log('A (added family with zero couplings, general-N routines):', json.dumps(HE.clean(RES['A'])))
except Exception:
    log('A FAILED\n' + traceback.format_exc())
save()


def final_point(N, stem):
    d = json.loads((OUTD / stem).read_text(encoding='utf-8'))
    C1 = FE.c1_boundary()
    p = dict(C1['p']); p['sAF'] = float(d['sAF'])
    s = d['solved']
    return d, C1, p, float(s['a']), float(s['y']), float(s['s']), float(d['Lb'])


def run_record(N, stem, tag, point=None, resolve=False):
    d, C1, p, a, y, s, Lb = final_point(N, stem)
    st, pt = FE.setup(R, N, C1['f'], Lb=Lb, point=point)
    out = dict(N=N, Lb=Lb, sAF=p['sAF'], point={k: pt[k] for k in ('mR', 'g0', 'yt', 'yb', 'ytau')}, b=dict(R.hs.b))
    log(f'{tag}: N {N} Lb {Lb:.4e} sAF {p["sAF"]:.10f} m_R {pt["mR"]:.5e} g0 {pt["g0"]} yt {pt["yt"]:.6f} b {dict(R.hs.b)}')
    if resolve:
        sol = EN.solve(R, p, C1['bhat'], 1, a, y, s)
        out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
        log(f'{tag}: re-solved', out['solve'])
        if 'a' not in sol:
            return out, None, None
        a, y, s = sol['a'], sol['y'], sol['s']
    c0 = HE.c0_L1(R, p, a * C1['bhat'])
    rec = EN.record(R, c0, 1, y, s, do_order=False, log=log)
    b = FE.brief(rec)
    out['mine'] = {k: b.get(k) for k in KEYS}; out['a'] = a; out['y'] = y; out['s'] = s
    out['stored'] = {k: d['solved'].get(k) for k in KEYS}
    out['dev'] = {k: (b[k] - d['solved'][k]) for k in ('k', 'B', 'Mh', 'Mh_dK1', 'iv_CW', 'RG')
                  if isinstance(b.get(k), float) and isinstance(d['solved'].get(k), float)}
    log(f'{tag}: mine   ', json.dumps(HE.clean(out['mine'])))
    log(f'{tag}: stored ', json.dumps(HE.clean(out['stored'])))
    log(f'{tag}: mine - stored', json.dumps(HE.clean(out['dev'])))
    ce = HE.evaluate(R, c0, y, s)['gw']['c_e']
    return out, ce, rec


# ----------------------------------------------------------------------------------------------------------- C
try:
    RES['C'], _, _ = run_record(2, 'final_N2_s2b_lb23_run1.json', 'C')
except Exception:
    log('C FAILED\n' + traceback.format_exc())
finally:
    FE.restore(R)
save()

# ----------------------------------------------------------------------------------------------------------- D
try:
    mz = FS.MZ
    FS.MZ = 1000.0
    FS._REF.clear()
    pt = FS.point(4)
    log('D: N = 4 point with the added family switched on at 1 TeV:', {k: pt[k] for k in ('mR', 'g0', 'yt', 'yb', 'ytau')})
    RES['D'], _, _ = run_record(4, 'final_N4_s2b_lb125_run1.json', 'D', point=pt, resolve=True)
except Exception:
    log('D FAILED\n' + traceback.format_exc())
finally:
    FS.MZ = mz; FS._REF.clear()
    FE.restore(R)
save()

# ----------------------------------------------------------------------------------------------------------- B, E
try:
    RES['B'], ce, rec = run_record(4, 'final_N4_s2b_lb125_run1.json', 'B')
    save()
    log('E: order_check at the N = 4 final point, seed 4242, kseed 987, 16 random starts ...')
    o = EN.order_check(R, ce, nrand=16, seed=4242, kseed=987)
    RES['E'] = {k: v for k, v in o.items() if k != 'kicks'}
    RES['E']['kicks'] = [(k['block'], k['value'], k['isD5']) for k in o['kicks']]
    log('E:', json.dumps(HE.clean(RES['E'])))
except Exception:
    log('B/E FAILED\n' + traceback.format_exc())
finally:
    FE.restore(R)
save()
log(f'=== referee engine done ({time.time() - t0:.0f} s)')
