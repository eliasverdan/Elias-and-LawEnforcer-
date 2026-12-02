"""tsc_run.py -- Test TSC run (protocol RESULTS_2026-11-30_testTSC_two_step_corner.md sec. 2-5).
Usage: python tsc_run.py [--run N]  -> results/tsc_run_runN_output.txt (written as it runs) and results/tsc_run_runN.json"""
import sys
import json
import math
import pathlib
import argparse
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import tsc_common as S  # noqa: E402
import numpy as np  # noqa: E402

PASS_CUT, TENSION_CUT = 2.0, 4.0
MT_EXP = 172.57


def run_cfg(name, cfg, log):
    log('== %s: cfg %s' % (name, {k: v for k, v in cfg.items() if k in ('gl', 'alphas', 'up', 'dlam_mR')}))
    roots, rows = S.fit_n(cfg, log=log)
    out = []
    for r in roots:
        tr = S.down_run(r['x'], r['n'], cfg)
        Y = tr['seg'].y
        yuk_ok = bool(np.max(np.abs(Y[4:7])) <= math.sqrt(4 * math.pi))
        q_ok = bool(np.max(np.abs(Y[7:10])) <= 4 * math.pi)
        ls_ok = bool(tr['y_mR'][9] > 0)
        adm = yuk_ok and q_ok and ls_ok
        d = r['Mt'] - MT_EXP
        log('  ROOT n=%.6f  M_t=%.3f (dM_t %+.3f)  M_t(sc)=%.3f  m_R=%.4e  M_C=%.4e  g=%.5f  y_t(m_R)=%.5f  '
            'lam_SM(m_R)=%.5f  lam_s(m_R)=%.4f  max|Yuk|=%.3f  max|quartic|=%.3f  admissible=%s'
            % (r['n'], r['Mt'], d, r['Mt_sc'], r['mR'], r['MC'], r['g'], tr['y_mR'][4], tr['lam_match'],
               tr['y_mR'][9], float(np.max(np.abs(Y[4:7]))), float(np.max(np.abs(Y[7:10]))), adm))
        out.append(dict(n=r['n'], Mt=r['Mt'], dMt=d, Mt_sc=r['Mt_sc'], Mh=r['Mh'], mR=r['mR'], MC=r['MC'], g=r['g'],
                        y_mR=r['y_mR'], lam_match=r['lam_match'], admissible=adm, yuk_ok=yuk_ok, q_ok=q_ok, ls_ok=ls_ok,
                        max_abs_coupling_3221=r['max_abs_coupling_3221'], min_lam_s_3221=r['min_lam_s_3221']))
    return dict(roots=out, scan=[dict(n=r['n'], Mh=r['Mh'], Mt=r['Mt'], mR=r['mR'], MC=r['MC'], g=r['g']) for r in rows])


def label(res):
    adm = [r for r in res['roots'] if r['admissible']]
    if not adm:
        return 'NO-FIT', None
    best = min(adm, key=lambda r: abs(r['dMt']))
    a = abs(best['dMt'])
    return ('PASS' if a <= PASS_CUT else 'TENSION' if a <= TENSION_CUT else 'FAIL'), best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', type=int, default=1)
    args = ap.parse_args()
    outp = S.ROOT / 'results' / ('tsc_run_run%d_output.txt' % args.run)
    if outp.exists():
        raise SystemExit('ABORT: %s exists' % outp)
    S.startup(__file__)
    fh = open(outp, 'w', encoding='utf-8', newline='\n', buffering=1)     # written as it runs (referee S4)

    def log(s):
        print(s, flush=True)
        fh.write(s + '\n')
    log('Test TSC run %d ; frozen prefix %s' % (args.run, S.EXPECTED_SHA))
    # K-T2: G3221 b-vector, and the general-formula code on the SM content (referee M2)
    bsm, Bsm = S.coeffs(['U1', 'SU2', 'SU3'], S.SM_F, S.SM_S)
    sm_ok = bool(np.allclose(bsm, [41 / 10, -19 / 6, -7]) and np.allclose(Bsm, S.SM_B_REF))
    kt2 = bool(np.allclose(S.B1, [-7, -7 / 3, -7 / 3, 7]) and sm_ok)
    log('K-T2: G3221 b = %s (expected -7, -7/3, -7/3, 7); SM b and two-loop matrix reproduced: %s -> %s'
        % (np.round(S.B1, 6), sm_ok, 'PASS' if kt2 else 'FAIL'))
    # K-T3
    k3 = []
    for n in (1.0, 2.0):
        o = S.evaluate(n, S.default_cfg(), predict=False)
        ok = abs(o['mR'] / 3.236e10 - 1) < 0.01 and abs(o['MC'] / 2.315e15 - 1) < 0.01 and abs(o['g'] / 0.5385 - 1) < 0.01
        k3.append(ok)
        log('K-T3: n=%.0f m_R=%.4e M_C=%.4e g=%.5f -> %s' % (n, o['mR'], o['MC'], o['g'], 'PASS' if ok else 'FAIL'))
    out = dict(KT2=kt2, KT3=all(k3))
    try:
        prim = run_cfg('PRIMARY', S.default_cfg(), log)
    except Exception as e:                                                     # referee S4
        log('PRIMARY ERROR %r' % (e,))
        prim = dict(roots=[], scan=[], error=repr(e))
    lab, best = label(prim)
    out['primary'] = prim
    out['verdict'] = lab
    log('TEST TSC VERDICT (primary, Lambda = M_C): %s%s' % (lab, '' if best is None else
        ' ; best root n=%.4f M_t=%.3f (dM_t %+.3f GeV)' % (best['n'], best['Mt'], best['dMt'])))
    variants = {}
    for name, cfg in (('V-GL1', S.default_cfg(gl=1)),
                      ('V-AS+', S.default_cfg(alphas=0.1189)), ('V-AS-', S.default_cfg(alphas=0.1171)),
                      ('V-TH+', S.default_cfg(dlam_mR=0.005)), ('V-TH-', S.default_cfg(dlam_mR=-0.005)),
                      ('V-UP1', S.default_cfg(up=1.0)), ('V-UP2', S.default_cfg(up=2.0)), ('V-UP3', S.default_cfg(up=3.0))):
        try:
            res = run_cfg(name, cfg, log)
            lv, bv = label(res)
            res['label'] = lv
            variants[name] = res
            log('  %s -> %s%s' % (name, lv, '' if bv is None else ' (M_t %.3f)' % bv['Mt']))
        except Exception as e:
            variants[name] = dict(error=repr(e))
            log('  %s -> ERROR %r' % (name, e))
    out['variants'] = variants
    out['V-SC'] = [dict(n=r['n'], Mt_sc=r['Mt_sc']) for r in prim['roots']]
    (S.ROOT / 'results' / ('tsc_run_run%d.json' % args.run)).write_text(json.dumps(out, indent=1, default=float),
                                                                       encoding='utf-8', newline='\n')
    log('written: %s' % outp)
    fh.close()


if __name__ == '__main__':
    main()
