"""Post-run diagnostic P1 (BD_FROZEN.txt, defined before it was run): the large-field mixed valley at mu* in case (b).

At each case-(b) point (m_th and every ladder rung), extra L-BFGS-B minimisations of the frozen V_eff at mu* with the
same masses, from (i) case (a)'s vacuum x_vac at the same kappa, rescaled by 0.5, 0.7, 1, 1.4, 2, and (ii) the (D5,
light doublet) plane directions with phi shares 0.3, 0.4, 0.5, 0.6 at |x| = 10, 20, 40, 80 mu*. Reported, not deciding.
(The logic is that of dev/p1_valley_as_run_at_kappa_ref.py, which produced the kappa_ref entry; it is only split into
functions here so that p2_glob.py can reuse it.)
Usage: python p1_valley.py <kappa>[,<kappa>...] [run json]
"""
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '4')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bd_common as BC  # noqa: E402
import numpy as np  # noqa: E402

OUTJ = HERE/os.environ.get('P1_OUT', 'p1_valley.json')     # a second stream writes its own file
T0 = time.time()


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def key(k):
    return f'{k:.6f}'


def state_at_tD5(kap, stored_t):
    f = BC.SCR/f'bd_lam_tD5_{kap:.6f}.npz'
    if f.exists():
        Z = np.load(f)
        return Z['lam'], Z['Y'], Z['g'], Z['m'], float(Z['t']), 'saved'
    E = BC.setup()
    eng = E['eng']
    fl = BC.Flow80(E, kap)
    del E
    prev = None
    while True:
        Rd = BC.R80(BC.XD5, BC.Lsparse(fl.lam))
        if prev is not None and Rd <= 0:
            st = BC.crossing_D5(eng, prev, fl.t - prev[4], Rd)
            break
        prev = (fl.lam, fl.Y, fl.g, fl.m, fl.t, None, None, Rd)
        fl.step(BC.H_STEP)
    lam, Y, g, m, t, _, _ = st
    if abs(t - stored_t) > 1e-12:
        raise RuntimeError(f'recomputed t_D5 {t!r} != stored {stored_t!r}')
    return lam, Y, g, m, t, 'recomputed'


def p1_starts(a, ker, mu):
    starts = []
    if a.get('x_vac') is not None:
        xv = np.array(a['x_vac'])
        starts += [(f'xvac*{c}', c*xv) for c in (0.5, 0.7, 1.0, 1.4, 2.0)]
    e = np.concatenate([np.zeros(72), ker[:, 0]])
    for sh in (0.3, 0.4, 0.5, 0.6):
        for rr in (10, 20, 40, 80):
            starts.append((f'plane_sh{sh}_r{rr}', rr*mu*(np.sqrt(1 - sh)*BC.ND5 + np.sqrt(sh)*e)))
    return starts


def p1_point(L, Y, g, t, Y0, u, mp, starts, frozen):
    mu = float(np.exp(t))
    mm = mp*np.asarray(u, float)
    pot = BC.Pot80(L, Y, g, t, Y0, M2=BC.M2_of(mm))
    rd = BC.radial80(pot, BC.ND5, mu)
    xd = rd['s']*BC.ND5
    Vd = rd['V']
    sc = abs(Vd - pot.V0)
    rows = []
    for sn, x0 in starts:
        V, x, nit = BC.polish(pot, x0, sc, pot.V0)
        c = BC.classify80(x, Y0)
        rows.append(dict(start=sn, V=V, dV_rel=(V - Vd)/sc, nit=nit, D5_orbit80=c['D5_orbit80'], wall=c['wall'],
                         label=BC.vacuum_label(c), phi_share=c['phi_share'], norm=c['norm'], norm_over_mu=c['norm']/mu,
                         H=c['H']))
    bad = [x for x in rows if x['V'] < Vd - BC.GLOB_TOL*sc and ((not x['D5_orbit80']) or x['wall'])]
    best = min(rows, key=lambda x: x['V'])
    return dict(mphi2=mp, frozen_label=frozen, D5_rho=rd['rho_eq'], D5_V=Vd, D5_depth=Vd - pot.V0, D5_x=xd,
                p1='P1-NOT-GLOBAL' if bad else 'P1-GLOBAL', n_bad=len(bad), deepest=best, rows=rows)


def run_p1(kap, r, L, Y, g, t, u, Y0, ker, how):
    a, b = r['a'], r['b']
    mu = float(np.exp(t))
    starts = p1_starts(a, ker, mu)
    pts = [('m_th', b['m_th'], b['at_th']['label'])] + [(f"{rg['c']}m_sc", rg['mphi2'], rg['label'])
                                                         for rg in b.get('rungs', []) if 'radial' in rg]
    res = {}
    for name, mp, frozen in pts:
        pr = p1_point(L, Y, g, t, Y0, u, mp, starts, frozen)
        pr.pop('D5_x')
        res[name] = pr
        best = pr['deepest']
        log(f"  {name} (mphi2 {mp:.4e}, frozen {frozen}): D5 rho {pr['D5_rho']:.5e} depth {pr['D5_depth']:+.4e}; P1 "
            f"{pr['p1']} ({pr['n_bad']} bad); deepest {best['start']} dV/|depth| {best['dV_rel']:+.4e} {best['label']} "
            f"phi share {best['phi_share']:.4f} |x|/mu* {best['norm_over_mu']:.2f} wall {best['wall']}")
    out = json.loads(OUTJ.read_text(encoding='utf-8')) if OUTJ.exists() else {}
    out[key(kap)] = dict(t_D5=t, state=how, points=res)
    OUTJ.write_text(json.dumps(BC.jsonable(out), indent=1), encoding='utf-8')
    return res


if __name__ == '__main__':
    KAPS = [float(x) for x in sys.argv[1].split(',')]
    RUNJ = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE/'bd_run1.json'
    RUN = json.loads(RUNJ.read_text(encoding='utf-8'))
    for kap in KAPS:
        r = RUN['T2'][key(kap)]
        if 'm_th' not in r['b']:
            log(f'kappa {kap}: no case-(b) threshold; skipped')
            continue
        lam, Y, g, u, t, how = state_at_tD5(kap, r['b']['t_D5'])
        log(f"kappa {kap}: state at t_D5 = {t:.10f} ({how}; stored {r['b']['t_D5']:.10f})")
        E = BC.setup()
        Y0, ker = E['Y0'], E['ker']
        del E
        L = BC.Lsparse(lam)
        del lam
        run_p1(kap, r, L, Y, g, t, u, Y0, ker, how)
        del L
    log('done')
