"""Post-run diagnostic P2 (BD_FROZEN.txt, defined before it was run): m_glob(kappa), the smallest declared bidoublet
mass at which the D5 point of case (b) is locally stable and GLOBAL against the frozen arena set plus P1's starts.
It also runs P1 at every kappa whose state it loads or recomputes (unless p1_valley.json already holds that kappa).
Scan mphi^2 = m_sc 2^j while <= m_top, then geometric bisection to a ratio of 1.05. Reported, not deciding.
Usage: python p2_glob.py <kappa>[,<kappa>...] [run json]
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
import p1_valley as P1  # noqa: E402

OUTJ = HERE/os.environ.get('P2_OUT', 'p2_glob.json')     # a second stream writes its own file
log = P1.log
key = P1.key


def glob_point(L, Y, g, t, Y0, u, mp, ker, extra):
    p = BC.d5_point(L, Y, g, t, Y0, u, mp, ker, False)
    row = dict(mphi2=mp, local=p['label'], rho=p['radial'].get('rho_eq'), depth=p.get('depth'),
               induced_term=p.get('induced_term'), phi_min=p.get('phi_min'), H_neg=p.get('H_neg'),
               fermion_max=(p.get('scales') or {}).get('fermion_max'))
    if p['label'] != 'LOCAL':
        row['GLOBAL'] = False
        return row
    mm = mp*np.asarray(u, float)
    pot = BC.Pot80(L, Y, g, t, Y0, M2=BC.M2_of(mm))
    x = p['radial']['s']*BC.ND5
    V = p['radial']['V']
    ar = BC.arena80(pot, BC.arena_starts(x, ker) + list(extra), V, lambda x_, c_: c_['D5_orbit80'], abs(V - pot.V0), Y0)
    row.update(GLOBAL=ar['GLOBAL'], n=ar['n'], n_orbit=ar['n_orbit'], n_bad=ar['n_bad'],
               worst_bad=(None if ar['worst_bad'] is None else dict(dV_rel=ar['worst_bad']['dV_rel'],
                                                                   label=BC.vacuum_label(ar['worst_bad']['cls']),
                                                                   phi_share=ar['worst_bad']['cls']['phi_share'],
                                                                   norm=ar['worst_bad']['cls']['norm'])))
    return row


if __name__ == '__main__':
    KAPS = [float(x) for x in sys.argv[1].split(',')]
    RUNJ = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE/'bd_run1.json'
    RUN = json.loads(RUNJ.read_text(encoding='utf-8'))
    for kap in KAPS:
        r = RUN['T2'][key(kap)]
        b = r['b']
        if 'm_sc' not in b:
            log(f'kappa {kap}: no self-consistent threshold ({b.get("reason")}); skipped')
            continue
        lam, Y, g, u, t, how = P1.state_at_tD5(kap, b['t_D5'])
        log(f"kappa {kap}: state at t_D5 = {t:.10f} ({how}; stored {b['t_D5']:.10f})")
        E = BC.setup()
        Y0, ker = E['Y0'], E['ker']
        del E
        L = BC.Lsparse(lam)
        del lam
        p1j = json.loads(P1.OUTJ.read_text(encoding='utf-8')) if P1.OUTJ.exists() else {}
        if key(kap) not in p1j:
            log(f'kappa {kap}: P1')
            P1.run_p1(kap, r, L, Y, g, t, u, Y0, ker, how)
        mu = float(np.exp(t))
        extra = P1.p1_starts(r['a'], ker, mu)
        m_sc, m_top = b['m_sc'], b['window'][1]
        scan = []
        m_fail, m_pass = None, None
        mp = m_sc
        while mp <= m_top*(1 + 1e-12):
            row = glob_point(L, Y, g, t, Y0, u, mp, ker, extra)
            scan.append(row)
            log(f"  scan mphi2 {mp:.4e} ({mp/m_sc:.2f} m_sc): local {row['local']} GLOBAL {row['GLOBAL']} rho {row['rho']} "
                f"bad {row.get('n_bad')} worst {row.get('worst_bad')}")
            if row['GLOBAL']:
                m_pass = mp
                break
            if row['local'] == 'NO-GW-b':
                break
            m_fail = mp
            mp *= 2
        bis = []
        if m_pass is not None and m_fail is not None:
            while m_pass/m_fail > 1.05:
                mid = (m_pass*m_fail)**0.5
                row = glob_point(L, Y, g, t, Y0, u, mid, ker, extra)
                bis.append(row)
                log(f"  bisect mphi2 {mid:.4e} ({mid/m_sc:.3f} m_sc): local {row['local']} GLOBAL {row['GLOBAL']} bad "
                    f"{row.get('n_bad')}")
                if row['GLOBAL']:
                    m_pass = mid
                else:
                    m_fail = mid
        res = dict(t_D5=t, state=how, m_th=b['m_th'], m_sc=m_sc, m_top=m_top, scan=scan, bisection=bis,
                   m_glob=m_pass, m_glob_bracket=[m_fail, m_pass],
                   m_glob_over_m_sc=(None if m_pass is None else m_pass/m_sc),
                   m_glob_over_m_th=(None if m_pass is None else m_pass/b['m_th']),
                   label=('WINDOW' if m_pass is not None else 'NO-WINDOW'))
        if m_pass is not None:
            res['at_m_glob'] = glob_point(L, Y, g, t, Y0, u, m_pass, ker, extra)
        out = json.loads(OUTJ.read_text(encoding='utf-8')) if OUTJ.exists() else {}
        out[key(kap)] = res
        OUTJ.write_text(json.dumps(BC.jsonable(out), indent=1), encoding='utf-8')
        log(f"kappa {kap}: P2 {res['label']} m_glob {m_pass} ({res['m_glob_over_m_sc']} m_sc, {res['m_glob_over_m_th']} m_th); "
            f"bracket {res['m_glob_bracket']}")
        del L
    log('done')
