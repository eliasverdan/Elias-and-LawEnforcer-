"""End-to-end vacuum test: additions after run 1 (E2E_FROZEN.txt A1, A2; reported, not deciding).

Usage: python e2e_add.py A1 <run_id>   (bisect the D7 islands of R, M1, A from e2e_run1.json)
       python e2e_add.py A2 <run_id>   (piece decomposition on R's D5 ray at kappa = 1.03, 1.07)
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import e2e_common as EC  # noqa: E402
import e2e_run as ER  # noqa: E402


def islands(scan):
    ks = sorted(float(k) for k in scan)
    st = [scan[str(k)]['D7'] for k in ks]
    out = []
    i = 0
    while i < len(ks):
        if st[i]:
            j = i
            while j + 1 < len(ks) and st[j + 1]:
                j += 1
            out.append((i, j))
            i = j + 1
        else:
            i += 1
    return ks, st, out


def run_A1(run_id):
    from concurrent.futures import ProcessPoolExecutor
    src = json.loads((HERE/'e2e_run1.json').read_text(encoding='utf-8'))
    OUT = {'source': 'e2e_run1.json', 'islands': {}}
    JS = HERE/f'e2e_addA1_run{run_id}.json'
    results = {}
    for cfg in ('R', 'M1', 'A'):
        scan = src['scan'][f'{cfg}|main']
        results[cfg] = {float(k): dict(D7=v['D7']) for k, v in scan.items()}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=10) as ex:
        for rnd in range(14):
            pending = []
            for cfg, rs in results.items():
                ks = sorted(rs)
                st = [rs[k]['D7'] for k in ks]
                for i in range(len(ks) - 1):
                    if st[i] != st[i + 1] and ks[i + 1] - ks[i] > ER.BISECT_TOL:
                        pending.append((cfg, round((ks[i] + ks[i + 1])/2, 6), True, True, 'A1'))
            if not pending:
                break
            print(f'--- A1 round {rnd + 1}: {len(pending)} points', flush=True)
            for res in ex.map(ER.decide, pending):
                results[res['cfg']][res['kappa']] = dict(D7=res['D7'], tune=res.get('tune'), best_nonD5=res.get('best_nonD5'),
                                                        n_bad=res.get('n_bad'))
                print(ER.summarise(res) + f'  [elapsed {round(time.time() - t0)} s]', flush=True)
    for cfg, rs in results.items():
        ks = sorted(rs)
        st = [rs[k]['D7'] for k in ks]
        isl = []
        i = 0
        while i < len(ks):
            if st[i]:
                j = i
                while j + 1 < len(ks) and st[j + 1]:
                    j += 1
                isl.append(dict(kappa_low=ks[i], kappa_high=ks[j], width=ks[j] - ks[i],
                                open_below=ks[i - 1] if i > 0 else None, open_above=ks[j + 1] if j + 1 < len(ks) else None,
                                below=rs[ks[i - 1]].get('best_nonD5') if i > 0 else None,
                                above=rs[ks[j + 1]].get('best_nonD5') if j + 1 < len(ks) else None))
                i = j + 1
            else:
                i += 1
        OUT['islands'][cfg] = isl
        for it in isl:
            print(f"A1 {cfg}: D7 on [{it['kappa_low']:.5f}, {it['kappa_high']:.5f}] (width {it['width']:.5f}); "
                  f"fails at {it['open_below']} below and {it['open_above']} above", flush=True)
            for side in ('below', 'above'):
                b_ = it[side]
                if b_:
                    print(f"     {side}: start {b_['start']}, dV/|V_D5| {b_['dV_rel']:+.3e}, rank1 {b_['cls']['rank_one']}, "
                          f"sigma {b_['cls']['sigma_ratios']}, colour {b_['cls']['colour_marg']}, weak {b_['cls']['weak_marg']}, "
                          f"sextet {b_['cls']['sextet_frac']:.3f}", flush=True)
    JS.write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')


def run_A2(run_id):
    cp = EC.cfg_params('R')
    r = cp['r_w']
    OUT = {}
    JS = HERE/f'e2e_addA2_run{run_id}.json'
    for kap in (1.03, 1.07):
        tu = ER.tune_m0(cp, kap)
        m_tree = -(2/EC.B)*(1 - 7*kap/8)*r*r
        for label, m0 in (('tuned', tu['m0sq']), ('tree', m_tree)):
            h = 1e-4*r

            def P(rr):
                return EC.pieces(rr*EC.QD5, m0, kap, cp)
            p0, pp, pm = P(r), P(r + h), P(r - h)
            d1 = {k: (pp[k] - pm[k])/(2*h) for k in p0 if k != 'wall'}
            d2 = {k: (pp[k] - 2*p0[k] + pm[k])/h**2 for k in p0 if k != 'wall'}
            Hs = EC.hess_tree(r*EC.QD5, m0, kap)
            ev = np.linalg.eigvalsh(Hs)
            row = dict(m0sq=m0, V=p0, dVdr=d1, d2Vdr2=d2, sum_dVdr=sum(d1.values()), sum_d2=sum(d2.values()),
                       hloop_spectrum=dict(min=float(ev.min()), max=float(ev.max()), n_negative=int(np.sum(ev < -1e-12)),
                                           n_zero=int(np.sum(np.abs(ev) <= 1e-12)), quartiles=np.percentile(ev, [25, 50, 75]).tolist()))
            OUT[f'{kap}|{label}'] = row
            print(f"A2 R k={kap} m0^2 {label} = {m0:.4e}: dV/dr " + ', '.join(f'{k} {v:+.3e}' for k, v in d1.items())
                  + f" | sum {row['sum_dVdr']:+.3e}", flush=True)
            print(f"     d2V/dr2 " + ', '.join(f'{k} {v:+.3e}' for k, v in d2.items()) + f" | sum {row['sum_d2']:+.3e}", flush=True)
            print(f"     tree-Hessian spectrum at D5: min {ev.min():.3e}, max {ev.max():.3e}, negative {row['hloop_spectrum']['n_negative']}, "
                  f"zero {row['hloop_spectrum']['n_zero']}, quartiles {np.round(row['hloop_spectrum']['quartiles'], 6).tolist()}", flush=True)
        # the loop force at the tree vacuum, as an m0^2 shift
        rowt = OUT[f'{kap}|tree']
        loop_force = sum(v for k, v in rowt['dVdr'].items() if k != 'tree')
        OUT[f'{kap}|shift_estimate'] = dict(loop_force_at_tree=loop_force, dm0_first_order=-loop_force/(2*r),
                                            hloop_share=rowt['dVdr']['hloop']/loop_force if loop_force else None)
        print(f"     loop force at the tree vacuum {loop_force:+.3e} -> first-order m0^2 shift {-loop_force/(2*r):+.3e} "
              f"(H-loop share {OUT[f'{kap}|shift_estimate']['hloop_share']:.2f}); tuned shift {tu['m0sq'] - m_tree:+.3e}", flush=True)
    JS.write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')


if __name__ == '__main__':
    which = sys.argv[1]
    rid = sys.argv[2] if len(sys.argv) > 2 else '1'
    if which == 'A1':
        run_A1(rid)
    elif which == 'A2':
        run_A2(rid)
    else:
        raise SystemExit('A1 or A2')
