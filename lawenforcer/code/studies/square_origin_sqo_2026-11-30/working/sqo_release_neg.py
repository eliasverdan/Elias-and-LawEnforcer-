"""Scoping SQO, computation 6b: the sAF = 0.95 point of sqo_release.py again, with the b84 factor t84 allowed to go
NEGATIVE.  sqo_release.py found M_h -> 128.10 GeV as t84 -> 0+ (the lever saturates above H_b's 124.95).  Here the
search continues through zero from its last solved step.  Same equations, same pipeline at the end.
Also evaluates the flags at the last positive step (t84 = 0.003, M_h 128.10: inside the window's upper edge 128.2).
py -3.11 -B working/sqo_release_neg.py"""
import sys, json, time, pathlib, traceback
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sqo_release as SR                              # noqa: E402 (no driver runs at import)
W = SR.W; PM = SR.PM
NAME = 'AF095'
spec, _ = SR.POINTS[NAME]


def finish(tag, x4, log, out):
    fb = W.boundary(spec, x4)
    rec, flags = W.record_flags(spec, fb)
    lo = rec.get('lowE') or {}
    E_ud = float(lo['E'][0][1]) if lo.get('E') else None
    o = dict(t84=x4[3], a=x4[0], y=x4[1], s=x4[2], Mh_dK1=rec.get('Mh_dK1'), k=rec.get('MWR_over_mR'), flags=flags,
             E_ud=E_ud, E_rel_to_Hb=(None if E_ud is None else E_ud / W.E_TGT - 1.0))
    log(f"{tag}: M_h {o['Mh_dK1']} k {o['k']} E_ud {E_ud} ({None if E_ud is None else 100 * (E_ud / W.E_TGT - 1):+.1f} % from H_b) flags {flags}")
    bad = [k for k in ('F', 'N1', 'N2_hess', 'N3', 'N4', 'parity_ok') if not flags.get(k)]
    if bad:
        o['label'] = 'FAILS-' + '+'.join(bad)
    else:
        m = W.margin(fb); o['standing'] = W.standing(m)
        log(f"{tag}: standing {o['standing']['STANDING']} margin {o['standing']['margin']:+.4f} at {o['standing']['margin_at']}")
        od = W.order(fb, 'R', log_rows=False)
        o['order'] = dict(n_run=od['n_run'], OR=od['OR'], lowest_nonD5=od['lowest_nonD5'], V_D5=od['V_D5'])
        log(f"{tag}: ORDER OR {od['OR']} lowest non-D5 {od['lowest_nonD5']}")
        o['label'] = 'FAILS-OR' if not od['OR'] else ('WORKS-STANDING' if o['standing']['STANDING'] else 'WORKS-FLAGS')
    log(f'=== {tag}: {o["label"]}')
    out[tag] = o


def main():
    lf = open(HERE / 'release_AF095neg_log.txt', 'a', encoding='utf-8')

    def log(*a):
        s = time.strftime('%H:%M:%S', time.gmtime()) + ' ' + ' '.join(str(q) for q in a)
        print(s, flush=True); lf.write(s + '\n'); lf.flush()
    W.log = log; PM.log = log
    out = dict(name='AF095neg', spec=list(spec), target_Mh=W.MH_HB)
    W.load_engine(); PM.CUR_LN = 1.0; W.setting()
    prev = json.loads((HERE / 'release_AF095.json').read_text(encoding='utf-8'))
    st = [q for q in prev['steps'] if q.get('Mh_dK1') is not None]
    last = st[-1]; x = (last['a'], last['y'], last['s'])
    pts = [(st[-2]['t84'], st[-2]['Mh_dK1'], (st[-2]['a'], st[-2]['y'], st[-2]['s'])), (last['t84'], last['Mh_dK1'], x)]
    log(f"start from t84 {last['t84']:.6f} M_h {last['Mh_dK1']:.4f}")
    done = None; tB = -0.1; steps = []
    for it in range(9):
        xs, ok, dE, nfev = SR.solve3(spec, tB, pts[-1][2])
        if not ok:
            log(f'  t84 {tB:.6f}: the three-equation fit did not close; step halved')
            steps.append(dict(t84=tB, fit=False)); tB = 0.5 * (tB + pts[-1][0]); continue
        mB, kB = SR.mh_of(spec, (xs[0], xs[1], xs[2], tB))
        log(f'  t84 {tB:.6f}: a {xs[0]:.8f} y {xs[1]:.8f} s {xs[2]:.8f} -> M_h {mB} k {kB} E_ud - E_Hb {dE:+.6e} [nfev {nfev}]')
        steps.append(dict(t84=tB, a=xs[0], y=xs[1], s=xs[2], Mh_dK1=mB, k=kB, dE=dE))
        if mB is None:
            tB = 0.5 * (tB + pts[-1][0]); continue
        pts.append((tB, mB, xs))
        if abs(mB - W.MH_HB) <= SR.MH_TOL:
            done = (xs[0], xs[1], xs[2], tB); break
        (ta, ma, _), (tb_, mb, _) = pts[-2], pts[-1]
        if abs(mb - ma) < 1e-9:
            break
        tn = tb_ + (W.MH_HB - mb) * (tb_ - ta) / (mb - ma)
        tn = max(min(tn, tb_ + 0.6), tb_ - 0.6)                         # steps of at most 0.6 in t84
        tB = tn
    out['steps'] = steps
    if done is None:
        out['label'] = 'NO-RELEASE-SOLUTION (negative side)'; log(out['label'])
    else:
        finish('released_negative', done, log, out)
    finish('edge_t84_0.003', (x[0], x[1], x[2], last['t84']), log, out)
    return out


if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:                            # noqa: BLE001
        out = dict(label='ERROR', error=repr(e), traceback=traceback.format_exc()); print(out['traceback'], flush=True)
    out['utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    (HERE / 'release_AF095neg.json').write_text(json.dumps(W.C4.clean(out), indent=1, default=float), encoding='utf-8')
