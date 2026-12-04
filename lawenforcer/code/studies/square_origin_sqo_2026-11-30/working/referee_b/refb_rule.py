"""Referee B, run 3: the third statement of the PQ sector at the off-square points, for completeness: the benchmark's
own rule direction re-applied (t84 = 1, no knob; the three-equation fit alone). M_h(dK1) through EN.record without
(iv) (as sqo_release.mh_of) at FS095 and AF095 (AS095 at t84 = 1 is in refb_main.py with the full record).
py -3.11 -B refb_rule.py"""
import json, time
import refb_common as C

log = C.mklog('refb_rule_log.txt')
OUT = {}
W = C.W; HE = C.HE; EN = C.EN


def mh(spec, x4):
    HE.LN = float(spec[0]); HE.LB = W.LB_B
    fb = W.boundary(spec, x4)
    rec = EN.record(W.R, W.E4.c0_of(W.R, fb), W.SIG, fb['y'], fb['s'], do_order=False, do_iv=False, do_t2=False)
    return rec.get('Mh_dK1'), rec.get('MWR_over_mR')


def main():
    C.start(log)
    S = C.SQO
    for name, f in (('FS095', 'release_FS095.json'), ('AF095', 'release_AF095.json')):
        d = json.loads((S / f).read_text(encoding='utf-8'))
        st = sorted(d['steps'], key=lambda q: abs(q['t84'] - 1.0))[0]      # the stored step nearest t84 = 1
        t1 = time.time()
        xs, ok, rr, nfev = C.solve3(C.SPEC[name], 1.0, (st['a'], st['y'], st['s']))
        log(f'{name} rule t84 1 (from stored step t84 {st["t84"]:.4f}): a {xs[0]:.8f} y {xs[1]:.8f} s {xs[2]:.8f} ok {ok} '
            f'resid {rr} [nfev {nfev}; {time.time() - t1:.0f} s]')
        o = dict(x=list(xs), ok=ok, resid=rr)
        if ok:
            lt = C.light(C.SPEC[name], (xs[0], xs[1], xs[2], 1.0)); lt.pop('c_m', None)
            m, k = mh(C.SPEC[name], (xs[0], xs[1], xs[2], 1.0))
            o.update(Mh_dK1=m, k=k, E_ud=rr[3] + W.E_TGT, E_rel_to_Hb=(rr[3] + W.E_TGT) / W.E_TGT - 1.0,
                     overlap=lt['overlap_h_with_eigvecs'][0], gap=lt['gap'])
            log(f"{name} rule t84 1: M_h(dK1) {m} k {k} E_ud {o['E_ud']} ({100 * o['E_rel_to_Hb']:+.1f} % from H_b) "
                f"h overlap {o['overlap']} gap {o['gap']}")
        OUT[name] = o; C.dump('refb_rule.json', OUT)
    log('=== refb_rule done')


if __name__ == '__main__':
    try:
        main()
    except Exception as e:                                # noqa: BLE001
        import traceback
        OUT['ERROR'] = dict(error=repr(e), traceback=traceback.format_exc()); C.dump('refb_rule.json', OUT)
        log('ERROR', repr(e)); log(OUT['ERROR']['traceback'])
