"""Referee B, run 1: the released points of (1, 1, 0.95) [FS095] and (1, 0.95, 1) [AS095].
 1. FS095 at the stored released solution: residuals, light-state check, full record with flags and (iv).
 2. AS095 at the stored released solution: the same (the N4 failure).
 3. AS095 at intermediate t84 (stored steps 1.415, 1.212) and at own solves t84 = 1.44, 1.30 and the rule's t84 = 1:
    M_h and (iv) directly, to test the two-point linear interpolation of (iv) in t84.
py -3.11 -B refb_main.py"""
import json, sys, time
import refb_common as C

log = C.mklog('refb_main_log.txt')
OUT = {}


def save():
    C.dump('refb_main.json', OUT)


def at(name, tag, x4, do_record=True):
    spec = C.SPEC[name]
    o = dict(x4=[float(q) for q in x4])
    o['resid'] = C.resid(spec, x4)
    lt = C.light(spec, x4)
    lt.pop('c_m', None)
    o['light'] = lt
    log(f"{tag}: resid (y, s, RG, E - E_Hb) {o['resid']}; E_ud {None if o['resid'] is None else o['resid'][3] + C.W.E_TGT}")
    log(f"{tag}: light_fit h overlap with M4 eigenvectors {lt['overlap_h_with_eigvecs']} (flipped up-down sign: "
        f"{lt['overlap_flipped_h_with_eigvecs']}); eig {lt['eig']}; gap {lt['gap']}; tb {lt['tb']}; s_fit {lt['s_fit']}")
    if do_record:
        o['record'] = C.record(spec, x4, log, tag)
    OUT[tag] = o; save()
    return o


def main():
    C.start(log)
    S = C.SQO
    fs = json.loads((S / 'release_FS095.json').read_text(encoding='utf-8'))
    as_ = json.loads((S / 'release_AS095.json').read_text(encoding='utf-8'))
    # 0. H_b itself (control of this path): residuals only + record
    at('HB', 'HB', C.W.X_HB)
    # 1. FS095 released
    r = fs['released']
    at('FS095', 'FS095_released', (r['a'], r['y'], r['s'], r['t84']))
    # 2. AS095 released
    r = as_['released']
    at('AS095', 'AS095_released', (r['a'], r['y'], r['s'], r['t84']))
    # 3. AS095 at the stored intermediate steps
    for q in as_['steps'][:2]:
        at('AS095', 'AS095_step_t84_%.3f' % q['t84'], (q['a'], q['y'], q['s'], q['t84']))
    # own solves at other t84 (continuation from the nearest stored step)
    st = {q['t84']: (q['a'], q['y'], q['s']) for q in as_['steps']}
    x1415 = st[max(st)]
    for t84, x0 in ((1.44, x1415), (1.30, x1415)):
        t1 = time.time()
        xs, ok, rr, nfev = C.solve3(C.SPEC['AS095'], t84, x0)
        log(f'AS095 own solve t84 {t84}: a {xs[0]:.8f} y {xs[1]:.8f} s {xs[2]:.8f} ok {ok} resid {rr} [nfev {nfev}; {time.time() - t1:.0f} s]')
        if ok:
            at('AS095', 'AS095_own_t84_%.3f' % t84, (xs[0], xs[1], xs[2], t84))
    # the rule's own direction t84 = 1 at each point (the benchmark's rule re-applied, no knob)
    r = as_['released']
    xs, ok, rr, nfev = C.solve3(C.SPEC['AS095'], 1.0, (r['a'], r['y'], r['s']))
    log(f'AS095 rule t84 1: a {xs[0]:.8f} y {xs[1]:.8f} s {xs[2]:.8f} ok {ok} resid {rr} [nfev {nfev}]')
    if ok:
        at('AS095', 'AS095_rule_t84_1', (xs[0], xs[1], xs[2], 1.0))
    log('=== refb_main done')


if __name__ == '__main__':
    try:
        main()
    except Exception as e:                                # noqa: BLE001
        import traceback
        OUT['ERROR'] = dict(error=repr(e), traceback=traceback.format_exc()); save()
        log('ERROR', repr(e)); log(OUT['ERROR']['traceback'])
