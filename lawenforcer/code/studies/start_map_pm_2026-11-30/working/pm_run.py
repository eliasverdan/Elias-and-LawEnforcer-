"""Test PM driver (../PROTOCOL_PM.txt): Test WR's point pipeline with the start's remaining numbers freed.
A point is spec = (lambda_N, pF, pS, sAF, sAS, sFS); Test WR had (1, pF, pS, 1, 1, 1).

Test WR's machinery (N/weight_region_wr_2026-11-27/working/wr_lib.py) is imported read-only and two of its module
functions are replaced IN THIS PROCESS ONLY: pdict (to pass the portals) and setting (to keep lambda_N at the
point's value in margin3 and ORDER; wr_lib.setting resets it to 1). point() below is wr_run.point with the 6-spec.
Nothing outside this folder is written (wr_lib creates its own out/ directory if missing; it exists).

Usage: py -3.11 -B pm_run.py control            (before the freeze)
       py -3.11 -B pm_run.py worker LISTFILE     (needs FREEZE_PM.txt matching the protocol)
       py -3.11 -B pm_run.py clearlocks"""
import sys, os, json, time, pathlib, hashlib, traceback
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
sys.path.insert(0, str(NOTES / 'weight_region_wr_2026-11-27' / 'working'))
import wr_lib as W                      # noqa: E402 (read-only)
import numpy as np                      # noqa: E402
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
CODE = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
LIBH = hashlib.sha256(pathlib.Path(W.__file__).read_bytes()).hexdigest()
MARK = b'----- marker: everything above this line is frozen -----'
log = W.log
BASE6 = (1.0, 0.3, 0.9, 1.0, 1.0, 1.0)
CUR_LN = 1.0


def pdict6(spec):
    lA, pF, pS, sAF, sAS, sFS = spec
    return dict(pF=float(pF), q=float(pS) / float(pF), sAF=float(sAF), sAS=float(sAS), sFS=float(sFS))


def setting6():
    W.EN.restore_setting(); W.EN.set_majorana(W.F_IN); W.HE.LB = W.LB_B; W.HE.LN = float(CUR_LN)


W.pdict = pdict6
W.setting = setting6


def prefix():
    w = HERE.parent / 'FREEZE_PM.txt'; pr = HERE.parent / 'PROTOCOL_PM.txt'
    if not (w.exists() and pr.exists()):
        return None
    b = pr.read_bytes(); h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
    assert h in w.read_text(encoding='utf-8'), 'PROTOCOL_PM changed after the freeze'
    return h


def dump(f, obj):
    tmp = f.with_suffix('.tmp')
    tmp.write_text(json.dumps(W.C4.clean(obj), indent=1, default=float), encoding='utf-8', newline='\n')
    os.replace(tmp, f)


FLAG_ORDER = ('F', 'N1', 'N2_hess', 'N3', 'N4', 'parity_ok', 'E_held')


def point(name, spec, tags, pre):
    global CUR_LN
    spec = tuple(float(q) for q in spec)
    t0 = time.time()
    out = dict(name=name, spec=list(spec), tags=list(tags), prefix=pre, utc=W.C4.utc(), code=CODE, lib=LIBH,
               E_target=W.E_TGT, timing={})
    try:
        CUR_LN = 1.0; W.setting()
        sol, path = W.cont_solve(spec, spec0=BASE6, x0=W.X_HB)
        out['continuation'] = path; out['timing']['solve'] = round(time.time() - t0, 1)
        if sol is None:
            out.update(label='NO-FIT', reason='no solution with the mixing held (continuation exhausted)')
            return out
        out['solve'] = sol
        CUR_LN = spec[0]
        fb = W.boundary(spec, (sol['a'], sol['y'], sol['s'], sol['t84']))
        t1 = time.time()
        rec, flags = W.record_flags(spec, fb)
        out['timing']['record'] = round(time.time() - t1, 1)
        lo = rec.get('lowE') or {}
        E_ud = float(lo['E'][0][1]) if lo.get('E') else None
        flags['E_held'] = bool(E_ud is not None and abs(E_ud - W.E_TGT) <= 1e-9)
        out.update(boundary=dict(a=fb['a'], y=fb['y'], s=fb['s'], t84=fb['t84']),
                   Mh_dK1=rec.get('Mh_dK1'), Mh=rec.get('Mh'), k=rec.get('MWR_over_mR'),
                   iv=(rec.get('iv_full') or {}).get('CW'), tb=lo.get('tb'), E_ud=E_ud,
                   long_lived=rec.get('N3_longlived'), hess=rec.get('hess'),
                   Lh_min=(rec.get('base') or {}).get('Lh_min'), adm=bool(rec.get('adm')))
        out['flags'] = flags
        log(f"{name}: M_h(dK1) {out['Mh_dK1']} k {out['k']} iv {out['iv']} flags {flags}")
        if out['Mh_dK1'] is not None:
            out['dMh_vs_Hb'] = float(out['Mh_dK1'] - W.MH_HB)
        bad = [k for k in FLAG_ORDER if not flags.get(k)]
        if bad:
            out['label'] = 'FAILS-' + '+'.join(bad)
            return out
        t1 = time.time()
        m = W.margin(fb)
        out['standing'] = W.standing(m)
        out['timing']['margin'] = round(time.time() - t1, 1)
        log(f"{name}: standing {out['standing']['STANDING']} margin {out['standing']['margin']:+.4f} at "
            f"{out['standing']['margin_at']}")
        t1 = time.time()
        o = W.order(fb, 'R', log_rows=False)
        out['order'] = dict(n_run=o['n_run'], n_starts=o['n_starts'], OR=o['OR'], lowest_nonD5=o['lowest_nonD5'],
                            V_D5=o['V_D5'])
        flags['OR'] = bool(o['OR'])
        out['timing']['order'] = round(time.time() - t1, 1)
        log(f"{name}: ORDER ({o['n_run']} of {o['n_starts']} starts) OR {o['OR']} lowest non-D5 {o['lowest_nonD5']}")
        if not o['OR']:
            out['label'] = 'FAILS-OR'
            return out
        out['label'] = 'WORKS-STANDING' if out['standing']['STANDING'] else 'WORKS-FLAGS'
        return out
    finally:
        CUR_LN = 1.0; W.setting()
        out['sec'] = round(time.time() - t0, 1)


def control():
    f = OUT / 'CTRL_PM.json'
    if f.exists():
        log('CTRL_PM.json exists'); return
    global CUR_LN
    t0 = time.time(); W.load_engine()
    out = dict(code=CODE, lib=LIBH, load_sec=round(time.time() - t0, 1))
    r0 = W.res4(BASE6, W.X_HB)
    fb = W.boundary(BASE6, W.X_HB)
    rec, flags = W.record_flags(BASE6, fb)
    out['resid_at_Hb'] = [float(q) for q in r0]
    out['Mh_dK1'] = rec['Mh_dK1']; out['dMh'] = abs(rec['Mh_dK1'] - W.MH_HB)
    out['dk'] = abs(rec['MWR_over_mR'] - float(W.HB_FINAL['MWR_over_mR'])); out['flags'] = flags
    # lambda_N actually reaches margin3 and ORDER: the GW scale at lambda_N = 2 differs from lambda_N = 1 through
    # all_starts (which calls setting()), with the same boundary numbers
    CUR_LN = 1.0; r1, _ = W.all_starts(fb)
    CUR_LN = 2.0; r2, _ = W.all_starts(fb)
    CUR_LN = 1.0; W.setting()
    out['mu_e_LN1'] = float(r1['gw']['mu_e']) if r1.get('gw') else None
    out['mu_e_LN2'] = float(r2['gw']['mu_e']) if r2.get('gw') else None
    # the portals reach the boundary vector
    c1 = np.asarray(W.E4.c0_of(W.R, fb)); fb2 = W.boundary((1.0, 0.3, 0.9, 0.9, 1.0, 1.0), W.X_HB)
    c2 = np.asarray(W.E4.c0_of(W.R, fb2))
    out['dc0_from_sAF'] = float(np.abs(c1 - c2).max())
    out['PASS'] = bool(np.abs(r0).max() <= 1e-8 and out['dMh'] <= 1e-6 and out['dk'] <= 1e-9
                       and all(flags.values()) and out['mu_e_LN1'] != out['mu_e_LN2'] and out['dc0_from_sAF'] > 1e-6)
    out['sec'] = round(time.time() - t0, 1)
    dump(f, out)
    log(f'=== CTRL_PM: {out}')


def worker(listfile):
    pre = prefix()
    assert pre is not None, 'grid points need the freeze witness (FREEZE_PM.txt)'
    pts = json.loads((HERE / listfile).read_text(encoding='utf-8'))
    W.load_engine()
    log(f'worker pid {os.getpid()} on {listfile}: {len(pts)} points; engine loaded')
    for nm, spec, tags in pts:
        f = OUT / f'PM_{nm}.json'; lk = OUT / f'PM_{nm}.lock'
        if f.exists():
            continue
        try:
            fd = os.open(str(lk), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(fd, f'{os.getpid()} {W.C4.utc()}\n'.encode()); os.close(fd)
        except FileExistsError:
            continue
        log(f'--- {nm} spec {spec} tags {tags} start')
        try:
            out = point(nm, spec, tags, pre)
        except Exception as e:
            out = dict(name=nm, spec=spec, tags=tags, label='ERROR', error=repr(e), traceback=traceback.format_exc())
            log('ERROR', repr(e)); log(out['traceback'])
        dump(f, out)
        try:
            lk.unlink()
        except FileNotFoundError:
            pass
        log(f"=== {nm}: {out.get('label')} M_h(dK1) {out.get('Mh_dK1')} k {out.get('k')} timing {out.get('timing')} "
            f"[{out.get('sec')} s]")
    log('worker done')


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'control':
        control()
    elif cmd == 'worker':
        worker(sys.argv[2])
    elif cmd == 'clearlocks':
        for lk in OUT.glob('PM_*.lock'):
            if not (OUT / (lk.stem + '.json')).exists():
                lk.unlink()
