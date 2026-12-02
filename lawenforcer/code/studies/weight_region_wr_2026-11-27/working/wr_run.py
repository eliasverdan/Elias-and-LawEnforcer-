"""Test WR driver (../PROTOCOL_WR.txt). Resumable: one JSON per point in out/ (WR_<name>.json); a point is claimed by
an exclusive lock file out/WR_<name>.lock, so several workers can share one list; a point whose JSON exists is
skipped. After an interruption run `clearlocks` (removes locks of points without a JSON), then restart the workers.

Usage: py -3.11 -B wr_run.py control C1|C2         (before the freeze; no witness needed)
       py -3.11 -B wr_run.py worker LISTFILE          (grid points; needs FREEZE_WR.txt matching the protocol)
       py -3.11 -B wr_run.py fullorder NAME [NAME..]  (the remaining ORDER starts at a finished point)
       py -3.11 -B wr_run.py clearlocks
LISTFILE: a JSON list of [name, pF, pS, tags] (grid_phase1.json etc., written by wr_grid.py)."""
import sys, os, json, time, pathlib, hashlib, traceback
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import wr_lib as W                      # noqa: E402
import numpy as np                      # noqa: E402
OUT = W.OUT
CODE = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
LIBH = hashlib.sha256((HERE / 'wr_lib.py').read_bytes()).hexdigest()
log = W.log


def dump(f, obj):
    tmp = f.with_suffix('.tmp')
    tmp.write_text(json.dumps(W.C4.clean(obj), indent=1, default=float), encoding='utf-8', newline='\n')
    os.replace(tmp, f)


def name_of(pF, pS):
    return 'f%04d_s%04d' % (round(pF * 1000), round(pS * 1000))


# ----------------------------------------------------------------------------------------------------- controls
def control(tag):
    f = OUT / f'CTRL_{tag}.json'
    if f.exists():
        log(f'{f.name} exists'); return
    t0 = time.time()
    W.load_engine()
    out = dict(name=tag, utc=W.C4.utc(), code=CODE, lib=LIBH, load_sec=round(time.time() - t0, 1), E_target=W.E_TGT)
    try:
        if tag == 'C1':
            # (a) the solve
            t1 = time.time()
            r0 = W.res4(W.BASE, W.X_HB)
            s_ = W.solve4_at(W.BASE, (1.1 * W.FIN['a'], W.FIN['y'], W.FIN['s'], 1.1))
            dev = [abs(s_['a'] - W.FIN['a']), abs(s_['y'] - W.FIN['y']), abs(s_['s'] - W.FIN['s']), abs(s_['t84'] - 1.0)]
            out['solve'] = dict(resid_at_Hb=[float(q) for q in r0], from_perturbed=s_, dev=dev,
                                PASS=bool(s_['ok'] and max(dev) <= 1e-7 and np.abs(r0).max() <= 1e-8),
                                sec=round(time.time() - t1, 1))
            log(f"C1 solve: resid at H_b {r0.tolist()}; from (1.1 a, y, s, 1.1): dev {dev} nfev {s_['nfev']} "
                f"[{out['solve']['sec']} s]")
            # (b) the record
            t1 = time.time()
            fb = W.boundary(W.BASE, W.X_HB)
            rec, flags = W.record_flags(W.BASE, fb)
            hf = W.HB_FINAL
            stored = {k: bool(hf.get(k)) for k in ('N1', 'N2_hess', 'N4', 'parity_ok')}
            stored['F'] = bool(hf.get('N3_selfcons')); stored['N3'] = bool(hf.get('N3'))
            out['record'] = dict(Mh_dK1=rec['Mh_dK1'], dMh=abs(rec['Mh_dK1'] - W.MH_HB),
                                 dk=abs(rec['MWR_over_mR'] - float(hf['MWR_over_mR'])),
                                 dE=abs(float(rec['lowE']['E'][0][1]) - W.E_TGT), flags=flags, flags_stored=stored,
                                 iv=(rec.get('iv_full') or {}).get('CW'), sec=round(time.time() - t1, 1))
            out['record']['PASS'] = bool(out['record']['dMh'] <= 1e-6 and out['record']['dk'] <= 1e-9
                                         and out['record']['dE'] <= 1e-12 and flags == stored)
            log(f"C1 record: {out['record']}")
            # (c) margin3
            t1 = time.time()
            m = W.margin(fb)
            st = W.standing(m)
            dV = {k: abs(m['V'][k]['Mh'] - W.M2H['V'][k]['Mh']) for k in ('V0', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'V7')}
            dS = [abs(a['Mh_B_mu'] - b['Mh_B_mu']) for a, b in zip(m['scale'], W.M2H['scale'])]
            out['margin'] = dict(standing=st, dV=dV, dScale=dS, sec=round(time.time() - t1, 1),
                                 PASS=bool(max(dV.values()) <= 1e-6 and max(dS) <= 1e-6
                                           and st['N3R'] == bool(W.M2H['N3R']) and st['STANDING']))
            log(f"C1 margin: max dV {max(dV.values()):.2e} max dScale {max(dS):.2e} standing {st['STANDING']} "
                f"margin {st['margin']:+.4f} at {st['margin_at']} [{out['margin']['sec']} s]")
            # (d) ORDER on the grid depth, against the stored rows
            t1 = time.time()
            d = np.load(W.BSOUT / 'S2H_H_b_order_in.npz', allow_pickle=True)
            r, starts = W.all_starts(fb)
            dstart = float(max(np.abs(np.asarray(s[2]) - d['starts'][i]).max() for i, s in enumerate(starts)))
            dce = float(np.abs(np.asarray(r['gw']['c_e']) - d['ce']).max())
            o = W.order(fb, 'R')
            stored_rows = {}
            for fn in ('S2H_H_b_order_part0of2.jsonl', 'S2H_H_b_order_part1of2.jsonl'):
                for ln in (W.BSOUT / fn).read_text(encoding='utf-8').splitlines():
                    if ln.strip():
                        q = json.loads(ln); stored_rows[q['i']] = q
            dv = [abs(z['value'] - stored_rows[z['i']]['value']) for z in o['rows']]
            same = all(z['isD5'] == stored_rows[z['i']]['isD5'] for z in o['rows'])
            out['order'] = dict(n_starts=len(starts), n_stored_starts=int(len(d['starts'])), dstart=dstart, dce=dce,
                                n_run=o['n_run'], max_dvalue=max(dv), same_D5=same, OR=o['OR'],
                                lowest_nonD5=o['lowest_nonD5'], sec=round(time.time() - t1, 1), rows=o['rows'],
                                PASS=bool(len(starts) == len(d['starts']) and dstart <= 1e-12 and dce <= 1e-12
                                          and max(dv) <= 1e-9 and same and o['OR']))
            log(f"C1 order: {len(starts)} starts (stored {len(d['starts'])}), dstart {dstart:.1e} dce {dce:.1e}, run "
                f"{o['n_run']}, max |dV| {max(dv):.2e}, same D5 {same}, OR {o['OR']}, lowest non-D5 {o['lowest_nonD5']} "
                f"[{out['order']['sec']} s]")
            out['PASS'] = bool(out['solve']['PASS'] and out['record']['PASS'] and out['margin']['PASS']
                               and out['order']['PASS'])
        elif tag == 'C2':
            # the continuation solve only (no record, no label) at two points that are not grid points: cost and
            # robustness of the path from H_b
            rows = []
            for spec in ((1.0, 0.12, 1.55), (1.0, 0.58, 0.52)):
                t1 = time.time()
                sol, path = W.cont_solve(spec)
                rows.append(dict(spec=spec, ok=sol is not None, sol=sol, n_steps=len(path),
                                 n_fail=sum(1 for q in path if q.get('fail')), sec=round(time.time() - t1, 1)))
                log(f"C2 {spec}: ok {sol is not None} steps {len(path)} [{rows[-1]['sec']} s]")
            out['rows'] = rows; out['PASS'] = True
    except Exception as e:
        out['PASS'] = False; out['error'] = repr(e); out['traceback'] = traceback.format_exc()
        log('ERROR', repr(e)); log(out['traceback'])
    finally:
        W.setting()
    out['sec'] = round(time.time() - t0, 1)
    out['provenance'] = W.provenance()
    dump(f, out)
    log(f"=== {tag}: PASS {out.get('PASS')} [{out['sec']} s]")


# ----------------------------------------------------------------------------------------------------- one point
FLAG_ORDER = ('F', 'N1', 'N2_hess', 'N3', 'N4', 'parity_ok', 'E_held')


def point(name, pF, pS, tags, pre):
    spec = (1.0, float(pF), float(pS))
    t0 = time.time()
    out = dict(name=name, pF=float(pF), pS=float(pS), tags=list(tags), prefix=pre, utc=W.C4.utc(), code=CODE,
               lib=LIBH, E_target=W.E_TGT, timing={})
    try:
        W.setting()
        sol, path = W.cont_solve(spec)
        out['continuation'] = path; out['timing']['solve'] = round(time.time() - t0, 1)
        if sol is None:
            out.update(label='NO-FIT', reason='no solution with the mixing held (continuation exhausted)')
            return out
        out['solve'] = sol
        fb = W.boundary(spec, (sol['a'], sol['y'], sol['s'], sol['t84']))
        t1 = time.time()
        rec, flags = W.record_flags(spec, fb)
        out['timing']['record'] = round(time.time() - t1, 1)
        lo = rec.get('lowE') or {}
        E_ud = float(lo['E'][0][1]) if lo.get('E') else None
        flags['E_held'] = bool(E_ud is not None and abs(E_ud - W.E_TGT) <= 1e-9)
        b = W.E4.bvec(fb)
        out.update(boundary=dict(a=fb['a'], y=fb['y'], s=fb['s'], t84=fb['t84']),
                   brief=W.BE.brief(dict(rec, mode='bsx', Lb=W.LB_B)) if rec.get('adm') else 'INADMISSIBLE',
                   b84_over_b86=float(b[84 - W.NN] / b[86 - W.NN]),
                   Mh_dK1=rec.get('Mh_dK1'), Mh=rec.get('Mh'), k=rec.get('MWR_over_mR'),
                   iv=(rec.get('iv_full') or {}).get('CW'), tb=lo.get('tb'), Enorm=lo.get('Enorm'), E_ud=E_ud,
                   long_lived=rec.get('N3_longlived'), hess=rec.get('hess'), hess_mirror=rec.get('hess_mirror'),
                   Lh_min=(rec.get('base') or {}).get('Lh_min'), second_doublet=rec.get('second_doublet'),
                   sextet=[q.get('M_over_MWR') for q in (rec.get('spectrum_mu_e') or {}).get('X', [])],
                   majorana_M=(rec.get('majorana') or {}).get('M'))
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
        out['margin'] = m; out['standing'] = W.standing(m)
        out['timing']['margin'] = round(time.time() - t1, 1)
        log(f"{name}: standing {out['standing']['STANDING']} (N3R {out['standing']['N3R']}, row in "
            f"{out['standing']['ROW_IN']}) margin {out['standing']['margin']:+.4f} at {out['standing']['margin_at']}")
        t1 = time.time()
        o = W.order(fb, 'R')
        out['order'] = o; flags['OR'] = bool(o['OR'])
        out['timing']['order'] = round(time.time() - t1, 1)
        log(f"{name}: ORDER ({o['n_run']} of {o['n_starts']} starts) OR {o['OR']} lowest non-D5 {o['lowest_nonD5']}")
        if not o['OR']:
            out['label'] = 'FAILS-OR'
            return out
        out['label'] = 'WORKS-STANDING' if out['standing']['STANDING'] else 'WORKS-FLAGS'
        out['thin'] = bool(abs(out['standing']['margin']) < 0.3)
        out['size_ok'] = bool(abs(out['dMh_vs_Hb']) <= 0.5)
        return out
    finally:
        W.setting()
        out['sec'] = round(time.time() - t0, 1)


def worker(listfile):
    pre = W.prefix()
    assert pre is not None, 'grid points need the freeze witness (FREEZE_WR.txt)'
    pts = json.loads((HERE / listfile).read_text(encoding='utf-8'))
    W.load_engine()
    log(f'worker pid {os.getpid()} on {listfile}: {len(pts)} points; engine loaded')
    for nm, pF, pS, tags in pts:
        f = OUT / f'WR_{nm}.json'; lk = OUT / f'WR_{nm}.lock'
        if f.exists():
            continue
        try:
            fd = os.open(str(lk), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(fd, f'{os.getpid()} {W.C4.utc()}\n'.encode()); os.close(fd)
        except FileExistsError:
            continue
        log(f'--- {nm} (pF {pF}, pS {pS}, tags {tags}) start')
        try:
            out = point(nm, pF, pS, tags, pre)
        except Exception as e:
            out = dict(name=nm, pF=pF, pS=pS, tags=tags, label='ERROR', error=repr(e), traceback=traceback.format_exc())
            log('ERROR', repr(e)); log(out['traceback'])
        out['provenance'] = W.provenance()
        dump(f, out)
        try:
            lk.unlink()
        except FileNotFoundError:
            pass
        log(f"=== {nm}: {out.get('label')} M_h(dK1) {out.get('Mh_dK1')} k {out.get('k')} timing {out.get('timing')} "
            f"[{out.get('sec')} s]")
    log('worker done')


def fullorder(names):
    pre = W.prefix()
    assert pre is not None
    W.load_engine()
    for nm in names:
        f = OUT / f'WRFULL_{nm}.json'
        if f.exists():
            continue
        d = json.loads((OUT / f'WR_{nm}.json').read_text(encoding='utf-8'))
        if d.get('label') not in ('WORKS-STANDING', 'WORKS-FLAGS'):
            log(f'{nm}: label {d.get("label")}: no full ORDER'); continue
        spec = (1.0, d['pF'], d['pS']); bd = d['boundary']
        fb = W.boundary(spec, (bd['a'], bd['y'], bd['s'], bd['t84']))
        t0 = time.time()
        done = {z['i'] for z in d['order']['rows']}
        n = d['order']['n_starts']
        o = W.order(fb, 'full', only=[i for i in range(n) if i not in done])
        rows = d['order']['rows'] + o['rows']
        vD5 = o['V_D5']; nd = [z for z in rows if not z['isD5']]
        low = min(rows, key=lambda z: z['value'])
        res = dict(name=nm, prefix=pre, code=CODE, lib=LIBH, n_rows=len(rows), n_starts=n,
                   OR_full=bool(low['isD5'] and all(z['value'] >= vD5 - 1e-9 for z in nd)),
                   lowest_nonD5=(min(z['value'] for z in nd) - vD5) if nd else None, rows_added=o['rows'],
                   sec=round(time.time() - t0, 1))
        dump(f, res)
        log(f"=== full ORDER {nm}: {len(rows)} starts, OR {res['OR_full']}, next minimum +{res['lowest_nonD5']} "
            f"[{res['sec']} s]")


def chain():
    """phase 1, phase 2, then (after every phase-1/2 point has its JSON) phase 3, generated once by wr_phase3.py."""
    worker('grid_phase1.json'); worker('grid_phase2.json')
    names = [p[0] for fn in ('grid_phase1.json', 'grid_phase2.json')
             for p in json.loads((HERE / fn).read_text(encoding='utf-8'))]
    while not all((OUT / f'WR_{n}.json').exists() for n in names):
        time.sleep(30)
    g3 = HERE / 'grid_phase3.json'
    try:
        fd = os.open(str(OUT / 'phase3_gen.lock'), os.O_CREAT | os.O_EXCL | os.O_WRONLY); os.close(fd)
        import subprocess
        subprocess.run([sys.executable, '-B', str(HERE / 'wr_phase3.py')], check=True)
    except FileExistsError:
        while not g3.exists():
            time.sleep(10)
        time.sleep(5)
    worker('grid_phase3.json')


def clearlocks():
    for lk in OUT.glob('WR_*.lock'):
        if not (OUT / (lk.stem + '.json')).exists():
            log(f'removing stale {lk.name}'); lk.unlink()


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'control':
        for t in sys.argv[2:]:
            control(t)
    elif cmd == 'worker':
        worker(sys.argv[2])
    elif cmd == 'chain':
        chain()
    elif cmd == 'fullorder':
        fullorder(sys.argv[2:])
    elif cmd == 'clearlocks':
        clearlocks()
