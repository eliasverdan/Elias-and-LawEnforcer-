"""GL-HR decisive run (protocol ../working/GLHR_PROTOCOL.txt s.3). Usage: python glhr_run.py k m [family]
Boundaries split round-robin over m workers; appends one JSON line per boundary to out/run_w<k>.jsonl."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhr_lib as RL
HASH = RL.assert_frozen()
G = RL.G; L = RL.L; gr = RL.gr

k, m = int(sys.argv[1]), int(sys.argv[2]); fam_only = sys.argv[3] if len(sys.argv) > 3 else None
ST = G.Setting(0.4, 'D'); LB = 1.5e15; LN = 1.0


def boundaries():
    out = []
    for rho in (0.01, 0.03, 0.1, 0.3, 1, 3, 10):
        for sb in (-0.5, -0.25, 0, 0.25, 0.5, 0.75, 1):
            out.append(('L0', dict(rho=rho, sb=sb)))
    for pF in (0.03, 0.1, 0.3, 1):
        for q in (0.3, 1, 3, 10):
            for sAF in (0.25, 0.5, 1):
                for sAS in (0, 1):
                    out.append(('L1', dict(pF=pF, q=q, sAF=sAF, sAS=sAS, sFS=1)))
            for sAS in (0, 1):
                out.append(('L1', dict(pF=pF, q=q, sAF=0.5, sAS=sAS, sFS=0)))
    return out


def c0_of(R, fam, p):
    if fam == 'L0':
        return R.c0_L0(LN, p['rho'], p['sb'])
    return R.c0_L1(LN, p['pF'], p['q'] * p['pF'], p['sAF'], p['sAS'], p['sFS'])


def order_cut(fam, p):
    return fam == 'L0' or (p['pF'] == 0.3 and p['sAS'] == 1 and p['sFS'] == 1)


def refine_G(R, c0, y, s, sig):
    for _ in range(3):
        r = R.at(ST, LB, c0, y, s, want_gw=False)
        if not r['adm']:
            return None
        s2 = RL.s_root(r['MuR'], r['MdR'], y, sig)
        if s2 is None:
            return None
        s = s2
    return s


def refine_P(R, c0, ya, yb, sig):
    def F(y):
        r = R.at(ST, LB, c0, y, RL.S_REF, want_gw=False)
        if not r['adm']:
            return None, None
        fp = RL.fitP(r['MuR'], r['MdR'], y, sig)
        return (None, None) if fp is None else (abs(fp['y']) - y, fp)
    fa, _ = F(ya); fb, _ = F(yb)
    if fa is None or fb is None:
        return None
    for _ in range(6):
        if fb == fa:
            break
        yc = yb - fb * (yb - ya) / (fb - fa)
        if not (0.05 < yc < 3.5):
            return None
        fc, fp = F(yc)
        if fc is None:
            return None
        ya, fa, yb, fb = yb, fb, yc, fc
        if abs(fc) < 1e-7:
            break
    fc, fp = F(yb)
    if fp is None:
        return None
    # one exact re-evaluation at the fitted s
    r = R.at(ST, LB, c0, yb, abs(fp['s']), want_gw=False)
    if not r['adm']:
        return None
    fp2 = RL.fitP(r['MuR'], r['MdR'], yb, sig)
    return dict(y=yb, s=abs(fp2['s']), d=fp2['d'], resid=abs(fp2['y']) - yb, tb=fp2['tanb'])


def run_one(R, idx, fam, p):
    t0 = time.time()
    c0 = c0_of(R, fam, p)
    rec = dict(idx=idx, family=fam, params=p, hash=HASH)
    line = RL.yline(R, ST, LB, c0)
    rec['line'] = [dict(y=x['y'], adm=x['adm'], runaway=x.get('runaway'), B=x.get('B'), MWR=x.get('MWR'),
                        conv=x.get('conv')) for x in line['rows']]
    if line['nadm'] < 4:
        rec['status'] = 'line-inadmissible'; rec['sec'] = round(time.time() - t0, 1); return rec
    rec['chains'] = []; rec['curve'] = {}
    for sig in (+1, -1):
        cur = RL.screen_curve(R, line, sig)
        rec['curve'][str(sig)] = cur
        good = [c for c in cur if 'G' in c and c['G']['S1_margin'] > 0 and c['G']['Enorm'] <= 0.01 and c['B'] > 0
                and c['G']['two_field'] is not None]
        if good:
            best = min(good, key=lambda c: abs(c['G']['two_field'] - RL.LAM_TARGET))
            s = refine_G(R, c0, best['y'], best['G']['s'], sig)
            if s is not None:
                rec['chains'].append(RL.chain(R, ST, LB, c0, idx, sig, best['y'], s, 'G'))
        # model P fixed points
        ys = [c['y'] for c in cur if 'P' in c]; fs = [c['P']['y_fit'] - c['y'] for c in cur if 'P' in c]
        nP = 0
        for i in range(len(ys) - 1):
            if nP >= 2:
                break
            if fs[i] * fs[i + 1] < 0 and abs(fs[i] - fs[i + 1]) < 1.0:
                sol = refine_P(R, c0, ys[i], ys[i + 1], sig)
                if sol is not None and abs(sol['resid']) < 1e-4 and sol['s'] <= 3:
                    rec['chains'].append(RL.chain(R, ST, LB, c0, idx, sig, sol['y'], sol['s'], 'P', d=sol['d']))
                    rec['chains'][-1]['P_resid'] = sol['resid']
                    nP += 1
    if idx not in R.FLAT and order_cut(fam, p):
        row = [x for x in line['rows'] if x['adm'] and abs(x['y'] - 0.8) < 1e-9]
        if row and row[0]['B'] > 0:
            ff, _ = gr.flat_first(R.S, row[0]['c_e'], nrand=6)
            R.FLAT[idx] = dict(minV=float(ff['minV']), isD5=bool(ff['isD5']))
    rec['ORDER_multistart'] = R.FLAT.get(idx)
    rec['status'] = 'done'; rec['sec'] = round(time.time() - t0, 1)
    return rec


if __name__ == '__main__':
    R = RL.HR()
    outdir = HERE / 'out'; outdir.mkdir(exist_ok=True)
    fn = outdir / f'run_w{k}.jsonl'
    done = set()
    if fn.exists():
        for ln in fn.read_text(encoding='utf-8').splitlines():
            try:
                done.add(json.loads(ln)['idx'])
            except Exception:
                pass
    B = boundaries()
    for idx, (fam, p) in enumerate(B):
        if idx % m != k or idx in done or (fam_only and fam != fam_only):
            continue
        try:
            rec = run_one(R, idx, fam, p)
        except Exception as e:
            rec = dict(idx=idx, family=fam, params=p, status='error', error=repr(e))
        with open(fn, 'a', encoding='utf-8') as f:
            f.write(json.dumps(L.clean(rec)) + '\n')
        ch = rec.get('chains', [])
        print(idx, fam, p, rec.get('status'), f"{rec.get('sec')}s", 'chains', len(ch),
              [(c['model'], c['sig'], c.get('self_consistent'), (c.get('ORDER') or {}).get('ok'), c.get('band'),
                (c.get('match') or {}).get('Mh'), c.get('admissible')) for c in ch], flush=True)
    print('worker done')
