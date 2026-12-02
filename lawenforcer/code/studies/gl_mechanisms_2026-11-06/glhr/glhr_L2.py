"""GL-HR L2 (protocol D3) and the exploratory |E|-cap variant (D4). Usage: python glhr_L2.py <part>
part 'A': idx 134 and 34; part 'B': idx 142 and the D4 variant at 134 and 142. Appends to out/L2_<part>.jsonl."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhr_lib as RL
_argv = sys.argv; sys.argv = [_argv[0], '0', '1']
import glhr_run as GR          # boundaries(), c0_of, refine_G (asserts the hash too)
sys.argv = _argv
HASH = RL.assert_frozen()
G = RL.G; L = RL.L; gr = RL.gr
IU, ID = L.IU, L.ID
part = sys.argv[1]
EPS = (-0.02, -0.01, -0.005, 0.005, 0.01, 0.02)
TGT = RL.LAM_TARGET

R = RL.HR(); H = R.H; hs = R.hs; S = R.S
_blocks0 = H.blocks.__func__ if hasattr(H.blocks, '__func__') else None
_orig_blocks = H.blocks
_orig_Ehess = hs.E_hess
SHIFT = dict(kind=None, eps=0.0)


def shift_mats():
    e = SHIFT['eps']
    if SHIFT['kind'] == 'ud':
        return e * np.eye(2), np.zeros((2, 2))
    if SHIFT['kind'] == 'FS':
        X = np.array([[0, e], [e, 0]], float); return X, X
    return np.zeros((2, 2)), np.zeros((2, 2))


def blocks_shifted(c):
    bl = _orig_blocks(c)
    Su, Sd = shift_mats()
    Mu = bl['Mu'] + Su; Md = bl['Md'] + Sd
    w, U = np.linalg.eigh(np.real(Mu)); u0 = U[:, 0].astype(complex)
    wd, Ud = np.linalg.eigh(np.real(Md)); d0 = Ud[:, 0].astype(complex)
    bl.update(Mu=Mu, Md=Md, wu=w, wd=wd, u0=u0, d0=d0)
    return bl


def Ehess_shifted(E, phi=None):
    Hm = _orig_Ehess(E, None)
    Su, Sd = shift_mats()
    for blk, idx in ((Su, IU), (Sd, ID)):
        for a in range(2):
            for b in range(2):
                v = blk[a, b]
                if v:
                    Hm[S.xi[idx[a]], S.xi[idx[b]]] += v; Hm[S.yi[idx[a]], S.yi[idx[b]]] += v
    if phi is not None:
        Hm = Hm * float(phi[hs.Rblock] @ phi[hs.Rblock])
    return Hm


H.blocks = blocks_shifted
hs.E_hess = Ehess_shifted
GR.ST, GR.LB = G.Setting(0.4, 'D'), 1.5e15
B = GR.boundaries()
fn = HERE / 'out' / f'L2_{part}.jsonl'


def emit(rec):
    with open(fn, 'a', encoding='utf-8') as f:
        f.write(json.dumps(L.clean(rec)) + '\n')


def variant(idx, kind, eps, cap=0.01, label='L2', force_chain=False):
    SHIFT['kind'], SHIFT['eps'] = kind, eps
    fam, p = B[idx]; c0 = GR.c0_of(R, fam, p)
    t0 = time.time()
    rec = dict(label=label, idx=idx, family=fam, params=p, shift=kind, eps=eps, cap=cap, hash=HASH, chains=[])
    line = RL.yline(R, GR.ST, GR.LB, c0)
    if line['nadm'] < 4:
        rec['status'] = 'line-inadmissible'; emit(rec); return rec
    rec['curve_summary'] = {}
    for sig in (+1, -1):
        cur = RL.screen_curve(R, line, sig)
        g = [c for c in cur if 'G' in c and c['G']['two_field'] is not None]
        good = [c for c in g if c['G']['S1_margin'] > 0 and c['G']['Enorm'] <= cap and c['B'] > 0]
        rec['curve_summary'][str(sig)] = dict(
            n=len(g), nS1=sum(c['G']['S1_margin'] > 0 for c in g), n_good=len(good),
            pts=[(round(c['y'], 3), round(c['G']['tb'], 3), round(c['G']['S1_margin'], 5), round(c['G']['Enorm'], 4),
                  round(c['G']['two_field'], 4)) for c in g[::4]],
            Delta_ii=cur[0]['Delta_ii'], phi_u0=cur[0]['phi_u0'], sig_d0=cur[0]['sig_d0'])
        if good:
            best = min(good, key=lambda c: abs(c['G']['two_field'] - TGT))
            rec['curve_summary'][str(sig)]['best'] = dict(y=best['y'], tb=best['G']['tb'], E=best['G']['Enorm'],
                                                          two_field=best['G']['two_field'])
            if abs(best['G']['two_field'] - TGT) <= 0.03 or force_chain:
                s = GR.refine_G(R, c0, best['y'], best['G']['s'], sig)
                if s is not None:
                    ch = RL.chain(R, GR.ST, GR.LB, c0, idx, sig, best['y'], s, 'G')
                    ch['S2_cap'] = cap; ch['S2_capped'] = bool(ch.get('Enorm', 9) <= cap)
                    if cap > 0.01:      # exploratory: admissibility with the relaxed cap
                        ch['admissible_relaxed'] = bool(ch.get('S1') and ch.get('S3') and ch['S2_capped'] and
                                                        ch.get('ORDER') and ch['ORDER']['ok'] and ch.get('band')
                                                        and ch.get('C4'))
                    rec['chains'].append(ch)
        ys = [c['y'] for c in cur if 'P' in c]; fs = [c['P']['y_fit'] - c['y'] for c in cur if 'P' in c]
        for i in range(len(ys) - 1):
            if fs[i] * fs[i + 1] < 0 and abs(fs[i] - fs[i + 1]) < 1.0:
                sol = GR.refine_P(R, c0, ys[i], ys[i + 1], sig)
                if sol is not None and abs(sol['resid']) < 1e-4 and sol['s'] <= 3:
                    rec['chains'].append(RL.chain(R, GR.ST, GR.LB, c0, idx, sig, sol['y'], sol['s'], 'P', d=sol['d']))
                break
    rec['status'] = 'done'; rec['sec'] = round(time.time() - t0, 1)
    emit(rec)
    print(label, idx, kind, eps, 'cap', cap, rec['sec'], 's', {k: (v['n_good'], v.get('best')) for k, v in rec['curve_summary'].items()},
          [(c['sig'], c.get('self_consistent'), c.get('Enorm'), (c.get('ORDER') or {}).get('ok'), c.get('band'),
            (c.get('match') or {}).get('Mh'), c.get('admissible'), c.get('admissible_relaxed')) for c in rec['chains']],
          flush=True)
    return rec


if part == 'A':
    for idx in (134, 34):
        for kind in ('ud', 'FS'):
            for e in EPS:
                variant(idx, kind, e)
elif part == 'B':
    for idx in (142,):
        for kind in ('ud', 'FS'):
            for e in EPS:
                variant(idx, kind, e)
    for idx in (134, 142):
        for cap in (0.02, 0.03):
            variant(idx, None, 0.0, cap=cap, label='D4-explore', force_chain=True)
print('part done')
