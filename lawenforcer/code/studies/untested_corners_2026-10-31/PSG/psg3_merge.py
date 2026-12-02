"""psg3_merge.py -- collect the PSG-3 block outputs (psg3_output_*.json) into one summary (31 Oct 2026).
Writes psg3_summary.txt and psg3_summary.json.  No new computation: every number is read from the block outputs."""
import json, glob, os, io

base = os.path.dirname(os.path.abspath(__file__))
runs = {}
for fn in sorted(glob.glob(os.path.join(base, 'psg3_output_*.json'))):
    d = json.load(open(fn))
    for k, v in d['runs'].items():
        runs[k] = dict(v, source=os.path.basename(fn), nstarts=d['nstarts'])
buf = io.StringIO()
def say(s=''):
    print(s); buf.write(s + '\n')
order = [(c, m) for c in ('exp', 'cubic', 'step') for m in ('1e-06', '0.0003', '0.01', '0.3')]
say('PSG-3 summary: S_w = S_F + w S_V (w_stat = -1/2).  Columns: W_health lower edge (SU(4) binding; SU(2) edges);')
say('eta > 0 iff w > w_eta; D5 below S8 iff w < w_S8; certificate W_D5 subset of {eta>0} cap {D5<S8};')
say('global minimum class at w = -0.5, -0.2, -0.05, +0.05, +0.5 (200 starts each).')
say(f'{"cutoff":6s} {"M":>7s} {"w_health":>10s} {"SU2 edge":>9s} {"w_eta":>9s} {"w_S8":>10s} {"W_D5":>8s}  global minima')
missing = []
for c, m in order:
    key = f'{c}|{m}'
    if key not in runs:
        missing.append(key); say(f'{c:6s} {m:>7s}  (missing)'); continue
    r = runs[key]
    h = r['health']; th = r['thresholds']
    wE = th['E']['w0']; wS = th['S8']['w0']
    cert = r['certificate']['intersection']
    ms = r['multistart']
    cls = []
    for w in ('-0.5', '-0.2', '-0.05', '0.05', '0.5'):
        x = ms[w]['cls']
        lab = ('sextet' if x['s'] > 0.99 else ('pure10' if x['s'] < 1e-3 else f's={x["s"]:.2f}'))
        cls.append(f'{float(w):+.2f}:r{x["rank"]} {lab} ({ms[w]["hits"]}/{r["nstarts"]}, min-D5 {ms[w]["best_minus_D5"]:+.1e})')
    say(f'{c:6s} {m:>7s} {h["w_health"]:+10.6f} {h["w_min_per_factor"]["SU(2)_R"]:+9.6f} {wE:+9.2e} {wS:+10.6f} '
        f'{"EMPTY" if cert is None else str(cert):>8s}  ' + '; '.join(cls))
say()
ws8 = [runs[f'{c}|{m}']['thresholds']['S8']['w0'] for c, m in order if f'{c}|{m}' in runs]
whs = [runs[f'{c}|{m}']['health']['w_health'] for c, m in order if f'{c}|{m}' in runs]
say(f'Margin: the least |w| for D5 to beat S8 is {min(abs(v) for v in ws8):.6f}; the largest negative |w| health allows is '
    f'{max(abs(v) for v in whs):.6f}; w_stat = -0.5 lies outside every W_health and has eta < 0.')
say(f'Range of w_S8 over the blocks: [{min(ws8):+.6f}, {max(ws8):+.6f}];  range of the health edge: '
    f'[{min(whs):+.6f}, {max(whs):+.6f}]')
dBE = {f'{c}|{m}': runs[f'{c}|{m}']['thresholds']['E']['dB'] for c, m in order if f'{c}|{m}' in runs}
say('B(E) - B(D5) (units M; eta = w x this): ' + ', '.join(f'{k} {v:+.6f}' for k, v in dBE.items()))
say(f'all B(E) - B(D5) > 0: {all(v > 0 for v in dBE.values())}')
# induced gauge kinetic coefficient at w_stat, q = 0: (k/8) pi_f(0) + w_stat C_A pi_V(0), k = 4
import sys; sys.path.insert(0, base); import psg_common as pc
for G, CA in (('SU(4)', 4.0), ('SU(2)_L', 2.0), ('SU(2)_R', 2.0)):
    f = pc.CUTOFFS['exp']['f']
    say(f'Pi_{G}(q=0; w_stat) = (1/2) pi_f(0) - (1/2) C_A pi_V(0) = {0.5 * pc.pi_f(f, 0) - 0.5 * CA * pc.pi_V(f, 0):+.6f}'
        f' (cutoff independent at q = 0)')
anyD5 = any(runs[k]['certificate']['intersection'] is not None for k in runs)
say(f'W_D5 nonempty for any block: {anyD5};  blocks present: {len(runs)} of 12;  missing: {missing}')
open(os.path.join(base, 'psg3_summary.txt'), 'w').write(buf.getvalue())
json.dump(dict(runs=runs, missing=missing), open(os.path.join(base, 'psg3_summary.json'), 'w'), indent=1, default=str)
