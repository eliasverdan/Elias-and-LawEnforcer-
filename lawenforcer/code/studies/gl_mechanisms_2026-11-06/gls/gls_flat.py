"""GL-S global check at E1 (protocol working/GLS_PROTOCOL.txt s.3, frozen prefix sha256 0ae8e0c8...2684): is D5 flat
first at mu* with Sigma in the content? Multistart L-BFGS on the unit sphere of all 248 fields (W1's 11 special starts,
9 Sigma starts, 16 random; gtol 1e-10, ftol 1e-14) at every E1 point and every admissible fit.
Criterion: (a) min V_4 >= -1e-9, or (b) the minimiser is D5 up to parity and colour-singlet doublets (the larger of its
Delta_R, Delta_L parts has Takagi rank one; the smaller and the coloured part of Sigma are below 1e-5 of it).
Usage: python gls_flat.py [k of m]  -> gls_flat_E1[_k].jsonl"""
import sys, json, math, time, hashlib, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'working' / 'GLS_PROTOCOL.txt'
FROZEN = '0ae8e0c8f0176f2e9e22ad7e67ade6c6d54ea494deb883e41def9aa843d82684'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest() == FROZEN, 'protocol prefix changed'
sys.path.insert(0, str(HERE))
import gls_rg as gr

part = int(sys.argv[1]) if len(sys.argv) > 2 else 0
nparts = int(sys.argv[2]) if len(sys.argv) > 2 else 1
S = gr.GLS('sigma'); C = S.C
LB = 1.0e16
E1_PATS = [(0.4, 'D', 0.9761), (0.5, 'D', 0.7762), (0.5681, 'S', 0.9211110535), (0.5681, 'H', 0.9210431502),
           (0.5681, 'D', 0.6219327719)]
oS = C.off['S']
SING = [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
SCOL = [i for i in range(oS, oS + 120) if i not in set(SING)]

def criterion(minV, x, info):
    big = max(info['normR'], info['normL']); small = min(info['normR'], info['normL'])
    rank = info['rankR'] if info['normR'] >= info['normL'] else info['rankL']
    ncol = float(np.linalg.norm(x[SCOL]))
    b = big > 0 and rank == 1 and small < 1e-5 * big and ncol < 1e-5 * big
    return bool(minV >= -1e-9 or b), ncol, bool(b)

tag = sys.argv[3] if len(sys.argv) > 3 else ''
# resume (D3): skip jobs already written by any earlier, completed-record part file (not the *_stopped_* files)
done = set()
for f in HERE.glob('gls_flat_E1_*.jsonl'):
    if 'stopped' in f.name:
        continue
    for l in open(f, encoding='utf-8'):
        try:
            r = json.loads(l)
        except json.JSONDecodeError:
            continue                      # a line cut by a stopped process is not a completed record
        done.add((r['fmax'], r['pattern'], round(r['lambdaN'], 10), r['fit']['family'], r['fit']['sin2']))
fn = HERE / (f'gls_flat_E1_{tag}{part}.jsonl' if nparts > 1 else 'gls_flat_E1.jsonl')
out = open(fn, 'a' if tag else 'w', encoding='utf-8')
jobs = [(fm, pat, lN, F) for fm, pat, lent in E1_PATS for lN in (lent, 1.0) for F in gr.all_fits()]
T0 = time.time()
for j, (fm, pat, lN, F) in enumerate(jobs):
    if j % nparts != part:
        continue
    if (fm, pat, round(lN, 10), F['family'], F['sin2']) in done:
        continue
    t0 = time.time()
    fam0 = [{'f': fm * gr.PATS[pat][i], 'y': (F['y'] if i == 2 else 0.0), 's': (F['s'] if i == 2 else 0.0)} for i in range(3)]
    su = S.run_up(gr.G0, fam0, LB)
    rec = dict(Lb=LB, lambdaN=lN, fmax=fm, pattern=pat, fit=F, admissible=bool(su.admissible and S.maxres < 1e-8))
    if rec['admissible']:
        sd = S.run_down(su, lN * S.cN, LB)
        G = S.gw(sd, su)
        if G is None:
            rec['GW'] = None
        else:
            # the multistart of gls_rg.flat_first (same starts, seed and tolerances), keeping the minimiser vector
            rec['GW'] = dict(mustar=G['mustar'], B=G['B'])
            fv2 = gr.FastVS(S, G['cs'])
            rng = np.random.default_rng(77)
            starts = list(S.sp.values()) + list(gr.sigma_starts(S).values()) + [rng.normal(size=C.n) for _ in range(16)]
            pol = gr.sphere_min_lbfgs(fv2, np.array(starts), gtol=1e-10, ftol=1e-14)
            del fv2
            vbest, xbest = pol[0]
            info = gr.orbit_info_S(S, xbest)
            ok, ncol, b = criterion(float(vbest), xbest, info)
            rec['flat'] = dict(nstarts=len(starts), minV_recomputed=float(vbest), second=float(pol[1][0]),
                               isD5_strict=gr.is_D5_S(info), info=info, coloured_sigma_norm=ncol, D5_up_to_doublets=b,
                               flat_first=ok, sigma_singlet_norm=float(np.linalg.norm(xbest[SING])))
    rec['sec'] = round(time.time() - t0, 1)
    out.write(json.dumps(rec, default=float) + '\n'); out.flush()
    fl = rec.get('flat', {})
    print(f"flat f {fm} {pat} lN {lN:.4f} {F['family']} {F['sin2']}: admissible {rec['admissible']}, "
          f"minV {fl.get('minV_recomputed', float('nan')):+.3e}, D5-like {fl.get('D5_up_to_doublets')}, "
          f"flat first {fl.get('flat_first')} ({rec['sec']} s)", flush=True)
print(f'flat done in {time.time() - T0:.0f} s')
