"""GL-M direction checks (protocol working/GLM_PROTOCOL.txt s.3 C2): is D5 flat first at the window point nearest the
boost sector's strong range R? For each class-N point and the five representative cases with F(0.5): the point is
L_hi if the window lies below R, L_lo (1 % above the crossing edge) if above, the geometric centre of the overlap if
they meet. At that Lambda_b: run down from lambda_N = 1e4, take the couplings at mu*, and run GL-S's multistart
(gls_rg.flat_first's starts, seed and tolerances, keeping the minimiser; GL-S's criterion from gls/gls_flat.py).
Usage: python glm_flat.py <worker> <nworkers> -> glm_flat_w<worker>.jsonl (reads glm_window_D_w*.jsonl)."""
import sys, math, json, hashlib, pathlib, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
PROTO = HERE.parent / 'working' / 'GLM_PROTOCOL.txt'
WIT = HERE.parent / 'working' / 'GLM_FREEZE_WITNESS.txt'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
H = hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest()
assert H in WIT.read_text(encoding='utf-8'), 'GLM protocol prefix does not match the freeze witness'
import glm_rg as G
gr = G.gr

WK, NW = int(sys.argv[1]), int(sys.argv[2])
S = G.GLM('sigma'); C = S.C
oS = C.off['S']
SING = [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
SCOL = [i for i in range(oS, oS + 120) if i not in set(SING)]


def criterion(minV, x, info):          # copied from gls/gls_flat.py
    big = max(info['normR'], info['normL']); small = min(info['normR'], info['normL'])
    rank = info['rankR'] if info['normR'] >= info['normL'] else info['rankL']
    ncol = float(np.linalg.norm(x[SCOL]))
    b = big > 0 and rank == 1 and small < 1e-5 * big and ncol < 1e-5 * big
    return bool(minV >= -1e-9 or b), ncol, bool(b)


recs = []
for f in sorted(HERE.glob('glm_window_D_w*.jsonl')):
    for l in open(f, encoding='utf-8'):
        r = json.loads(l)
        if tuple(r['case']) in G.REP5 and r['fit'] == 'F0.5':
            recs.append(r)
recs.sort(key=lambda r: (r['name'], G.REP5.index(tuple(r['case']))))
fout = HERE / f'glm_flat_w{WK}.jsonl'
done = set()
if fout.exists():
    for l in open(fout, encoding='utf-8'):
        try:
            done.add(json.loads(l)['key'])
        except (json.JSONDecodeError, KeyError):
            pass
out = open(fout, 'a', encoding='utf-8')
T0 = time.time()
for jn, r in enumerate(recs):
    if jn % NW != WK or r['key'] in done:
        continue
    t0 = time.time()
    w = r['window']['per_mu']['1.0']
    f = r['f']; a, b = G.W6F['full'] * f, G.W6F['gold'] * f
    lo, hi = w.get('L_lo'), w.get('L_hi')
    if hi == 'above_grid':
        hi = r['window']['grid_hi']
    if not (isinstance(lo, float) and isinstance(hi, float)):
        rec = dict(key=r['key'], name=r['name'], case=r['case'], note='no window: check not applicable')
        out.write(json.dumps(rec) + '\n'); out.flush(); print(rec, flush=True); continue
    if hi < a:
        Lb, where = hi, 'L_hi'
    elif lo > b:
        Lb, where = lo * math.exp(0.01), 'L_lo(+1%)'
    else:
        Lb, where = math.sqrt(max(lo, a) * min(hi, b)), 'overlap centre'
    fm, pat = r['case']
    fam = G.fam_for(fm, pat, gr.fit_F(0.5), S.names)
    su = S.run_up_thr(fam, 1e17, Mb=r['M_b'], db=r['c'] * G.T_IDX, loops=1)
    sd = S.run_down(su, 1e4 * S.cN, Lb)
    GW = S.gw(sd, su)
    rec = dict(key=r['key'], name=r['name'], M_b=r['M_b'], f=f, case=r['case'], Lb=Lb, where=where, protocol_sha256=H)
    if GW is None:
        rec['note'] = 'no crossing at the check point'
    else:
        fv2 = gr.FastVS(S, GW['cs'])
        rng = np.random.default_rng(77)
        starts = list(S.sp.values()) + list(gr.sigma_starts(S).values()) + [rng.normal(size=C.n) for _ in range(16)]
        pol = gr.sphere_min_lbfgs(fv2, np.array(starts), gtol=1e-10, ftol=1e-14)
        del fv2
        vbest, xbest = pol[0]
        info = gr.orbit_info_S(S, xbest)
        ok, ncol, bb = criterion(float(vbest), xbest, info)
        rec.update(mustar=GW['mustar'], B=GW['B'], MWR=GW.get('MWR'), nstarts=len(starts), minV=float(vbest),
                   second=float(pol[1][0]), isD5_strict=bool(gr.is_D5_S(info)), info=info, coloured_sigma_norm=ncol,
                   D5_up_to_doublets=bb, flat_first=ok, sph_hess_min=S.sph_hess_min(GW['cs']))
    rec['sec'] = round(time.time() - t0, 1)
    out.write(json.dumps(rec, default=float) + '\n'); out.flush()
    print(f"flat {r['name']} {r['case']} at {where} Lambda_b {Lb:.4e}: minV {rec.get('minV', float('nan')):+.3e}, "
          f"flat first {rec.get('flat_first')}, D5 strict {rec.get('isD5_strict')}, sph Hessian min "
          f"{rec.get('sph_hess_min', float('nan')):+.4f} ({rec['sec']} s)", flush=True)
print(f'flat worker {WK} done in {time.time() - T0:.0f} s', flush=True)
