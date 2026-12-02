"""GL-Z Z-3 (protocol working/GLZ_PROTOCOL.txt s.3 M-3): is D5 flat first at the reference's W1-window points?
Points: LO, L_c, HI of each W1 window for Z-F and for Z-A F(0.5) (patterns S, D); L_c only for F(0.7), F(0.8), F'(0.5);
at most 18, in the order Z-F, Z-A S F(0.5), Z-A D F(0.5), then the other fits. At each: the trajectory and the down-run
from lambda_N c_N, the couplings at mu*; GL-S's multistart (gls_rg.flat_first's starts: W1's 11 special starts, GL-S's
9 Sigma starts, 16 random with seed 77; L-BFGS on the unit sphere, gtol 1e-10, ftol 1e-14) and GL-S's criterion
(glm_flat.py copy). Negative probes at mu* are reported, not deciding.
Usage: python glz_flat.py <worker> <nworkers> -> glz_flat_w<worker>.jsonl (reads glz_run_REF_w*.jsonl)."""
import sys, math, json, pathlib, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glz_lib as Z
H = Z.assert_frozen()
gr = Z.gr
WK, NW = int(sys.argv[1]), int(sys.argv[2])
E = Z.Engine(); S = E.S; C = S.C; gauge = Z.Gauge1L(E.bv, Mb=Z.MB_PA, db=Z.DB_CLASSN)
oS = C.off['S']
SING = [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
SCOL = [i for i in range(oS, oS + 120) if i not in set(SING)]


def criterion(minV, x, info):          # copied from gls/gls_flat.py (as glm_flat.py)
    big = max(info['normR'], info['normL']); small = min(info['normR'], info['normL'])
    rank = info['rankR'] if info['normR'] >= info['normL'] else info['rankL']
    ncol = float(np.linalg.norm(x[SCOL]))
    b = big > 0 and rank == 1 and small < 1e-5 * big and ncol < 1e-5 * big
    return bool(minV >= -1e-9 or b), ncol, bool(b)


recs = []
for f in sorted(HERE.glob('glz_run_REF_w*.jsonl')):
    for l in open(f, encoding='utf-8'):
        r = json.loads(l)
        assert r['protocol_sha256'] == H
        recs.append(r)


def order_key(r):
    if r['variant'] == 'ZF':
        return 0
    if r['fit'] == 'F:0.5':
        return 1 if r['pattern'] == 'S' else 2
    return 3


pts = []
for r in sorted(recs, key=lambda r: (order_key(r), r['pattern'], str(r['fit']))):
    prim = r['variant'] == 'ZF' or r['fit'] == 'F:0.5'
    for wp in r['window_points']:
        if not prim and wp['where'] != 'L_c':
            continue
        pts.append((r, wp))
pts = pts[:18]
print(f'{len(pts)} D5 checks (cap 18); worker {WK}/{NW}; protocol {H[:12]}...', flush=True)
fout = HERE / f'glz_flat_w{WK}.jsonl'
done = set()
if fout.exists():
    for l in open(fout, encoding='utf-8'):
        try:
            done.add(json.loads(l)['pkey'])
        except (json.JSONDecodeError, KeyError):
            pass
out = open(fout, 'a', encoding='utf-8')
T0 = time.time()
for jn, (r, wp) in enumerate(pts):
    pkey = f"{r['key']}|{wp['where']}|{wp['Lb']:.8e}"
    if jn % NW != WK or pkey in done:
        continue
    t0 = time.time()
    fit = Z.fit_by_label(r['fit']) if r['fit'] else None
    traj, info = Z.solve_traj(E, gauge, wp['Lb'], r['variant'], r['pattern'], r['F_UV'], fit, ratios=tuple(r['ratios']))
    p = Z.gw_point(E, traj, wp['Lb'], r['lN'], want=True)
    rec = dict(pkey=pkey, key=r['key'], where=wp['where'], Lb=wp['Lb'], protocol_sha256=H, w1=p['w1'])
    if not p['w1']:
        rec['note'] = 'no W1 point at the check point'
    else:
        cs = p['_cs']
        pv = E.probe_I @ cs
        nd = [(E.probe_names[j], float(pv[j])) for j in range(len(pv)) if E.probe_names[j] not in ('D5_R', 'D5_L')]
        neg = [x for x in nd if x[1] < -1e-9]
        rec.update(mustar=p['mustar'], B=p['B'], MWR=p['MWR'], probe_neg=neg)    # reported, not deciding (s.3 M-3)
        fv = gr.FastVS(S, cs)
        rng = np.random.default_rng(77)
        starts = list(S.sp.values()) + list(gr.sigma_starts(S).values()) + [rng.normal(size=C.n) for _ in range(16)]
        pol = gr.sphere_min_lbfgs(fv, np.array(starts), gtol=1e-10, ftol=1e-14)
        del fv
        vbest, xbest = pol[0]
        infoS = gr.orbit_info_S(S, xbest)
        ok, ncol, bb = criterion(float(vbest), xbest, infoS)
        rec.update(method='multistart', nstarts=len(starts), minV=float(vbest), second=float(pol[1][0]),
                   isD5_strict=bool(gr.is_D5_S(infoS)), info=infoS, coloured_sigma_norm=ncol, D5_up_to_doublets=bb,
                   flat_first=ok, sph_hess_min=S.sph_hess_min(cs))
    rec['sec'] = round(time.time() - t0, 1)
    out.write(json.dumps(Z.jclean(rec)) + '\n'); out.flush()
    print(f"flat {r['key']} {wp['where']} Lambda_b {wp['Lb']:.4e}: flat first {rec.get('flat_first')} "
          f"({rec.get('method')}), minV {rec.get('minV')}, {rec['sec']} s", flush=True)
print(f'flat worker {WK} done in {time.time() - T0:.0f} s', flush=True)
