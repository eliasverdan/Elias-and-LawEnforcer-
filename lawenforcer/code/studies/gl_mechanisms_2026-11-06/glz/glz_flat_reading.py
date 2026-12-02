"""GL-Z post-hoc reading (outside the frozen Z-3, which covers the reference only): GL-S's multistart at the centre L_c of
every W1 window that MEETS R in the ladder readings (glz_run_L20_w*.jsonl and glz_run_LAD_w*.jsonl), with the same
starts, tolerances and criterion as glz_flat.py. Usage: python glz_flat_reading.py -> glz_flat_reading.jsonl."""
import sys, json, pathlib, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glz_lib as Z
H = Z.assert_frozen()
gr = Z.gr
E = Z.Engine(); S = E.S; C = S.C; gauge = Z.Gauge1L(E.bv, Mb=Z.MB_PA, db=Z.DB_CLASSN)
oS = C.off['S']
SING = [oS + 56 + k for k in range(4)] + [oS + 60 + 56 + k for k in range(4)]
SCOL = [i for i in range(oS, oS + 120) if i not in set(SING)]


def criterion(minV, x, info):          # copied from glz_flat.py (gls/gls_flat.py)
    big = max(info['normR'], info['normL']); small = min(info['normR'], info['normL'])
    rank = info['rankR'] if info['normR'] >= info['normL'] else info['rankL']
    ncol = float(np.linalg.norm(x[SCOL]))
    b = big > 0 and rank == 1 and small < 1e-5 * big and ncol < 1e-5 * big
    return bool(minV >= -1e-9 or b), ncol, bool(b)


recs = []
for pat in ('glz_run_L20_w*.jsonl', 'glz_run_LAD_w*.jsonl', 'glz_run_RD_w*.jsonl'):
    for f in sorted(HERE.glob(pat)):
        for l in open(f, encoding='utf-8'):
            r = json.loads(l)
            assert r['protocol_sha256'] == H
            if 'MEETS' in r['words']['W1']:
                recs.append(r)
done = set()
if (HERE / "glz_flat_reading.jsonl").exists():
    done = {json.loads(l)["key"] for l in open(HERE / "glz_flat_reading.jsonl", encoding="utf-8")}
recs = [r for r in recs if r["key"] not in done]
out = open(HERE / "glz_flat_reading.jsonl", "a", encoding="utf-8")
print(f'{len(recs)} ladder records with a MEETS window; protocol {H[:12]}...', flush=True)
for r in recs:
    for wp in r['window_points']:
        if wp['where'] != 'L_c':
            continue
        t0 = time.time()
        fit = Z.fit_by_label(r['fit']) if r['fit'] else None
        traj, info = Z.solve_traj(E, gauge, wp['Lb'], r['variant'], r['pattern'], r['F_UV'], fit, ratios=tuple(r['ratios']))
        p = Z.gw_point(E, traj, wp['Lb'], r['lN'], want=True)
        rec = dict(key=r['key'], where='L_c', Lb=wp['Lb'], protocol_sha256=H, w1=p['w1'], label='post-hoc reading')
        if p['w1']:
            cs = p['_cs']
            fv = gr.FastVS(S, cs)
            rng = np.random.default_rng(77)
            starts = list(S.sp.values()) + list(gr.sigma_starts(S).values()) + [rng.normal(size=C.n) for _ in range(16)]
            pol = gr.sphere_min_lbfgs(fv, np.array(starts), gtol=1e-10, ftol=1e-14)
            del fv
            vbest, xbest = pol[0]
            infoS = gr.orbit_info_S(S, xbest)
            ok, ncol, bb = criterion(float(vbest), xbest, infoS)
            rec.update(mustar=p['mustar'], B=p['B'], minV=float(vbest), flat_first=ok, isD5_strict=bool(gr.is_D5_S(infoS)),
                       info=infoS, sph_hess_min=S.sph_hess_min(cs))
        rec['sec'] = round(time.time() - t0, 1)
        out.write(json.dumps(Z.jclean(rec)) + '\n'); out.flush()
        print(f"reading {r['key']} L_c {wp['Lb']:.4e}: flat first {rec.get('flat_first')}, minV {rec.get('minV')}, "
              f"{rec['sec']} s", flush=True)
