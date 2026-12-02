"""GL-O decisive run (protocol ../working/GLO_PROTOCOL.txt, frozen prefix sha256 0dc9fc08...4ca0).

For every point: W1's up-run and down-run, W1's GW vacuum (method 1), the tree-level match of the up-type doublet's
quartic at mu_m (primary m_R) with the heavy spectrum of the GW point, two-loop SM running to M_t, M_h from Buttazzo
eq. (55); the variation set V1-V7, the reading T4, rules F1/F2 and the class verdicts (protocol s.7); the secondary
criticality profile (s.8).  Usage: python glo_run.py   (from scope/; writes glo_run_output.json here)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glo_common as GC
import glo_sm as S

FROZEN = '0dc9fc0849fc9dc2b70c913a62cc2a603a31206f33ab73cb4786d13dff134ca0'
h = GC.protocol_hash()
print('frozen prefix sha256', h, flush=True)
assert h == FROZEN, 'protocol prefix changed'
for f in ('glo_run.py', 'glo_common.py', 'glo_sm.py'):
    print('source sha256', f, GC.file_sha(HERE / f), flush=True)
print('python', sys.version.split()[0], 'numpy', np.__version__, 'start', time.strftime('%Y-%m-%d %H:%M:%S'), flush=True)

MR = GC.MR
BAND_H = (125.20 - 3.0, 125.20 + 3.0)
t0 = time.time()
g = GC.GLO()

CLASS_I = [(1.0e16, 1.0, fm, p) for fm, p in ((0.4, 'D'), (0.5, 'D'), (0.5681, 'S'), (0.5681, 'H'), (0.5681, 'D'))]
CLASS_S = [(1.0e16, 30.0, fm, p) for fm, p in ((0.4, 'D'), (0.5, 'D'), (0.5681, 'S'), (0.5681, 'H'), (0.5681, 'D'))]
REPORTED = [(1.0e16, 0.921, 0.5681, 'S'), (1.0e16, 0.921, 0.5681, 'H'), (1.0e16, 0.622, 0.5681, 'D'),
            (1.0e16, 0.976, 0.4, 'D'), (1.0e16, 0.776, 0.5, 'D'),
            (5.0e15, 30.0, 0.5681, 'S'), (5.0e15, 30.0, 0.5681, 'D'), (1.5e16, 30.0, 0.5681, 'S'), (1.5e16, 30.0, 0.5681, 'D')]


def side_of(r):
    if r['status'] == 'no-ew-vacuum':
        return 'below'
    if r['status'] == 'above-range':
        return 'above'
    if BAND_H[0] <= r['Mh'] <= BAND_H[1]:
        return 'inside'
    return 'below' if r['Mh'] < BAND_H[0] else 'above'


def sm(mu, lam, **kw):
    r = S.Mh_from_lambda_match(mu, lam, **kw)
    r['side'] = side_of(r)
    return r


def fmt(r):
    if r['status'] != 'ok':
        return r['status']
    return f"{r['Mh']:.2f}" + ('' if r['linear_range_ok'] else '*')


uprun = {}
records = []
for cls, pts in (('I', CLASS_I), ('S', CLASS_S), ('reported', REPORTED)):
    for (Lb, lN, fm, pat) in pts:
        key = (fm, pat)
        if key not in uprun:
            uprun[key] = g.up_run(fm, pat)
        su = uprun[key]
        sd = g.down_run(su, lN, Lb)
        rec = dict(cls=cls, Lb=Lb, lambdaN=lN, fmax=fm, pattern=pat)
        gw = g.gw(su, sd)
        if gw is None or gw['B'] <= 0:
            rec.update(status='no GW vacuum', counted=False)
            records.append(rec); print(cls, Lb, lN, fm, pat, 'no GW vacuum', flush=True); continue
        cs, B = gw['cs'], gw['B']
        M2H = g.heavy_M2(cs, B)
        ev = np.linalg.eigvalsh(M2H)
        inband = GC.BAND_WR[0] <= gw['MWR'] <= GC.BAND_WR[1]
        Pt = np.eye(M2H.shape[0]) - np.outer(g.nH, g.nH)
        evt = np.linalg.eigvalsh(Pt @ M2H @ Pt + 1e3 * np.outer(g.nH, g.nH))
        rec.update(mustar=gw['mustar'], A=gw['A'], B=B, Bparts=gw['Bparts'], v=gw['v'], MWR=gw['MWR'], inband_WR=inband,
                   M2H_min=float(ev.min()), M2H_tangent_min=float(evt.min()), scalon_m2=8 * B,
                   lamD5_mR=float(sd.sol(math.log(MR)) @ g.vD5), lamD5_mustar=float(cs @ g.vD5),
                   counted=bool(inband and ev.min() > 0) if cls != 'reported' else False)
        # matching at a scale
        def match_at(mu, factor=1.0):
            return g.match(sd.sol(math.log(mu)), g.heavy_M2(cs, B, factor))
        mp = match_at(MR)
        rec['match_mR'] = mp
        rec['match_mustar'] = match_at(gw['mustar'])
        rec['match_v'] = match_at(gw['v'])
        # down column portal (information; input (ii))
        Vpp_m = np.tensordot(sd.sol(math.log(MR)), g.H_D5, axes=1)
        nd = np.zeros(g.C.n); nd[g.dn[0]] = 1.0
        rec['portal_up_mR'] = float(g.nh @ Vpp_m @ g.nh); rec['portal_dn_mR'] = float(nd @ Vpp_m @ nd)
        # SM side
        prim = sm(MR, mp['lam_match'])
        var = dict(
            V1=sm(gw['mustar'], rec['match_mustar']['lam_match']),
            V2=sm(gw['v'], rec['match_v']['lam_match']),
            V3=sm(MR, match_at(MR, 2.0)['lam_match']),
            V4=sm(MR, match_at(MR, 0.5)['lam_match']),
            V5=sm(MR, mp['lam_match'], loops=3),
            V6a=sm(MR, mp['lam_match'], Mt=172.57 - 0.29), V6b=sm(MR, mp['lam_match'], Mt=172.57 + 0.29),
            V7a=sm(MR, mp['lam_match'], alphas=0.1180 - 0.0009), V7b=sm(MR, mp['lam_match'], alphas=0.1180 + 0.0009))
        T4 = sm(MR, mp['lam_T4'])
        sides = [prim['side']] + [v['side'] for v in var.values()]
        F1 = len(set(sides)) > 1
        F2 = (mp['r_s'] > 1) and (T4['side'] != prim['side'])
        rec.update(primary=prim, variants=var, T4=T4, F1=F1, F2=F2, fragile=bool(F1 or F2))
        # criticality profile (s.8)
        ts = np.linspace(math.log(MR), math.log(Lb), 80)
        lh = np.array([4 * float(sd.sol(t) @ g.Ih) for t in ts])
        le = np.array([g.match(sd.sol(t), M2H)['lam_match'] for t in ts])
        def crit(y):
            dy = np.gradient(y, ts)
            zs = []
            for k in range(len(ts) - 1):
                if y[k] == 0 or y[k] * y[k + 1] < 0:
                    tz = ts[k] - y[k] * (ts[k + 1] - ts[k]) / (y[k + 1] - y[k])
                    sl = float(np.interp(tz, ts, dy))
                    zs.append(dict(mu=math.exp(tz), slope=sl))
            lab = 'NOT-CRITICAL'
            for z in zs:
                if abs(z['slope']) <= 0.005:
                    lab = 'CRITICAL-NEAR-LAMBDA_B' if z['mu'] >= Lb / 3 else ('CRITICAL-ELSEWHERE' if lab == 'NOT-CRITICAL' else lab)
            k = int(np.argmin(y))
            return dict(label=lab, zeros=zs, min=float(y[k]), mu_min=math.exp(ts[k]), at_Lb=float(y[-1]),
                        at_mR=float(y[0]), min_abs_slope_near_min=float(abs(dy[k])))
        rec['crit_h_full'] = crit(lh); rec['crit_eff'] = crit(le)
        rec['profile'] = dict(mu=np.exp(ts).tolist(), lam_h_full=lh.tolist(), lam_eff=le.tolist())
        records.append(rec)
        print(f"{cls:8s} Lb {Lb:.1e} lN {lN:<6g} f {fm:<6g} {pat}: mu* {gw['mustar']:.3e} B {B:.5f} v {gw['v']:.3e} "
              f"M_WR {gw['MWR']:.3e} inband {inband} M2H_min {ev.min():+.4f} | at m_R: Lam_h {mp['Lam_h']:+.5f} K {mp['K']:+.5f} "
              f"T_s {mp['T_s']:+.5f} T_t {mp['T_t']:+.2e} r_s {mp['r_s']:.2f} lam_match {mp['lam_match']:+.5f} "
              f"(tree {mp['lam_tree']:+.5f}, T4 {mp['lam_T4']:+.5f}) | M_h {fmt(prim)} [{prim['side']}] "
              f"V1 {fmt(var['V1'])} V2 {fmt(var['V2'])} V3 {fmt(var['V3'])} V4 {fmt(var['V4'])} V5 {fmt(var['V5'])} "
              f"V6 {fmt(var['V6a'])}/{fmt(var['V6b'])} V7 {fmt(var['V7a'])}/{fmt(var['V7b'])} T4 {fmt(T4)} | "
              f"F1 {F1} F2 {F2} | crit {rec['crit_h_full']['label']}/{rec['crit_eff']['label']}", flush=True)

# ---------------- verdict (protocol s.7) ----------------
def class_verdict(cls):
    pts = [r for r in records if r['cls'] == cls and r.get('counted')]
    if not pts:
        return 'NO COUNTED POINTS', pts
    if any(r['fragile'] for r in pts):
        return 'FRAGILE', pts
    if all(r['primary']['side'] == 'inside' for r in pts):
        return 'PASS', pts
    if all(r['primary']['side'] != 'inside' for r in pts):
        return 'FAIL', pts
    return 'FRAGILE (split)', pts

cv = {c: class_verdict(c)[0] for c in ('I', 'S')}
if 'PASS' in cv.values():
    verdict = 'PASS-CANDIDATE'
elif all(v == 'FAIL' for v in cv.values() if v != 'NO COUNTED POINTS') and any(v == 'FAIL' for v in cv.values()):
    verdict = 'FAIL'
else:
    verdict = 'FRAGILE'
print(f'class verdicts: I {cv["I"]}, S {cv["S"]}  ->  GL-O VERDICT (frozen rules): {verdict}', flush=True)
for c in ('I', 'S'):
    pts = class_verdict(c)[1]
    print(f'  class {c}: counted {len(pts)}; sides {[r["primary"]["side"] for r in pts]}; '
          f'F1 {[r["F1"] for r in pts]}; F2 {[r["F2"] for r in pts]}', flush=True)
print(f'done in {time.time() - t0:.0f} s', flush=True)


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items() if k not in ('cs', 'g', 'fam')}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, np.bool_):
        return bool(o)
    return o

json.dump(dict(frozen=FROZEN, verdict=verdict, class_verdicts=cv, records=clean(records)),
          open(HERE / 'glo_run_output.json', 'w'), indent=1)
