"""GL-H post-freeze EXPLORATORY reading (deviation D1; cannot change the frozen verdict).
The frozen procedure (plain iteration from F(0.5), 8 steps) found no fixed point. Here the self-consistency condition of
model G is solved directly: parameter s (Sigma Yukawa); sin(theta_d) = X_d/(sin b s) (two signs of cos), y = Y_d/(sin b
cos theta_d); the y_t equation fixes the required up angle theta_u (two solutions); the running with (y, s) gives the
computed theta_u'; fixed points are zeros of wrap(theta_u' - theta_u) (mod pi), refined by brentq in log|s|.
Each fixed point is then put through the frozen chain (S1, S2, ORDER, band, matching, (iv)) with glh_run's code.
Usage: python glh_fp.py k m -> glh_fp_w<k>.jsonl"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glh_lib as L
gr = L.gr
K_, M_ = int(sys.argv[1]), int(sys.argv[2])
sys.argv = [sys.argv[0], '0', '999999']          # import glh_run's functions without running its grid
import importlib.util
spec = importlib.util.spec_from_file_location('glh_run_mod', HERE / 'glh_run.py')
R = importlib.util.module_from_spec(spec)
src = (HERE / 'glh_run.py').read_text(encoding='utf-8').split("fout = open(")[0]
R.__dict__['__file__'] = str(HERE / 'glh_run.py')
exec(compile(src, 'glh_run.py', 'exec'), R.__dict__)
H, S = R.H, R.S

CFGS = [((1.5e15, 1.0, 0.4, 'D'), 1.0, 1.0), ((1.5e15, 1.0, 0.4, 'D'), 0.3, 0.5),
        ((2e15, 3.0, 0.5681, 'D'), 1.0, 1.0), ((1.5e15, 0.3, 0.5681, 'D'), 0.3, 0.5)]
TANB = (1.5, 3.0)
JOBS = [(c, t) for c in CFGS for t in TANB]

def wrap(a):
    return (a + math.pi / 2) % math.pi - math.pi / 2

def theta_of(u):
    return math.atan2(float(u[1].real), float(u[0].real))

def branch_vals(cfg, tanb, s, sgn_cd, which):
    (Lb, lN, fm, pat), rho, sb_ = cfg
    beta = math.atan(tanb); sbt, cbt = math.sin(beta), math.cos(beta)
    sd = L.XD / (sbt * s)
    if abs(sd) >= 1: return None
    cd = sgn_cd * math.sqrt(1 - sd * sd); y = L.YD / (sbt * cd)
    # y_t / cb = y cos(tu) + kq s sin(tu) = R cos(tu - phi)
    A = y; B = L.KQ * s; Rr = math.hypot(A, B); rhs = L.YT / cbt
    if Rr < rhs: return None
    phi = math.atan2(B, A); dlt = math.acos(rhs / Rr)
    tu_req = wrap(phi + (dlt if which == 0 else -dlt))
    info, su, sd_, G = H.run(Lb, lN, rho * lN, sb_, fm, pat, y, s)
    if not info['admissible']: return dict(adm=False, y=y, s=s)
    bl = H.blocks(sd_.sol(math.log(gr.MR)))
    return dict(adm=True, y=y, s=s, cd=cd, sd=sd, beta=beta, tu_req=tu_req, tu=theta_of(bl['u0']),
                res=wrap(theta_of(bl['u0']) - tu_req))

def evaluate(cfg, tanb, y, s, cd, sdv, beta):
    (Lb, lN, fm, pat), rho, sb_ = cfg
    info, su, sd, G = H.run(Lb, lN, rho * lN, sb_, fm, pat, y, s)
    cR = sd.sol(math.log(gr.MR)); bl = H.blocks(cR)
    d = np.array([cd, sdv])
    # orient u0 so that y_t comes out positive
    u0 = bl['u0'] if (y * bl['u0'][0].real + L.KQ * s * bl['u0'][1].real) > 0 else -bl['u0']
    LS = H.light_state(bl['Mu'], bl['Md'], u0, d, beta)
    rec = dict(y=y, s=s, tanb=tanb, d=d.tolist(), u0=u0.real.tolist(), lam_h=LS['lam'], Enorm=LS['Enorm'], M4_eig=LS['eig'],
               S1=LS['lowest'], S2=LS['Enorm'] <= 0.01,
               yt_check=math.cos(beta) * (y * u0[0].real + L.KQ * s * u0[1].real))
    rec['self_consistent'] = bool(rec['S1'] and rec['S2'])
    gw_ok = G is not None and G['B'] > 0 and 'MWR' in G
    rec['GW'] = None if G is None else dict(mustar=G['mustar'], B=G['B'], v=G.get('v'), MWR=G.get('MWR'))
    rec['band'] = bool(gw_ok and gr.BAND[0] <= G['MWR'] <= gr.BAND[1])
    h = np.concatenate([math.cos(beta) * u0, math.sin(beta) * d]); r = H.real_dir(h)
    if gw_ok:
        ts = np.linspace(math.log(G['mustar']), math.log(Lb), 40)
        Lh_min = min(float(sd.sol(t) @ S.M.B.val(r)) for t in ts)
        ff, _ = gr.flat_first(S, G['cs'], nrand=6)
        rec['ORDER'] = dict(Lh_min=Lh_min, minV=ff['minV'], isD5=ff['isD5'], ok=bool(ff['isD5'] and ff['minV'] >= -1e-9 and Lh_min > 0))
        (lD, K, Lh), pres = H.plane(cR, r)
        g, fam = S.unpack(su.sol(math.log(gr.MR)))
        out = dict(Lam_h=Lh, K=K, two_field=4 * (Lh - K * K / (4 * G['B'])))
        out['dl_mf'], out['mf_heavy_min'], _ = H.tree_multifield(cR, r, LS['lam'])
        V1, hmin = H.V1_heavy_fn(cR, g, fam, G['v'], r, LS['lam'], gr.MR)
        a4, sp = L.GLH.quartic_coef(V1, G['v']); out['dl_1loop'] = 4 * a4; out['heavy_min'] = hmin
        out['lam_mR'] = out['two_field'] + out['dl_mf'] + out['dl_1loop']
        out['Mh'], lMt = L.Mh_of(out['lam_mR'])
        out['Mh_two_field_only'] = L.Mh_of(out['two_field'])[0]
        if out['Mh'] is not None: out['stability'] = L.stability(lMt)
        rec['match'] = out
        gs, fams = S.unpack(su.sol(math.log(G['mustar'])))
        rec['iv'] = R.iv_at(G['cs'], gs, fams, G, LS['M4'][:2, 2:], h)
    st = rec.get('match', {}).get('stability')
    rec['admissible'] = bool(rec['self_consistent'] and rec.get('ORDER') and rec['ORDER']['ok'] and rec['band'] and st is not None
                             and (st['stable'] or st['long_lived']))
    return rec

fout = open(HERE / f'glh_fp_w{K_}.jsonl', 'a', encoding='utf-8')
SG = [x * sg for sg in (-1, 1) for x in np.exp(np.linspace(math.log(0.01), math.log(3.0), 12))]
for j, (cfg, tanb) in enumerate(JOBS):
    if j % M_ != K_: continue
    t0 = time.time()
    for sgn_cd in (1, -1):
        for which in (0, 1):
            vals = [(s, branch_vals(cfg, tanb, s, sgn_cd, which)) for s in SG]
            scan = [(s, v['res']) for s, v in vals if v and v.get('adm')]
            fout.write(json.dumps(L.clean(dict(kind='scan', j=j, cfg=str(cfg), tanb=tanb, sgn_cd=sgn_cd, which=which,
                                                    scan=scan))) + '\n'); fout.flush()
            print(f'j {j} {cfg} tanb {tanb} cd {sgn_cd} br {which}: ' + ' '.join(f'{s:+.3f}:{r:+.3f}' for s, r in scan), flush=True)
            for (s1, r1), (s2, r2) in zip(scan, scan[1:]):
                if s1 * s2 <= 0 or r1 * r2 > 0 or abs(r1 - r2) > 1.5:
                    continue
                f = lambda ls: branch_vals(cfg, tanb, math.copysign(math.exp(ls), s1), sgn_cd, which)['res']
                try:
                    ls = brentq(f, math.log(abs(s1)), math.log(abs(s2)), xtol=1e-6)
                except Exception as ex:
                    print('  refine failed', repr(ex), flush=True); continue
                s = math.copysign(math.exp(ls), s1); bv = branch_vals(cfg, tanb, s, sgn_cd, which)
                rec = evaluate(cfg, tanb, bv['y'], s, bv['cd'], bv['sd'], bv['beta'])
                rec.update(kind='fixed_point', j=j, cfg=str(cfg), sgn_cd=sgn_cd, which=which, residual=bv['res'])
                fout.write(json.dumps(L.clean(rec)) + '\n'); fout.flush()
                m = rec.get('match', {}); iv = rec.get('iv', {})
                print(f"  FP s {s:+.5f} y {bv['y']:+.5f} SC {rec['self_consistent']} (S1 {rec['S1']}, |E| {rec['Enorm']:.2e}) band {rec['band']} "
                      f"ORDER {(rec.get('ORDER') or {}).get('ok')} lam_mR {m.get('lam_mR', float('nan')):+.5f} Mh {m.get('Mh')} "
                      f"Div_tree {iv.get('Delta_iv_tree', float('nan')):+.5f} Div_CW {iv.get('Delta_iv_CW', float('nan')):+.5f} adm {rec['admissible']}", flush=True)
    print(f'job {j} done in {time.time() - t0:.0f} s', flush=True)
print('done')
