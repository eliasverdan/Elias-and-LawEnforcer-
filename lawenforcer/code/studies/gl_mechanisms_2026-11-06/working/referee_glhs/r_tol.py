"""Referee GL-HS item 5: the f = 1e-5 near-degeneracy. Are the tiny S1 margins (3e-8 to 4e-6) resolved by the ODE
tolerances? Are the S3 rejections real jumps of R_G (an avoided crossing narrower than the numerical noise)?
For chosen records: the blocks, the S1 margin and R_G at the record's (y, s) with the default tolerances (rtol 1e-9),
with tight tolerances (up rtol 1e-12 atol 1e-15, down rtol 1e-12 atol 1e-16) and with GL-S's original code; and for
S3-rejected roots, R_G across the root along the fixed-tan b curve, plus the two-field part there.
Usage: python r_tol.py -> r_tol_run<N>_output.txt"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import r_common as R

recs = []
for fn in ('B1_w0.jsonl', 'B1_w1.jsonl'):
    for line in open(R.GLHS / 'out' / fn, encoding='utf-8'):
        r = json.loads(line)
        if r.get('kind') == 'solution':
            recs.append(r)
def pick(setting, point, sig, model, tb):
    for r in recs:
        if r['setting'] == setting and r['point'] == point and r['sig'] == sig and r['model'] == model and \
           (r['tb_grid'] == tb or (tb is not None and r['tb_grid'] is not None and abs(r['tb_grid'] - tb) < 1e-12)):
            return r
WANT = [('1e-05H_sc', 'SC', -1, 'G', 0.2), ('1e-05H_mR', 'LO', -1, 'G', 0.1), ('1e-05H_mR', 'HI', -1, 'P', None),
        ('1e-05H_mR', 'LO', 1, 'G', 0.05), ('1e-05H_mR', 'Lc', 1, 'G', 0.2)]       # last two: S3-rejected roots
SC = {}
for kk in range(3):
    d = json.load(open(R.GLMF / 'glw' / 'glw_thr_out' / f'worker{kk}.json'))
    for c in d['combos']:
        if c['fit'] == 'F:0.8' and c.get('sc'):
            SC[tuple(c['case'])] = c['sc']

Pf = R.Ref(fast=True); Po = None
def blocks_at(P, st, y, s, tight=False):
    fm, pat, Lb, mend, g0 = st
    if tight:
        su, adm = P.up(fm, pat, y, s, Lb, g0=g0, mR=mend, rtol=1e-12, atol=1e-15)
    else:
        su, adm = P.up(fm, pat, y, s, Lb, g0=g0, mR=mend)
    c0 = P.c0(1e4, 1.0, 1.0)
    sd = P.down(su, c0, Lb, mR=mend, rtol=(1e-12 if tight else 1e-9), atol=(1e-16 if tight else 1e-13), nsave=200)
    cm = sd.sol(math.log(mend))
    Mu, Md, _ = P.blocks(cm)
    return np.real(Mu), np.real(Md), cm, su, sd

def conds(Mu, Md, y, s, sig, yt, yb, ytau, model):
    f = R.fit_G(y, s, sig, yb, ytau)
    w, U = np.linalg.eigh(Mu); u0 = U[:, 0]
    if y * u0[0] + R.KQ * s * u0[1] < 0:
        u0 = -u0
    wd, Ud = np.linalg.eigh(Md)
    RG = f['cb'] * abs(y * u0[0] + R.KQ * s * u0[1]) - yt
    LS = R.light_state(Mu, Md, u0, f['d'], f['sb'], f['cb'])
    RP = math.degrees(math.acos(min(1.0, abs(float(f['d'] @ Ud[:, 0])))))
    return dict(RG=RG, lam=LS['lam'], S1m=float(min(wd[0], w[1]) - LS['lam']), S1=LS['S1'], E=LS['Enorm'], eig=LS['eig'],
                RP_deg=RP, sig_u=float(u0[1] ** 2), wu=w, wd=wd, LS=LS, f=f, u0=u0)

for want in WANT:
    r = pick(*want)
    if r is None:
        print('not found', want); continue
    st_name = r['setting']; fm = float(st_name.split('_')[0][:-1]); pat = st_name.split('_')[0][-1]
    mend, g0, yt = R.MR, None, R.YT
    if st_name.endswith('_sc'):
        sc = SC[(fm, pat)]; mend = sc['mu_m']; g0 = {'4': sc['g4_match'], 'L': sc['gL_match'], 'R': sc['gL_match']}; yt = sc['yt_match']
    st = (fm, pat, r['Lb'], mend, g0)
    y, s, sig = r['y'], r['s'], r['sig']
    print(f"\n{want}: record y {y:.10f} s {s:.10f}; record S1 margin {min(r['wd'][0], r['wu'][1]) - r['lam_h']:.3e}, "
          f"R_G {r['RG']:.2e}, self-consistent {r['self_consistent']}, fail {r.get('fail')}", flush=True)
    out = {}
    for lab in ('fast default', 'fast tight', 'orig default'):
        if lab == 'orig default':
            if Po is None:
                Po = R.Ref(fast=False)
            P = Po
        else:
            P = Pf
        t0 = time.time()
        Mu, Md, cm, su, sd = blocks_at(P, st, y, s, tight=(lab == 'fast tight'))
        c = conds(Mu, Md, y, s, sig, yt, R.YB, R.YTAU, want[3])
        out[lab] = (Mu, Md, c, cm, su, sd)
        print(f"  [{lab}] Mu {np.round(Mu.ravel()[[0, 3, 1]], 11).tolist()} Md {np.round(Md.ravel()[[0, 3, 1]], 11).tolist()} | "
              f"S1 margin {c['S1m']:+.4e} (S1 {c['S1']}) R_G {c['RG']:+.3e} |E| {c['E']:.3e} sig_u {c['sig_u']:.4f} "
              f"M4 spread {c['eig'][-1] - c['eig'][0]:.2e} ({time.time() - t0:.1f} s)", flush=True)
    a, b = out['fast default'][0], out['fast tight'][0]
    print(f"  block change default -> tight: Mu {np.abs(a - b).max():.2e}, Md {np.abs(out['fast default'][1] - out['fast tight'][1]).max():.2e}; "
          f"fast vs orig: Mu {np.abs(a - out['orig default'][0]).max():.2e}", flush=True)
    # the two-field part at this point (tight blocks)
    Mu, Md, c, cm, su, sd = out['fast tight']
    rdir = Pf.real_dir(c['LS']['h'][:2], c['LS']['h'][2:])
    Lam = Pf.V4(cm, rdir); K = c['lam'] / 2
    gw = Pf.gw(sd, su, mR=mend)
    print(f"  two-field part (tight): Lam_h {Lam:.5f} K {K:.5f} B {gw['B']:.6f} -> {4 * (Lam - K * K / (4 * gw['B'])):+.5f}", flush=True)
    if r.get('fail') == 'S3':
        # R_G along the fixed-tan b curve across the record's root, tight tolerances
        XD, YD = R.branch(sig); tb = r['tb_grid']; sb = tb / math.sqrt(1 + tb * tb)
        u_rec = y * abs(XD) / (s * YD)
        print(f'  R_G across the root (tan b {tb}, u_rec {u_rec:.12f}), tight:', flush=True)
        for du in (-1e-4, -1e-6, -1e-8, -1e-10, 1e-10, 1e-8, 1e-6, 1e-4):
            u = u_rec * (1 + du); q = math.sqrt(1 + u * u)
            yy, ss = YD * q / sb, abs(XD) * q / (sb * u)
            Mu2, Md2, *_ = blocks_at(Pf, st, yy, ss, tight=True)
            c2 = conds(Mu2, Md2, yy, ss, sig, yt, R.YB, R.YTAU, 'G')
            print(f"     du/u {du:+.0e}: R_G {c2['RG']:+.3e} sigma share of u0 {c2['sig_u']:.6f} (wu1 - wu0 {c2['wu'][1] - c2['wu'][0]:.2e}, "
                  f"phi-sigma entry {Mu2[0, 1]:+.2e}) S1 margin {c2['S1m']:+.2e}", flush=True)
print('done')
