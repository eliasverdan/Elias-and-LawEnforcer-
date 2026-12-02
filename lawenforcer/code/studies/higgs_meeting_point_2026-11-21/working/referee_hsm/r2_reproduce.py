"""Referee of Test HSM, script 2: independent re-evaluation of recorded solutions (and pocket / tan b -> 1 probes).

Imports glhs_lib read-only for the engine only: Evaluator.at (up-run, down-run, blocks at the matching scale, GW point),
the field-space embedding H.real_dir, the basis values S.M.B.val, the gauge mass matrix, and (labelled "library") the
matching corrections dl_mf / dl_1loop and the SM-side conversion. Everything else is re-implemented here:
 - the Setting is rebuilt from MP-SC's F:0.8 one-loop record and Check SO's t0* (own reading of the files);
 - the light state: u0 from a real eigen-decomposition of M_u, the branch data, d, tan b, lam_h, the rank-one E built
   explicitly, the 4 x 4 matrix M4 diagonalised directly (S1 and its margin from the eigenvalues), |E|, R_G, R_P and
   the b / tau fit;
 - the GW coefficients A, B from the one-loop potential along n_D5 evaluated twice (log-coefficient extraction), the
   extended-convention v and M_WR from them;
 - Lam_h, K_plane and lam_D5 from an own least-squares fit of V_4 on the (n_D5, r) plane with all five quartic
   monomials (the odd ones must vanish), K = K_plane + (lam_h - h.blockdiag.h)/2, the two-field part;
 - ORDER's Lam_h(mu) > 0 along r at 40 scales (not the multistart).
Usage (from this folder): py -3.11 r2_reproduce.py <job> [<job> ...]     jobs: see JOBS below.
"""
import glob
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np   # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
WK = HERE.parent
NOTES = WK.parents[1]
GLHS = NOTES / 'gl_mechanisms_2026-11-06' / 'glhs'
MPSC = NOTES / 'meeting_point_sc_2026-11-21' / 'working'
sys.path.insert(0, str(GLHS))
import glhs_lib as G   # noqa: E402  (read-only)

KQ, KL = 1 / math.sqrt(12.0), -3 / math.sqrt(12.0)     # own constants (gls_rg's are compared below)
assert abs(KQ - G.KQ) < 1e-15 and abs(KL - G.KL) < 1e-15
T0STAR = {'D': 0.748, 'S': 0.548, 'H': 0.459}             # Check SO, so_analyze_run1_output.txt, F:0.8
B1C = 3.2423
MR = 4.518e13

# ------------------------------------------------------------------ own setting
def mpsc(fm, pat):
    hits = []
    for fn in sorted(glob.glob(str(MPSC / 'mpsc_points_w*.jsonl'))):
        for line in open(fn, encoding='utf-8'):
            q = json.loads(line)
            if q['which'] == '1L' and q['fit'] == 'F:0.8' and abs(q['case'][0] - fm) < 1e-12 and q['case'][1] == pat:
                hits.append(q)
    assert len(hits) == 1
    return hits[0]


def setting(name):
    tag, _, t = name.split('_')
    fm, pat = float(tag[:-1]), tag[-1]
    q = mpsc(fm, pat)
    st = G.Setting(fm, pat, mend=q['mu_m'], g0={'4': q['g4_match'], 'L': q['gL_match'], 'R': q['gL_match']},
                   yt=q['yt_match'], label='mu_m')
    lN = 1e4 if t == 't0' else 1.0 / (B1C * T0STAR[pat])
    return st, q['Lstar'], lN


def record(name, sig, model, tbg, y4):
    for line in open(WK / 'out' / f'{name}.jsonl', encoding='utf-8'):
        r = json.loads(line)
        if (r['kind'] == 'solution' and r['sig'] == sig and r['model'] == model and r['tb_grid'] == tbg
                and abs(r['y'] - y4) < 6e-5):
            return r
    raise KeyError((name, sig, model, tbg, y4))


# ------------------------------------------------------------------ own light state
def branch(sig, yb, ytau):
    XD = (yb - sig * ytau) / (KQ - KL)
    return XD, yb - KQ * XD


def light(Mu, Md, y, s, sig, st, model):
    Mu = np.array([[Mu[0], Mu[2]], [Mu[2], Mu[1]]]); Md = np.array([[Md[0], Md[2]], [Md[2], Md[1]]])
    wu, Uu = np.linalg.eigh(Mu); u0 = Uu[:, 0].copy()
    if y * u0[0] + KQ * s * u0[1] < 0:
        u0 = -u0
    wd, Ud = np.linalg.eigh(Md); d0 = Ud[:, 0]
    XD, YD = branch(sig, st.yb, st.ytau)
    a, b = YD / y, XD / s
    sb = math.hypot(a, b); cb = math.sqrt(1 - sb * sb); tb = sb / cb
    d = np.array([a / sb, b / sb])
    dMd = d @ Md @ d
    lam = (sb * sb * dMd - cb * cb * wu[0]) / (sb * sb - cb * cb)
    x = tb * ((lam * np.eye(2) - Md) @ d)
    E = np.outer(u0, x)
    M4 = np.block([[Mu, E], [E.T, Md]])
    w4 = np.linalg.eigvalsh(M4)
    h = np.concatenate([cb * u0, sb * d])
    resid = float(np.linalg.norm(M4 @ h - lam * h))
    lowest = bool(lam <= w4[0] + 1e-12)
    others = sorted(w4, key=lambda v: abs(v - lam))[1:] if lowest else list(w4)
    margin = (min(others) - lam) if lowest else (w4[0] - lam)
    RG = cb * abs(y * u0[0] + KQ * s * u0[1]) - st.yt
    yb_f = sb * (y * d[0] + KQ * s * d[1]); ytau_f = sb * (y * d[0] + KL * s * d[1])
    ang = lambda v: (math.atan2(v[1], v[0]) + math.pi / 2) % math.pi - math.pi / 2
    RP = (ang(d) - ang(d0) + math.pi / 2) % math.pi - math.pi / 2
    S3 = abs(RG) < 1e-8 and (model != 'P' or abs(RP) < 1e-8) and abs(abs(yb_f) - st.yb) < 1e-10 and \
        abs(abs(ytau_f) - st.ytau) < 1e-10
    hbd = float(h @ np.block([[Mu, np.zeros((2, 2))], [np.zeros((2, 2)), Md]]) @ h)
    return dict(u0=u0, d=d, d0=d0, tb=tb, sb=sb, cb=cb, lam=float(lam), E=E, Enorm=float(np.linalg.norm(x)),
                M4eig=w4, h=h, resid=resid, S1=lowest, S1m=float(margin), RG=float(RG), RP=float(RP),
                yb_f=float(yb_f), ytau_f=float(ytau_f), S3=bool(S3), hbd=hbd, sigma_u=float(u0[1] ** 2),
                phi_h=float(cb * cb * u0[0] ** 2 + sb * sb * d[0] ** 2), wu=wu, wd=wd)


# ------------------------------------------------------------------ own GW coefficients and plane fit
def gw_own(hs, c, g, fam, tm):
    n = hs.S.nD5
    V1 = lambda a: G.V1_full(hs, a * n, c, g, fam, 1.0)
    A = V1(1.0); B = V1(math.sqrt(math.e)) / math.e ** 2 - A
    lam = float(c @ hs.S.vD5)
    out = dict(A=A, B=B, lamD5=lam)
    if B > 0:
        v = math.exp(tm - (lam + A) / (2 * B) - 0.25)
        M2 = hs.C.mass2(v * n, {0: g['4'], 1: g['L'], 2: g['R']})
        out.update(v=v, MWR=math.sqrt(M2[18, 18]))
    return out


PTS = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1), (0.5, 1.5), (1.5, -0.5), (-1, 0.7), (0.3, -1.2), (0.8, 0.8)]


def plane_own(hs, c, rdir):
    n = hs.S.nD5; Bb = hs.S.M.B
    M = np.array([[a ** 4, a ** 3 * b, a * a * b * b, a * b ** 3, b ** 4] for a, b in PTS], float)
    yv = np.array([c @ Bb.val(a * n + b * rdir) for a, b in PTS])
    co, *_ = np.linalg.lstsq(M, yv, rcond=None)
    return dict(lamD5=co[0], odd1=co[1], K_plane=co[2], odd3=co[3], Lam_h=co[4],
                res=float(np.linalg.norm(M @ co - yv) / np.linalg.norm(yv)))


def ew(lam, mend):
    lam_min = G.lam_at(1e-4, mend)
    l125 = 0.12604 - 0.00004 * (172.57 - 173.34) + (125.0 - 125.15) * 0.00206
    return lam_min, G.lam_at(l125, mend), G.Mh_of_at(lam, mend)


# ------------------------------------------------------------------ one evaluation
def evaluate(hs, ev, name, sig, model, y, s, rec=None, full=True, label=''):
    t1 = time.time()
    st, Lb, lN = setting(name)
    r = ev.at(st, Lb, (1.0, 1.0), y, s, want_gw=True, lN=lN)
    print(f'=== {label} {name} sig {sig:+d} {model}: y {y:.10f} s {s:.10f}  (Lb {Lb:.6e}, lambda_0 {lN:.6g}, '
          f'mu_m {st.mend:.6e})', flush=True)
    if not r['adm']:
        print('   S4 FAILS (inadmissible)'); return None
    LS = light(r['Mu'], r['Md'], y, s, sig, st, model)
    out = dict(name=name, sig=sig, model=model, y=y, s=s, LS={k: v for k, v in LS.items() if not isinstance(v, np.ndarray)})
    print(f"   blocks Mu {r['Mu']}  Md {r['Md']}")
    print(f"   own: tb {LS['tb']:.6g} lam_h {LS['lam']:.10f} |E| {LS['Enorm']:.4e} M4 eig {np.round(LS['M4eig'], 10).tolist()} "
          f"resid {LS['resid']:.1e}")
    print(f"   own: S1 {LS['S1']} (margin {LS['S1m']:+.3e}) RG {LS['RG']:+.2e} RP {LS['RP']:+.2e} yb_fit {LS['yb_f']:.9f} "
          f"(yb {st.yb:.9f}) ytau_fit {LS['ytau_f']:+.9f} (ytau {st.ytau:.9f}) S3 {LS['S3']} sigma_u {LS['sigma_u']:.4f} "
          f"phi share of h {LS['phi_h']:.4f}; wu {np.round(LS['wu'], 9).tolist()} wd {np.round(LS['wd'], 9).tolist()}")
    gw = r['gw']
    tm = math.log(st.mend)
    go = gw_own(hs, gw['c_e'], gw['g'], gw['fam'], math.log(gw['mu_e']))
    print(f"   GW (engine): conv {gw['conv']} mu_e {gw['mu_e']:.6e} A {gw['A']:.6e} B {gw['B']:.8f} v {gw['v']} "
          f"MWR {gw['MWR']} lam_D5(mu_e) {gw.get('lam_D5')}")
    print(f"   GW (own)   : A {go['A']:.6e} B {go['B']:.8f} lam_D5 {go['lamD5']:.6e} v {go.get('v')} MWR {go.get('MWR')}  "
          f"-> MWR/4.518e13 {go.get('MWR', float('nan')) / MR:.5f}, MWR/mu_m {go.get('MWR', float('nan')) / st.mend:.5f}, "
          f"band [0.6, 1.7] x 4.518e13: {G.BAND[0] <= go.get('MWR', -1) <= G.BAND[1]}")
    out['GW'] = dict(conv=gw['conv'], B=gw['B'], MWR=gw['MWR'], B_own=go['B'], MWR_own=go.get('MWR'))
    rdir = hs.H.real_dir(LS['h'].astype(complex))
    c_m = r['c_m']
    pl = plane_own(hs, c_m, rdir)
    (lD, Kp, Lh), pres = hs.H.plane(c_m, rdir)
    K = pl['K_plane'] + (LS['lam'] - LS['hbd']) / 2
    B = gw['B']
    tf = 4 * (pl['Lam_h'] - K * K / (4 * B))
    print(f"   plane (own 5-monomial fit): lam_D5 {pl['lamD5']:.8f} K_plane {pl['K_plane']:.8f} Lam_h {pl['Lam_h']:.8f} "
          f"odd {pl['odd1']:+.1e} {pl['odd3']:+.1e} res {pl['res']:.1e}; engine H.plane: {lD:.8f} {Kp:.8f} {Lh:.8f}")
    print(f"   K_plane - hbd/2 {pl['K_plane'] - LS['hbd'] / 2:+.2e}; K {K:.8f} (lam_h/2 {LS['lam'] / 2:.8f}); "
          f"K^2/4B {K * K / (4 * B):.6f}; two-field 4[Lam_h - K^2/4B] = {tf:+.6f}")
    out.update(two_field=tf, Lam_h=pl['Lam_h'], K=K)
    # ORDER's along-r part
    sd = r['sd']
    ts = np.linspace(math.log(gw['mu_e']), math.log(Lb), 40)
    Lh_min = min(float(sd.sol(t) @ hs.S.M.B.val(rdir)) for t in ts)
    print(f"   ORDER along r: min Lam_h(mu) on [mu_e, Lb] = {Lh_min:.6f}")
    lam_min, lam125, _ = ew(0.0, st.mend)
    print(f"   SM side (library): EW vacuum needs lambda(mu_m) > {lam_min:.5f}; M_h = 125 GeV needs {lam125:.5f}")
    if full:
        Eh = hs.E_hess(LS['E'].astype(complex))
        dmf, mfmin, _ = G.tree_multifield_E(hs, c_m, rdir, LS['lam'], Eh)
        g_m, fam_m = hs.unpack(r['su'].sol(tm))
        V1, hmin = G.V1_heavy_E(hs, c_m, g_m, fam_m, gw['v'], rdir, LS['lam'], st.mend, LS['E'].astype(complex))
        a4, sp = G.L.GLH.quartic_coef(V1, gw['v'])
        lam = tf + dmf + 4 * a4
        Mh, lMt = G.Mh_of_at(lam, st.mend)
        stb = G.stability_at(lMt, st.mend) if Mh is not None else None
        print(f"   matching (library dl's): dl_mf {dmf:+.2e} dl_1loop {4 * a4:+.6f} (spread {4 * sp:.1e}) -> lambda(mu_m) "
              f"{lam:+.6f}; M_h {Mh}; stability {stb}")
        out.update(dl_mf=dmf, dl_1loop=4 * a4, lam_mR=lam, Mh=Mh, stability=stb)
    if rec is not None:
        m = rec.get('match') or {}
        cmp = [('lam_h', LS['lam'], rec.get('lam_h')), ('|E|', LS['Enorm'], rec.get('Enorm')),
               ('tanb', LS['tb'], rec.get('tanb')), ('RG', LS['RG'], rec.get('RG')),
               ('B', B, rec['GW']['B']), ('B_own', go['B'], rec['GW']['B']), ('MWR_own', go.get('MWR'), rec['GW']['MWR']),
               ('Lam_h', pl['Lam_h'], m.get('Lam_h')), ('K', K, m.get('K')), ('two_field', tf, m.get('two_field')),
               ('lam_mR', out.get('lam_mR'), m.get('lam_mR'))]
        print('   vs record: ' + '; '.join(
            f"{nm} {a:.6g}/{b:.6g} ({(abs(a - b) / max(abs(b), 1e-300)):.1e})" if (a is not None and b is not None)
            else f"{nm} {a}/{b}" for nm, a, b in cmp))
        s1rec = rec.get('S1'); print(f"   vs record: S1 own {LS['S1']} rec {s1rec}; S3 own {LS['S3']} rec {rec.get('S3')}; "
                                     f"SC own {LS['S1'] and LS['Enorm'] <= 0.01 and LS['S3']} rec {rec.get('self_consistent')}; "
                                     f"band rec {rec.get('band')}; Mh rec {m.get('Mh')}")
    print(f'   ({time.time() - t1:.0f} s)', flush=True)
    return out


JOBS = {
    # recorded self-consistent solutions
    'T1': ('1e-05H_mpsc_t0', 1, 'G', 0.8, 0.58726),
    'T2': ('1e-05H_mpsc_t0', -1, 'G', 0.02, 0.47994),
    'T3': ('1e-05H_mpsc_t1', -1, 'G', 0.5, 0.60692),
    'T4': ('1e-05H_mpsc_t1', -1, 'P', None, 0.61138),
    # refined candidates that failed S1 (cases D, S) and the large-s root at H, t0*
    'T5': ('0.5681D_mpsc_t0', 1, 'G', 0.02, 0.36330),
    'T6': ('0.5681S_mpsc_t1', -1, 'P', None, 0.60243),
    'T8': ('1e-05H_mpsc_t1', 1, 'G', 0.02, 0.36071),
    # an S3 rejection on the crossing at t0*
    'T7': ('1e-05H_mpsc_t1', 1, 'G', 0.2, 0.60693),
}

if __name__ == '__main__':
    T0 = time.time()
    hs = G.HS(); ev = G.Evaluator(hs)
    print(f'engine built in {time.time() - T0:.0f} s', flush=True)
    for job in sys.argv[1:]:
        name, sig, model, tbg, y4 = JOBS[job]
        rec = record(name, sig, model, tbg, y4)
        full = job not in ('T7',)
        evaluate(hs, ev, name, sig, model, rec['y'], rec['s'], rec=rec, full=full, label=job)
        if job == 'T7':
            # is R_G continuous through the refined root? sample it along model G's curve at fixed tan b
            st, Lb, lN = setting(name)
            XD, YD = branch(sig, st.yb, st.ytau)
            # recover u from (y, s): y = YD sqrt(1+u^2)/sb, s = |XD| sqrt(1+u^2)/(sb u)  ->  u = |XD| y / (YD s)
            u = abs(XD) * rec['y'] / (YD * rec['s'])
            for dl in (-1e-4, -1e-6, -1e-8, -1e-10, 0.0, 1e-10, 1e-8, 1e-6, 1e-4):
                yy, ss = G.yt_s_of_u(sig, 0.2, u * math.exp(dl), st.yb, st.ytau)
                rr = ev.at(st, Lb, (1.0, 1.0), float(yy), float(ss), want_gw=False, lN=lN)
                LS = light(rr['Mu'], rr['Md'], float(yy), float(ss), sig, st, 'G')
                print(f'   T7 scan: d ln u {dl:+.0e}: RG {LS["RG"]:+.3e} sigma_u {LS["sigma_u"]:.5f} S1m {LS["S1m"]:+.2e} '
                      f'|E| {LS["Enorm"]:.2e} Mu_pp-Mu_ss {rr["Mu"][0] - rr["Mu"][1]:+.3e} Mu_ps {rr["Mu"][2]:+.3e}', flush=True)
    print(f'done in {time.time() - T0:.0f} s', flush=True)
