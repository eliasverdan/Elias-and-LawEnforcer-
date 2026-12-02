"""Test HSM (protocol ../PROTOCOL_HSM.txt, frozen 2026-11-21T16:06:00Z; witness FREEZE_WITNESS_HSM.txt).

What it runs: GL-HS's search and chain at Test MP-SC's meeting-point fixed points, boundary B1, at the strong limit and
at t0*.
 - The functions chain() and search() are copied from N/gl_mechanisms_2026-11-06/glhs/glhs_run.py l.95-289, with only
   these changes:
   - the start coupling lN is an argument (glhs_run used its global LN = 1e4);
   - the survivor flags and FORCE_SC are dropped;
   - emit() writes to this folder.
 - GL-H's plain-iteration control and the NB/SEC passes are not run.
 - glhs_lib is imported read-only, and its own frozen prefix is asserted.

EXPECTED OUTCOME (written before the first run; the protocol's H1-H6):
 - control: the copied chain reproduces GL-HS's recorded self-consistent _sc solution to relative 1e-8;
 - t0 = 0: Higgs window EMPTY; t0*: EMPTY;
 - self-consistent solutions (S1-S4) at case H only, on the tan b grid;
 - every self-consistent solution's two-field part is negative: about -0.25 to -0.10 at t0 = 0, less negative at t0*;
 - any admissible M_h is below 122 GeV.

Usage (from this folder, py -3.11):
  hsm_run.py control
  hsm_run.py run <i> <t>     i = 0, 1, 2 (cases D, S, H); t = 0 (lambda_N = 1e4) or 1 (t0*)
Records: out/<setting>.jsonl; maps/<setting>.npz; stdout to hsm_*_run1_output.txt.
"""
import glob
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
GLM = NOTES / 'gl_mechanisms_2026-11-06'
GLHS_DIR = GLM / 'glhs'
MPSC_DIR = NOTES / 'meeting_point_sc_2026-11-21' / 'working'
sys.path.insert(0, str(GLHS_DIR))
import glhs_lib as G   # noqa: E402

FROZEN = G.assert_frozen()
L, W, gr = G.L, G.W, G.gr
(HERE / 'maps').mkdir(exist_ok=True)
(HERE / 'out').mkdir(exist_ok=True)

B1 = (1.0, 1.0)
R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
T0STAR = {'D': 0.748, 'S': 0.548, 'H': 0.459}
B1COEF = 3.2423

hs = G.HS(); S = hs.S; H = hs.H
ev = G.Evaluator(hs)
FLAT = {}
_FOUT = {'f': None}


def emit(rec):
    _FOUT['f'].write(json.dumps(G.clean(rec)) + '\n'); _FOUT['f'].flush()


# ---------------------------------------------------------------- the chain (glhs_run.py l.95-187, lN an argument)
def chain(st, sname, plabel, Lb, cfg, sig, y, s, model, tb_grid, lN):
    t0 = time.time()
    r = ev.at(st, Lb, cfg, y, s, want_gw=True, lN=lN)
    rec = dict(kind='solution', setting=sname, point=plabel, Lb=Lb, cfg=cfg, sig=sig, model=model, tb_grid=tb_grid, y=y,
               s=s, lN=lN)
    if not r['adm']:
        rec.update(S4=False, self_consistent=False, fail='S4'); return rec
    Mu = tuple(np.array([x]) for x in r['Mu']); Md = tuple(np.array([x]) for x in r['Md'])
    c = {k: (float(v[0]) if isinstance(v, np.ndarray) else v) for k, v in
         G.conditions(Mu, Md, np.array([y]), np.array([s]), sig, st.yt, st.yb, st.ytau).items()}
    bl = r['bl']; beta = math.atan(c['tb']); d = np.array([c['cd'], c['sd']])
    LS, u0 = G.light_from(hs, bl, d, beta, y, s)
    cb, sb = math.cos(beta), math.sin(beta)
    yt_e = cb * (y * u0[0].real + G.KQ * s * u0[1].real)
    yb_e = sb * (y * d[0] + G.KQ * s * d[1]); ytau_e = sb * (y * d[0] + G.KL * s * d[1])
    rec.update(S4=True, tanb=c['tb'], beta=beta, d=d.tolist(), u0=u0.real.tolist(), d0=[c['cd0'], c['sd0']],
               wu=[c['wu0'], c['wu1']], wd=[c['wd0'], c['wd1']], lam_h=LS['lam'], M4_eig=LS['eig'], Enorm=LS['Enorm'],
               S1=bool(LS['lowest']), S1_closed=bool(c['S1']), S2=bool(LS['Enorm'] <= 0.01), RG=c['RG'], RP=c['RP'],
               yt_fit=yt_e, yb_fit=yb_e, ytau_fit=ytau_e, sigma_u=float(u0[1].real ** 2), ls_resid=LS['resid'],
               masses_GeV=dict(mt=abs(yt_e) * gr.V_EW, mb=abs(yb_e) * gr.V_EW, mtau=abs(ytau_e) * gr.V_EW),
               imag=r['imag'], down_ok=r['down_ok'])
    S3 = abs(c['RG']) < 1e-8 and (model != 'P' or abs(c['RP']) < 1e-8) and abs(abs(yb_e) - st.yb) < 1e-10 and \
        abs(abs(ytau_e) - st.ytau) < 1e-10
    rec['S3'] = bool(S3)
    rec['self_consistent'] = bool(rec['S1'] and rec['S2'] and S3)
    gw = r['gw']
    rec['GW'] = dict(conv=gw['conv'], mu_e=gw['mu_e'], B=gw['B'], v=gw['v'], MWR=gw['MWR'], A=gw['A'])
    gw_ok = gw['B'] > 0 and gw['MWR'] is not None
    rec['band'] = bool(gw_ok and G.BAND[0] <= gw['MWR'] <= G.BAND[1])
    if not rec['self_consistent']:
        rec['fail'] = 'S1' if not rec['S1'] else ('S2' if not rec['S2'] else 'S3')
        rec['sec'] = round(time.time() - t0, 1)
        return rec
    h = LS['h']; rdir = H.real_dir(h); E = LS['M4'][:2, 2:]
    c_m = r['c_m']
    # ORDER
    if gw_ok:
        ts = np.linspace(math.log(gw['mu_e']), math.log(Lb), 40)
        Lh_min = min(float(r['sd'].sol(t) @ S.M.B.val(rdir)) for t in ts)
        key = (sname, plabel, cfg)
        if key not in FLAT:
            ff, _ = gr.flat_first(S, gw['c_e'], nrand=6)
            FLAT[key] = dict(minV=float(ff['minV']), isD5=bool(ff['isD5']), from_sol=dict(sig=sig, model=model, y=y, s=s))
        ff = FLAT[key]
        rec['ORDER'] = dict(Lh_min=Lh_min, minV=ff['minV'], isD5=ff['isD5'], multistart_from=ff['from_sol'],
                            ok=bool(ff['isD5'] and ff['minV'] >= -1e-9 and Lh_min > 0))
    else:
        rec['ORDER'] = None
    # matching at the matching scale (GL-HS protocol s.2.5)
    (lD, Kp, Lh), pres = H.plane(c_m, rdir)
    hbd = float(np.real(h.conj() @ np.block([[bl['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bl['Md']]]) @ h))
    Kf = Kp + (LS['lam'] - hbd) / 2
    out = dict(Lam_h=Lh, K_plane=Kp, K=Kf, hbd=hbd, lam_D5=lD, plane_res=pres)
    if gw_ok:
        out['two_field'] = 4 * (Lh - Kf * Kf / (4 * gw['B']))
        out['two_field_GLH'] = 4 * (Lh - Kp * Kp / (4 * gw['B']))
    rec['match'] = out
    full = bool(gw_ok and rec['band'] and rec['ORDER'] and rec['ORDER']['ok'])
    if full:
        Eh = hs.E_hess(E)
        out['dl_mf'], out['mf_heavy_min'], out['r_mass_tuned'] = G.tree_multifield_E(hs, c_m, rdir, LS['lam'], Eh)
        g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
        V1, hmin = G.V1_heavy_E(hs, c_m, g_m, fam_m, gw['v'], rdir, LS['lam'], st.mend, E)
        a4, sp = L.GLH.quartic_coef(V1, gw['v'])
        out['dl_1loop'] = 4 * a4; out['dl_1loop_spread'] = 4 * sp; out['heavy_min'] = hmin
        lam = out['two_field'] + out['dl_mf'] + out['dl_1loop']
        out['lam_mR'] = lam
        Mh, lMt = G.Mh_of_at(lam, st.mend)
        out['Mh'] = Mh; out['lam_Mt'] = lMt
        out['Mh_two_field_only'] = G.Mh_of_at(out['two_field'], st.mend)[0]
        out['Mh_GLH_K'] = G.Mh_of_at(out['two_field_GLH'] + out['dl_mf'] + out['dl_1loop'], st.mend)[0]
        if Mh is not None:
            out['stability'] = G.stability_at(lMt, st.mend)
        rec['match'] = out
        rec['iv'] = G.iv_at(hs, gw['c_e'], gw['g'], gw['fam'], gw, E)
        ble = H.blocks(gw['c_e'])
        M4e = np.block([[ble['Mu'], E], [E.conj().T, ble['Md']]])
        we, Ue = np.linalg.eigh(M4e); he = Ue[:, 0]; re_ = H.real_dir(he)
        (lDe, Kpe, Lhe), _ = H.plane(gw['c_e'], re_)
        hbde = float(np.real(he.conj() @ np.block([[ble['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), ble['Md']]]) @ he))
        Ke = Kpe + (float(we[0]) - hbde) / 2
        tf = W.GLW.two_field(gw['B'], Ke, Lhe)
        rec['twofield_mu_e'] = dict(K=Ke, Lam_h=Lhe, lam_local=Lhe - Ke * Ke / (4 * gw['B']), D5_global=tf['D5_global'],
                                    V_min=tf['V_min'], V_D5=tf['V_D5'], V_baxis=tf['V_baxis'],
                                    overlap_with_h=float(abs(he.conj() @ h)))
    ev_ = rec.get('match', {}); stb = ev_.get('stability')
    rec['admissible'] = bool(rec['self_consistent'] and rec['ORDER'] and rec['ORDER']['ok'] and rec['band'] and
                             ev_.get('Mh') is not None and stb is not None and (stb['stable'] or stb['long_lived']))
    rec['near_F08'] = bool(abs(y - 1.165188) <= 0.3 and 0.1 <= abs(s) <= 0.5)
    rec['sec'] = round(time.time() - t0, 1)
    return rec


# ---------------------------------------------------------------- the search (glhs_run.py l.218-289, lN an argument)
def search(st, sname, plabel, Lb, cfg, mp, k, lN):
    ip = G.InterpLocal(mp, k)
    adm_k = mp['adm'][:, :, k]
    edge = dict(y_edge=bool(adm_k[-1, :].any()), s_edge=bool(adm_k[:, -1].any()))
    seed = int(sum(ord(ch) * (i + 1) for i, ch in enumerate(f'{sname}|{plabel}|{cfg}')))
    verr = G.validate_interp(ip, ev, st, Lb, cfg, n=12, seed=seed, lN=lN)
    mS1 = max(3 * verr['S1m'], 1e-4); mE = max(3 * verr['E'], 5e-4); mRG = max(3 * verr['RG'], 2e-3)
    summary = dict(kind='search', setting=sname, point=plabel, Lb=Lb, cfg=cfg, lN=lN, adm_fraction=float(adm_k.mean()),
                   domain_edge_admissible=edge, conv_M1=int((mp['conv'][:, :, k] == 1).sum()),
                   conv_EXT=int((mp['conv'][:, :, k] == 2).sum()),
                   MWR_range=[float(np.nanmin(mp['MWR'][:, :, k])), float(np.nanmax(mp['MWR'][:, :, k]))]
                   if np.isfinite(mp['MWR'][:, :, k]).any() else None, nroots={}, nrefined=0, nSC=0, nadm=0,
                   interp_errors=verr, margins=dict(S1=mS1, E=mE, RG=mRG))
    sols = []
    for sig in (1, -1):
        allroots = []
        for tb in G.TB_GRID:
            for br in G.roots_G(ip, sig, tb, Lb, st.yt, st.yb, st.ytau, near=mRG):
                ua, ub, flag = br
                um = math.sqrt(ua * ub)
                yv, sv = G.yt_s_of_u(sig, tb, um, st.yb, st.ytau)
                Mu_, Md_ = ip.blocks(np.array([float(yv)]), np.array([float(sv)]))
                ci = G.conditions(Mu_, Md_, np.array([float(yv)]), np.array([float(sv)]), sig, st.yt, st.yb, st.ytau)
                allroots.append(dict(tb=tb, ua=ua, ub=ub, flag=flag, y=float(yv), s=float(sv), S1=bool(ci['S1'][0]),
                                     S1_margin=float(ci['S1_margin'][0]), E=float(ci['Enorm'][0]),
                                     sigma_u=float(ci['su'][0] ** 2)))
        summary['nroots'][f'G{sig:+d}'] = len(allroots)
        near = [rt for rt in allroots if rt['S1_margin'] > -mS1 and rt['E'] < 0.01 + mE]
        others = [rt for rt in allroots if rt not in near and rt['flag'] != 'near'][:2]
        emit(dict(kind='roots', setting=sname, point=plabel, Lb=Lb, cfg=cfg, sig=sig, model='G', roots=allroots,
                  n_near=len(near), validation=[(rt['tb'], rt['y'], rt['s']) for rt in others]))
        for rt in near + others:
            yy = G.refine_G(ev, st, Lb, cfg, sig, rt['tb'], rt['ua'], rt['ub'], lN, flag=rt['flag'])
            summary['nrefined'] += 1
            if yy is None:
                emit(dict(kind='refine_fail', setting=sname, point=plabel, Lb=Lb, cfg=cfg, sig=sig, model='G', tb=rt['tb'],
                          interp=rt, validation=rt in others))
                continue
            rec = chain(st, sname, plabel, Lb, cfg, sig, yy[0], yy[1], 'G', rt['tb'], lN)
            rec['interp'] = rt; rec['validation'] = rt in others
            emit(rec); sols.append(rec)
            print(f"   {sname} sig {sig:+d} G tb {rt['tb']}: y {yy[0]:.5f} s {yy[1]:.5f} SC {rec.get('self_consistent')} "
                  f"(S1 {rec.get('S1')} |E| {rec.get('Enorm', float('nan')):.2e}) adm {rec.get('admissible')} "
                  f"two_field {rec.get('match', {}).get('two_field')} Mh {rec.get('match', {}).get('Mh')} ({rec.get('sec')} s)",
                  flush=True)
        candP = G.cands_P(ip, sig, Lb, yt=st.yt, yb=st.yb, ytau=st.ytau)
        summary['nroots'][f'P{sig:+d}'] = len(candP)
        emit(dict(kind='roots', setting=sname, point=plabel, Lb=Lb, cfg=cfg, sig=sig, model='P', roots=candP))
        for (y0, s0) in candP:
            yy = G.refine_P(ev, st, Lb, cfg, sig, y0, s0, lN)
            summary['nrefined'] += 1
            if yy is None:
                emit(dict(kind='refine_fail', setting=sname, point=plabel, Lb=Lb, cfg=cfg, sig=sig, model='P', interp=[y0, s0]))
                continue
            rec = chain(st, sname, plabel, Lb, cfg, sig, yy[0], yy[1], 'P', None, lN)
            rec['interp'] = [y0, s0]
            emit(rec); sols.append(rec)
            print(f"   {sname} sig {sig:+d} P: y {yy[0]:.5f} s {yy[1]:.5f} tanb {rec.get('tanb')} SC "
                  f"{rec.get('self_consistent')} adm {rec.get('admissible')} two_field {rec.get('match', {}).get('two_field')} "
                  f"Mh {rec.get('match', {}).get('Mh')}", flush=True)
        M = G.mesh_eval(ip, sig, Lb, yt=st.yt, yb=st.yb, ytau=st.ytau)
        cont = G.contour_G(ip, sig, Lb, yt=st.yt, yb=st.yb, ytau=st.ytau, M=M)
        pas = [p for p in cont if p['S1'] and p['E'] <= 0.01]
        emit(dict(kind='family', setting=sname, point=plabel, Lb=Lb, cfg=cfg, sig=sig, npts=len(cont), npass=len(pas),
                  tanb_range=[min(p['tanb'] for p in cont), max(p['tanb'] for p in cont)] if cont else None,
                  tanb_pass=sorted(set(round(p['tanb'], 4) for p in pas))[:400],
                  pts=cont[::max(1, len(cont) // 600)]))
    summary['nSC'] = sum(1 for r in sols if r.get('self_consistent'))
    summary['nadm'] = sum(1 for r in sols if r.get('admissible'))
    emit(summary)
    return sols


# ---------------------------------------------------------------- settings
def mpsc_record(case, fit='F:0.8'):
    for fn in sorted(glob.glob(str(MPSC_DIR / 'mpsc_points_w*.jsonl'))):
        for line in open(fn, encoding='utf-8'):
            q = json.loads(line)
            if (q['which'] == '1L' and q['fit'] == fit and round(float(q['case'][0]), 10) == round(case[0], 10)
                    and q['case'][1] == case[1]):
                return q
    raise KeyError(case)


def glhs_sc_setting(fm, pat):
    """GL-HS's own _sc Setting (glhs_run.settings(): GL-W's F(0.8) rematch from glw_thr_out)."""
    for k in range(3):
        d = json.load(open(GLM / 'glw' / 'glw_thr_out' / f'worker{k}.json', encoding='utf-8'))
        for c in d['combos']:
            if c['fit'] == 'F:0.8' and c.get('sc') and round(float(c['case'][0]), 10) == round(fm, 10) and c['case'][1] == pat:
                sc = c['sc']
                return G.Setting(fm, pat, mend=sc['mu_m'], g0={'4': sc['g4_match'], 'L': sc['gL_match'], 'R': sc['gL_match']},
                                 yt=sc['yt_match'], label='mu_m')
    raise KeyError((fm, pat))


mode = sys.argv[1]
T0 = time.time()
print(f'Test HSM mode {mode}; GL-HS frozen prefix {FROZEN[:16]}', flush=True)

if mode == 'control':
    _FOUT['f'] = open(HERE / 'out' / 'control.jsonl', 'a', encoding='utf-8')
    ref = None
    for fn in ('B1_w0.jsonl', 'B1_w1.jsonl'):
        for line in open(GLHS_DIR / 'out' / fn, encoding='utf-8'):
            q = json.loads(line)
            if q.get('kind') == 'solution' and q['setting'].endswith('_sc') and q.get('self_consistent'):
                ref = q; break
        if ref:
            break
    tag = ref['setting'].split('_')[0]
    fm, pat = float(tag[:-1]), tag[-1]
    st = glhs_sc_setting(fm, pat)
    rec = chain(st, ref['setting'], ref['point'], ref['Lb'], tuple(ref['cfg']), ref['sig'], ref['y'], ref['s'],
                ref['model'], ref['tb_grid'], 1e4)
    emit(dict(kind='control', reference=ref, reproduced=rec))
    worst = 0.0
    fields = [('S1', None), ('S2', None), ('S3', None), ('self_consistent', None), ('Enorm', None), ('tanb', None),
              ('lam_h', None), (('GW', 'MWR'), None), (('GW', 'B'), None), (('match', 'two_field'), None),
              (('match', 'lam_mR'), None), (('match', 'Mh'), None), ('admissible', None)]
    for f, _ in fields:
        a, b = (ref, rec)
        if isinstance(f, tuple):
            a = (ref.get(f[0]) or {}).get(f[1]); b = (rec.get(f[0]) or {}).get(f[1]); name = '.'.join(f)
        else:
            a = ref.get(f); b = rec.get(f); name = f
        if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None:
            ok = (a == b)
            print(f'  {name:16s} recorded {a} reproduced {b} -> {"same" if ok else "DIFFERENT"}', flush=True)
            if not ok:
                worst = max(worst, 1.0)
        else:
            rel = abs(float(b) - float(a)) / max(abs(float(a)), 1e-300)
            worst = max(worst, rel)
            print(f'  {name:16s} recorded {a!r} reproduced {b!r} rel {rel:.2e}', flush=True)
    print(f'control ({ref["setting"]}, sig {ref["sig"]}, model {ref["model"]}, tb {ref["tb_grid"]}): worst rel {worst:.2e} -> '
          f'{"PASS" if worst < 1e-8 else "FAIL"} ({time.time() - T0:.0f} s)', flush=True)

elif mode == 'run':
    i, t = int(sys.argv[2]), int(sys.argv[3])
    fm, pat = R3[i]
    q = mpsc_record((fm, pat))
    Lb = q['Lstar']
    t0 = 0.0 if t == 0 else T0STAR[pat]
    lN = 1e4 if t == 0 else 1.0 / (B1COEF * t0)
    st = G.Setting(fm, pat, mend=q['mu_m'], g0={'4': q['g4_match'], 'L': q['gL_match'], 'R': q['gL_match']},
                   yt=q['yt_match'], label='mu_m')
    sname = f'{fm:g}{pat}_mpsc_t{t}'
    plabel = 'MPSC'
    _FOUT['f'] = open(HERE / 'out' / f'{sname}.jsonl', 'a', encoding='utf-8')
    emit(dict(kind='setting', setting=sname, case=[fm, pat], Lb=Lb, t0=t0, lN=lN, mend=st.mend, g0=st.g0, yt=st.yt,
              yb=st.yb, ytau=st.ytau, mpsc_record=dict(fit=q['fit'], rho_re=q['rho_re'], mR_own=q['mR_own'])))
    print(f'{sname}: Lambda* {Lb:.6e}, t0 {t0}, lambda_0 {lN:.4g}, mu_m {st.mend:.6e}, g0 {st.g0}, yt {st.yt:.6f}', flush=True)
    F8 = gr.fit_F(0.8)
    r0 = ev.at(st, Lb, B1, F8['y'], abs(F8['s']), want_gw=True, lN=lN)
    if r0.get('runaway'):
        emit(dict(kind='runaway', setting=sname, point=plabel, Lb=Lb, cfg=B1, cmax=r0.get('cmax')))
        print(f'{sname}: RUNAWAY', flush=True)
        raise SystemExit(0)
    if r0['adm']:
        g = r0['gw']
        emit(dict(kind='reference', setting=sname, point=plabel, Lb=Lb, cfg=B1, conv=g['conv'], MWR=g['MWR'], B=g['B'],
                  mu_e=g['mu_e'], Mu=r0['Mu'], Md=r0['Md']))
    pre = []
    for yq in (0.3, 1.0, 1.7):
        for sq in (0.005, 0.1, 1.0):
            rq = ev.at(st, Lb, B1, yq, sq, want_gw=True, lN=lN)
            if rq['adm']:
                pre.append(rq['gw']['MWR'] if (rq['gw']['B'] > 0 and rq['gw']['MWR']) else None)
    vals = [x for x in pre if x is not None]
    excl = (len(pre) >= 5 and len(vals) == len(pre) and max(vals) / min(vals) < 1.5 and
            (max(vals) < 0.5 * G.BAND[0] or min(vals) > 2.0 * G.BAND[1]))
    emit(dict(kind='band_precheck', setting=sname, MWR_precheck=pre, band_excluded=bool(excl)))
    if excl:
        print(f'{sname}: BAND-EXCLUDED', flush=True)
        raise SystemExit(0)
    combos = [(Lb, B1)]
    t1 = time.time()
    mp = G.build_map(ev, st, combos, lN=lN, log=lambda m: print(f'{sname} {m}', flush=True))
    np.savez(HERE / 'maps' / f'{sname}.npz', **{k: v for k, v in mp.items()},
             combos=np.array([[Lb, B1[0], B1[1]]]))
    emit(dict(kind='map', setting=sname, sec=round(time.time() - t1, 1), adm_fraction=float(mp['adm'].mean()),
              max_imag=float(np.nanmax(mp['imag'])), down_fail=int((mp['adm'] & ~mp['down_ok']).sum())))
    print(f'{sname}: map done in {time.time() - t1:.0f} s', flush=True)
    sols = search(st, sname, plabel, Lb, B1, mp, 0, lN)
    nsc = sum(1 for r in sols if r.get('self_consistent')); nad = sum(1 for r in sols if r.get('admissible'))
    print(f'{sname}: {len(sols)} refined, {nsc} self-consistent, {nad} admissible; done in {time.time() - T0:.0f} s', flush=True)
else:
    raise SystemExit('mode must be control or run')
