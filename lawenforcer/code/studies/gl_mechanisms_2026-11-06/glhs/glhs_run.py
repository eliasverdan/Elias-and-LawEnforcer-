"""Test GL-HS decisive run (protocol ../working/GLHS_PROTOCOL.txt s.2-s.3; asserts the frozen prefix hash).
Usage: python glhs_run.py <worker> <nworkers> <pass>
  pass B1  : boundary (rho, s_b) = (1, 1) at every primary point (protocol s.2.10);
  pass NB  : boundaries (0.3, 0.5), (1, 0.5), (0.3, 1) at every primary point;
  pass SEC : secondary points (protocol s.2.11; reads glhs_windows_nb.json).
Outputs: maps/<setting>_<pass>.npz, out/<pass>_w<k>.jsonl, glhs_run_<pass>_w<k>_run<N>_output.txt (stdout)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhs_lib as G
FROZEN = G.assert_frozen()
L, W, gr = G.L, G.W, G.gr
K_, M_, PASS = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
(HERE / 'maps').mkdir(exist_ok=True); (HERE / 'out').mkdir(exist_ok=True)
LN = 1e4
B1 = (1.0, 1.0)
NBC = [(0.3, 0.5), (1.0, 0.5), (0.3, 1.0)]

# ---------------------------------------------------------------- points (protocol s.2.10)
WJ = json.load(open(HERE.parent / 'glw' / 'glw_windows.json'))
def window(case, fit='F:0.8'):
    for r in WJ['rows']:
        if r['case'] == list(case) and r['fit'] == fit:
            return r['window']
    raise KeyError(case)

MAIN = [(1e-05, 'H'), (0.4, 'D'), (0.5681, 'D'), (0.5681, 'S')]
EXTRA = [(0.3, 'H'), (0.5, 'D'), (0.5681, 'H')]
SC = {(1e-05, 'H'): None, (0.5681, 'D'): None, (0.5681, 'S'): None}
for k in range(3):
    d = json.load(open(HERE.parent / 'glw' / 'glw_thr_out' / f'worker{k}.json'))
    for c in d['combos']:
        if c['fit'] == 'F:0.8' and c.get('sc') and tuple(c['case']) in SC:
            SC[tuple(c['case'])] = c['sc']

def settings():
    """list of (name, Setting, [(label, Lb)], survivor flags)"""
    out = []
    for case in MAIN:
        w = window(case)
        pts = [('LO', w['L_lo_M1'] * 1.001), ('Lc', w['L_c']), ('HI', w['L_hi'])]     # GL-W's window points
        out.append((f'{case[0]}{case[1]}_mR', G.Setting(case[0], case[1], label='m_R'), pts))
    for case in EXTRA:
        w = window(case)
        out.append((f'{case[0]}{case[1]}_mR', G.Setting(case[0], case[1], label='m_R'), [('Lc', w['L_c'])]))
    for case in ((1e-05, 'H'), (0.5681, 'D'), (0.5681, 'S')):
        sc = SC[case]
        st = G.Setting(case[0], case[1], mend=sc['mu_m'], g0={'4': sc['g4_match'], 'L': sc['gL_match'], 'R': sc['gL_match']},
                       yt=sc['yt_match'], label='mu_m')
        out.append((f'{case[0]}{case[1]}_sc', st, [('SC', sc['Lb'])]))
    return out

SURVIVOR = {('1e-05H', 'LO'), ('1e-05H', 'Lc'), ('1e-05H', 'HI'), ('0.5681D', 'LO'), ('0.5681D', 'Lc'), ('0.5681D', 'HI'),
            ('0.5681S', 'LO'), ('0.5681S', 'Lc'), ('0.5681S', 'HI'), ('0.4D', 'Lc'), ('0.3H', 'Lc'), ('0.5D', 'Lc'),
            ('0.5681H', 'Lc'), ('1e-05H', 'SC'), ('0.5681D', 'SC'), ('0.5681S', 'SC')}
# explicit balanced assignment of the ten settings to two workers (protocol s.7)
ASSIGN = {0: ['1e-05H_mR', '0.5681D_mR', '0.3H_mR', '0.5681S_sc', '0.5681D_sc'],
          1: ['0.4D_mR', '0.5681S_mR', '0.5D_mR', '0.5681H_mR', '1e-05H_sc']}

if PASS in ('B1', 'NB'):
    SETS = [s for s in settings() if (M_ == 1 or s[0] in ASSIGN[K_])]
    CFGS = [B1] if PASS == 'B1' else NBC
elif PASS == 'SMOKE':                    # pre-freeze machinery smoke test only (glhs_smoke.py); never a decisive pass
    SETS = []; CFGS = [B1]
elif PASS == 'POCKET':                   # EXPLORATORY reading D3 (glhs_pockets.py); never a decisive pass
    SETS = []; CFGS = [B1]
elif PASS == 'SEC':
    SJ = json.load(open(HERE / 'glhs_windows_nb.json'))
    SETS = []
    for j, row in enumerate(SJ['secondary']):
        if j % M_ != K_ or not row['points']:
            continue
        case = tuple(row['case'])
        SETS.append((f"{case[0]}{case[1]}_mR_{row['cfg'][0]}_{row['cfg'][1]}", G.Setting(case[0], case[1], label='m_R'),
                     [(p[0], p[1]) for p in row['points']], tuple(row['cfg'])))
    CFGS = None
else:
    raise SystemExit('pass must be B1, NB or SEC')

fout = open(HERE / 'out' / f'{PASS}_w{K_}.jsonl', 'a', encoding='utf-8')
def emit(rec):
    fout.write(json.dumps(G.clean(rec)) + '\n'); fout.flush()

hs = G.HS(); S = hs.S; H = hs.H
ev = G.Evaluator(hs)
FLAT = {}
FORCE_SC = False          # True only in the pre-freeze smoke test (glhs_smoke.py), to exercise the whole chain
print(f'GL-HS run pass {PASS} worker {K_}/{M_}; frozen {FROZEN[:16]}; settings {[s[0] for s in SETS]}', flush=True)


# ---------------------------------------------------------------- the chain for one exact self-consistency candidate
def chain(st, sname, plabel, Lb, cfg, sig, y, s, model, tb_grid):
    t0 = time.time()
    r = ev.at(st, Lb, cfg, y, s, want_gw=True, lN=LN)
    rec = dict(kind='solution', setting=sname, point=plabel, Lb=Lb, cfg=cfg, sig=sig, model=model, tb_grid=tb_grid, y=y,
               s=s, survivor_point=(sname.split('_')[0], plabel) in SURVIVOR)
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
    rec['self_consistent'] = bool(rec['S1'] and rec['S2'] and S3) or FORCE_SC   # FORCE_SC: smoke test only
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
    # matching at the matching scale (protocol s.2.5)
    (lD, Kp, Lh), pres = H.plane(c_m, rdir)
    hbd = float(np.real(h.conj() @ np.block([[bl['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bl['Md']]]) @ h))
    Kf = Kp + (LS['lam'] - hbd) / 2
    out = dict(Lam_h=Lh, K_plane=Kp, K=Kf, hbd=hbd, lam_D5=lD, plane_res=pres)
    if gw_ok:
        out['two_field'] = 4 * (Lh - Kf * Kf / (4 * gw['B']))
        out['two_field_GLH'] = 4 * (Lh - Kp * Kp / (4 * gw['B']))
    rec['match'] = out
    full = bool(gw_ok and rec['band'] and rec['ORDER'] and rec['ORDER']['ok'])   # protocol s.2.5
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
        # (iv) at mu_e (protocol s.2.8)
        rec['iv'] = G.iv_at(hs, gw['c_e'], gw['g'], gw['fam'], gw, E)
        # GL-W's two-field test at mu_e with the self-consistent light state (protocol s.2.9)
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


def iterate_GLH(st, sname, plabel, Lb, cfg, model):
    """GL-H's frozen plain iteration (glh_run.solve's loop) from F(0.5), branch +, as a control (reading)."""
    kind, tanb = model
    F = gr.fit_F(0.5); y, s = F['y'], F['s']
    rec = dict(kind='iter', setting=sname, point=plabel, Lb=Lb, cfg=cfg, model=kind, tanb_fixed=tanb, iters=[])
    for it in range(8):
        r = ev.at(st, Lb, cfg, y, s, want_gw=False, lN=LN)
        if not r['adm']:
            rec['iters'].append(dict(y=y, s=s, adm=False)); rec['fail'] = 'S4'; return rec
        bl = r['bl']
        fit = H.fit_primary(bl['u0'], bl['d0']) if kind == 'P' else H.fit_variant(bl['u0'], tanb)
        if fit is None:
            rec['fail'] = 'S3-nofit'; return rec
        rec['iters'].append(dict(y=y, s=s, new_y=fit['y'], new_s=fit['s'], tanb=fit['tanb'],
                                 u0=bl['u0'].real.tolist(), d0=bl['d0'].real.tolist()))
        if abs(fit['y'] - y) + abs(fit['s'] - s) < 1e-5:
            rec['converged'] = dict(y=fit['y'], s=fit['s'], tanb=fit['tanb']); rec['fail'] = None
            LS = H.light_state(bl['Mu'], bl['Md'], bl['u0'], fit['d'], fit['beta'])
            rec['converged'].update(S1=bool(LS['lowest']), Enorm=LS['Enorm'])
            return rec
        y, s = fit['y'], fit['s']
        if max(abs(y), abs(s)) > math.sqrt(4 * math.pi):
            rec['fail'] = 'S4'; return rec
    rec['fail'] = 'S3-noconv'
    return rec


# ---------------------------------------------------------------- the search at one (point, boundary) (protocol s.2.4)
def search(st, sname, plabel, Lb, cfg, mp, k):
    ip = G.InterpLocal(mp, k)
    adm_k = mp['adm'][:, :, k]
    edge = dict(y_edge=bool(adm_k[-1, :].any()), s_edge=bool(adm_k[:, -1].any()))
    seed = int(sum(ord(ch) * (i + 1) for i, ch in enumerate(f'{sname}|{plabel}|{cfg}')))   # reproducible
    verr = G.validate_interp(ip, ev, st, Lb, cfg, n=12, seed=seed, lN=LN)
    mS1 = max(3 * verr['S1m'], 1e-4); mE = max(3 * verr['E'], 5e-4); mRG = max(3 * verr['RG'], 2e-3)
    summary = dict(kind='search', setting=sname, point=plabel, Lb=Lb, cfg=cfg, adm_fraction=float(adm_k.mean()),
                   domain_edge_admissible=edge, conv_M1=int((mp['conv'][:, :, k] == 1).sum()),
                   conv_EXT=int((mp['conv'][:, :, k] == 2).sum()),
                   MWR_range=[float(np.nanmin(mp['MWR'][:, :, k])), float(np.nanmax(mp['MWR'][:, :, k]))]
                   if np.isfinite(mp['MWR'][:, :, k]).any() else None, nroots={}, nrefined=0, nSC=0, nadm=0,
                   interp_errors=verr, margins=dict(S1=mS1, E=mE, RG=mRG))
    sols = []
    for sig in (1, -1):
        # model G at each tan b of the grid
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
            yy = G.refine_G(ev, st, Lb, cfg, sig, rt['tb'], rt['ua'], rt['ub'], LN, flag=rt['flag'])
            summary['nrefined'] += 1
            if yy is None:
                emit(dict(kind='refine_fail', setting=sname, point=plabel, Lb=Lb, cfg=cfg, sig=sig, model='G', tb=rt['tb'],
                          interp=rt, validation=rt in others))
                continue
            rec = chain(st, sname, plabel, Lb, cfg, sig, yy[0], yy[1], 'G', rt['tb'])
            rec['interp'] = rt; rec['validation'] = rt in others
            emit(rec); sols.append(rec)
            print(f"   {sname} {plabel} cfg {cfg} sig {sig:+d} G tb {rt['tb']}: y {yy[0]:.5f} s {yy[1]:.5f} SC "
                  f"{rec.get('self_consistent')} (S1 {rec.get('S1')} |E| {rec.get('Enorm', float('nan')):.2e}) "
                  f"adm {rec.get('admissible')} Mh {rec.get('match', {}).get('Mh')} ({rec.get('sec')} s)", flush=True)
        # model P
        candP = G.cands_P(ip, sig, Lb, yt=st.yt, yb=st.yb, ytau=st.ytau)
        summary['nroots'][f'P{sig:+d}'] = len(candP)
        emit(dict(kind='roots', setting=sname, point=plabel, Lb=Lb, cfg=cfg, sig=sig, model='P', roots=candP))
        for (y0, s0) in candP:
            yy = G.refine_P(ev, st, Lb, cfg, sig, y0, s0, LN)
            summary['nrefined'] += 1
            if yy is None:
                emit(dict(kind='refine_fail', setting=sname, point=plabel, Lb=Lb, cfg=cfg, sig=sig, model='P', interp=[y0, s0]))
                continue
            rec = chain(st, sname, plabel, Lb, cfg, sig, yy[0], yy[1], 'P', None)
            rec['interp'] = [y0, s0]
            emit(rec); sols.append(rec)
            print(f"   {sname} {plabel} cfg {cfg} sig {sig:+d} P: y {yy[0]:.5f} s {yy[1]:.5f} tanb {rec.get('tanb')} SC "
                  f"{rec.get('self_consistent')} adm {rec.get('admissible')} Mh {rec.get('match', {}).get('Mh')}", flush=True)
        # the whole model-G family on the mesh (reading)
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


T0 = time.time()
F8 = gr.fit_F(0.8)
for spec in SETS:
    sname, st, pts = spec[0], spec[1], spec[2]
    cfgs = CFGS if CFGS is not None else [spec[3]]
    combos = []
    for (plabel, Lb) in pts:
        refs = {}
        cfgs_here = list(cfgs) + ([(1.0, 0.5)] if PASS == 'SEC' else [])
        for cfg in cfgs_here:
            # RUNAWAY check at the reference composition F(0.8) (protocol s.2.1): the boundary flow is (y, s)-blind
            r0 = ev.at(st, Lb, cfg, F8['y'], abs(F8['s']), want_gw=True, lN=LN)
            if r0.get('runaway'):
                emit(dict(kind='runaway', setting=sname, point=plabel, Lb=Lb, cfg=cfg, cmax=r0.get('cmax'),
                          survivor_point=(sname.split('_')[0], plabel) in SURVIVOR))
                print(f'{sname} {plabel} cfg {cfg}: RUNAWAY (no vacuum below Lambda_b)', flush=True)
                continue
            if r0['adm']:
                g = r0['gw']
                refs[cfg] = (np.array(list(r0['Mu']) + list(r0['Md'])), g['MWR'])
                emit(dict(kind='reference', setting=sname, point=plabel, Lb=Lb, cfg=cfg, conv=g['conv'], MWR=g['MWR'],
                          B=g['B'], mu_e=g['mu_e'], Mu=r0['Mu'], Md=r0['Md']))
            # (1, 0.5) and (0.3, 0.5) share one trajectory at lambda_N = 1e4 (K6): (1, 0.5) is run in full only if its
            # reference blocks or M_WR differ from (0.3, 0.5)'s by more than 1e-3 (protocol s.2.13)
            if cfg == (1.0, 0.5) and (0.3, 0.5) in refs and cfg in refs:
                a, ma = refs[(0.3, 0.5)]; b, mb = refs[cfg]
                dev = float(np.abs(a - b).max() / np.abs(a).max())
                dm = abs(ma / mb - 1) if (ma and mb) else (0.0 if (ma is None and mb is None) else 1.0)
                same = bool(dev < 1e-3 and dm < 1e-3)
                emit(dict(kind='coincidence', setting=sname, point=plabel, Lb=Lb, cfg=cfg, rel_blocks=dev, rel_MWR=dm,
                          coincides=same))
                print(f'{sname} {plabel}: (1, 0.5) vs (0.3, 0.5) at F(0.8): blocks {dev:.1e}, M_WR {dm:.1e} -> '
                      f'{"represented by (0.3, 0.5)" if same else "run in full"}', flush=True)
                if same or PASS == 'SEC':
                    continue
            if PASS == 'SEC' and cfg == (1.0, 0.5):
                continue
            # band pre-check (protocol s.2.4 h): 9 points spanning the domain
            pre = []; saddle = []
            def sph_doublet_min(gwq):
                """lowest eigenvalue of the colour-singlet-doublet blocks at mu_e minus 4 lambda_D5(mu_e) (D4)."""
                blq = H.blocks(gwq['c_e'])
                lamD5 = float(gwq['c_e'] @ S.vD5)
                return float(min(np.linalg.eigvalsh(np.real(blq['Mu'])).min(), np.linalg.eigvalsh(np.real(blq['Md'])).min())
                             - 4 * lamD5)
            if r0.get('adm'):
                saddle.append(sph_doublet_min(r0['gw']))
            for yq in (0.3, 1.0, 1.7):
                for sq in (0.005, 0.1, 1.0):
                    rq = ev.at(st, Lb, cfg, yq, sq, want_gw=True, lN=LN)
                    if rq['adm']:
                        pre.append(rq['gw']['MWR'] if (rq['gw']['B'] > 0 and rq['gw']['MWR']) else None)
                        saddle.append(sph_doublet_min(rq['gw']))
            # D4 (below the protocol's marker): the decoupled boundary in passes NB and SEC
            if PASS in ('NB', 'SEC') and cfg in ((0.3, 0.5), (1.0, 0.5)) and len(saddle) >= 6 and max(saddle) < -1e-3:
                emit(dict(kind='order_excluded', setting=sname, point=plabel, Lb=Lb, cfg=cfg, sph_doublet_min=saddle,
                          MWR_precheck=pre, survivor_point=(sname.split('_')[0], plabel) in SURVIVOR))
                print(f'{sname} {plabel} cfg {cfg}: ORDER-EXCLUDED (D4): D5 a saddle at all {len(saddle)} compositions '
                      f'(doublet spherical Hessian {min(saddle):.4f} to {max(saddle):.4f})', flush=True)
                continue
            vals = [x for x in pre if x is not None]
            excl = (len(pre) >= 5 and len(vals) == len(pre) and max(vals) / min(vals) < 1.5 and
                    (max(vals) < 0.5 * G.BAND[0] or min(vals) > 2.0 * G.BAND[1]))
            if excl:
                emit(dict(kind='band_excluded', setting=sname, point=plabel, Lb=Lb, cfg=cfg, MWR_precheck=vals,
                          survivor_point=(sname.split('_')[0], plabel) in SURVIVOR))
                print(f'{sname} {plabel} cfg {cfg}: BAND-EXCLUDED (M_WR {min(vals):.3e}-{max(vals):.3e})', flush=True)
                continue
            combos.append((Lb, cfg))
    if not combos:
        continue
    t1 = time.time()
    mp = G.build_map(ev, st, combos, lN=LN, log=lambda m: print(f'{sname} {m}', flush=True))
    np.savez(HERE / 'maps' / f'{sname}_{PASS}.npz', **{k: v for k, v in mp.items()},
             combos=np.array([[Lb, cfg[0], cfg[1]] for Lb, cfg in combos]))
    emit(dict(kind='map', setting=sname, combos=[[Lb, list(cfg)] for Lb, cfg in combos], sec=round(time.time() - t1, 1),
              adm_fraction=float(mp['adm'].mean()), max_imag=float(np.nanmax(mp['imag'])),
              down_fail=int((mp['adm'] & ~mp['down_ok']).sum())))
    print(f'{sname}: map done in {time.time() - t1:.0f} s', flush=True)
    for k, (Lb, cfg) in enumerate(combos):
        plabel = [p[0] for p in pts if p[1] == Lb][0]
        t2 = time.time()
        sols = search(st, sname, plabel, Lb, cfg, mp, k)
        if PASS == 'B1':
            for model in (('P', None), ('G', 1.5), ('G', 3.0)):
                emit(iterate_GLH(st, sname, plabel, Lb, cfg, model))
        nsc = sum(1 for r in sols if r.get('self_consistent')); nad = sum(1 for r in sols if r.get('admissible'))
        print(f'{sname} {plabel} Lb {Lb:.4e} cfg {cfg}: {len(sols)} refined, {nsc} self-consistent, {nad} admissible '
              f'({time.time() - t2:.0f} s)', flush=True)
print(f'done {time.time() - T0:.0f} s', flush=True)
