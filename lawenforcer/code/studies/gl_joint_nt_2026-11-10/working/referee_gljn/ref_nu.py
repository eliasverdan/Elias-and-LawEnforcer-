"""Referee driver for the neutrino side of Test GL-JN (python 3.11 without SR/scripts/_deps, as GL-NT's loaders
require). GL-NT's code is imported read-only (glnt_lib, glnt_engine); nothing of gljn/ is imported. Own frame setter,
own evaluation of one candidate's fit in the candidate's frame, N6 by hand, and readings (vt across P_F's window;
C2 without the cap).
Usage: py -3.11 -B ref_nu.py CAND TAG MODE RUN      MODE = full (whole z grid) or quick (the stored best z only)"""
import sys, os, math, json, time, pathlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTE = HERE.parents[1]
GLMF = NOTE.parent / 'gl_mechanisms_2026-11-06'
GOUT = NOTE / 'gljn' / 'out'
sys.path.insert(0, str(GLMF / 'glnt'))
import glnt_lib as L                      # noqa: E402
import glnt_engine as E                   # noqa: E402
B, S, np = L.B, L.S, L.np
SQ2 = math.sqrt(2.0)


def my_frame(MWR, v, md, Lb):
    """the frame of one engine point, written from the protocol's s.3.2: GL-NT's set_frame at k = M_WR / m_R (tail
    rule M_WR/3, T_g = M_WR/13, the vt chart, the cap 0.5681 M_WR / 0.540755), then w = v, G_R = sqrt2 M_WR / v,
    M_Delta one value, Lambda_beta one value."""
    k = MWR / L.MR0
    L.set_frame(k, band='x2', lam='rec', tail='mov', cap='window')
    B.IN['w'] = float(v)
    B.G_R = SQ2 * B.M_WR / B.IN['w']
    B.M_DELTA = (float(md),); B.IN['mR'] = float(md)
    S.MD_LO = S.MD_HI = float(md)
    S.LAMBDA_U = S.MBAR_PL = float(Lb)
    return dict(k=k, M_WR=B.M_WR, w=B.IN['w'], G_R=B.G_R, T_G=B.T_G, TAIL_M=B.TAIL_M, cap=B.IN['cap'],
                M_DELTA=B.M_DELTA, MD=(S.MD_LO, S.MD_HI), LAM=(S.LAMBDA_U, S.MBAR_PL), VT=(B.VT_LO, B.VT_HI),
                IN_keys=sorted(B.IN.keys()))


def best_row(rows):
    adm = [r for r in rows if r.get('admitted')]
    return min(adm, key=lambda r: r['BR_adm']) if adm else None


def k0_of(card, cls, pt, vt):
    spec = ('fixed', vt)
    G, ok, vtu, cm = B.reconstruct_mp(pt['mh'][0], pt['V'][0], card.D, spec, B.IN['w'], cls[2])
    if not ok:
        return dict(exists=False)
    M, mDp, Gd = B.heavy_basis_mp(G, pt['V'][0], card.D, B.IN['w'])
    pf = S.pf_record(vtu, Gd, pt['V'][0], card.D)
    Delta = float(max(cm))
    return dict(exists=True, vt=float(np.real(vtu)), M=[float(x) for x in M], Delta=Delta, c_k=[float(x) for x in cm],
                window=[float(x) for x in pf['window_abs_vt']], sign_consistent=bool(pf['sign_consistent']),
                pf_consistent=bool(pf['pf_consistent']), M3_le_cap=bool(M[2] <= B.IN['cap']),
                pf={k: (v if isinstance(v, (int, float, bool, str)) else str(v)) for k, v in pf.items()},
                fit=bool(np.real(vtu) > 0 and M[0] > 0 and M[2] <= B.IN['cap'] and pf['pf_consistent']
                         and Delta <= B.TUNE))


def h3_of(card, cls, pt, vt, z_list=None, apply_cap=True):
    P = E.prepare(pt['mh'][0], pt['V'][0], card.D, ('fixed', vt), cls[2], apply_cap=apply_cap)
    if not (P.get('exists') and P.get('accepted')):
        return dict(prepared=False, accepted=bool(P.get('accepted')), M=[float(x) for x in P.get('M', [])])
    rows = E.h3_point(P) if z_list is None else E.h3_point(P, z_list=z_list)
    br = best_row(rows)
    slim = None
    if br is not None:
        slim = {k: br[k] for k in ('p', 'M_p', 'T_RH', 'z_p', 'm_phi', 'BR_adm', 'BR_req', 'K_p', 'prompt', 'lam_eff',
                                   'Lambda5_over_mphi', 'constraints_ok', 'staged', 'tail')}
        slim['at_adm'] = {k: br['at_adm'][k] for k in ('R_lo', 'R_core_lo', 'hierarchical', 'DL2_max', 'DL2')}
    return dict(prepared=True, M=[float(x) for x in P['M']], n_rows=len(rows),
                n_adm=sum(1 for r in rows if r.get('admitted')), best=slim, Delta=P['Delta'],
                K=[float(x) for x in np.asarray(P['K']).sum(axis=-1)] if np.ndim(P['K']) == 2 else None)


def main(cand, tag, mode, run):
    outp = HERE / 'out' / f'ref_nu_c{cand}_{tag}_{mode}_run{run}.json'
    assert not outp.exists()
    logf = open(HERE / 'out' / f'ref_nu_c{cand}_{tag}_{mode}_run{run}_output.txt', 'w', encoding='utf-8', newline='\n')

    def log(*a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True); logf.write(s + '\n'); logf.flush()
    log('referee nu driver', cand, tag, mode, run, L.utc(), 'python', sys.version.split()[0], 'numpy', np.__version__)
    log('GL-NT pins:', L.pins_check())
    cs = json.loads((GOUT / 'S1_candidates_run2.json').read_text(encoding='utf-8'))
    c = [q for q in cs['candidates'] if q['id'] == cand][0]
    eng = json.loads((GOUT / f'S2_c{cand}_{tag}.json').read_text(encoding='utf-8'))['final']
    gw = eng['base']['GW']; lv = eng['L_levels']
    # own read of the frame numbers from the engine record
    six = lv['levels'][0]
    assert six[1] == 6
    md = math.sqrt(six[0]) * gw['v']                       # level in units of v^2 -> GeV
    Lb = float(eng.get('Lb', 1.5e15))
    fr = my_frame(gw['MWR'], gw['v'], md, Lb)
    log('frame:', json.dumps(fr, default=str))
    log('M_Delta/M_WR', md / gw['MWR'], '; stored six_M_over_MWR', lv['six_M_over_MWR'], '; g_R(mu_e) of the engine',
        eng['majorana']['gR_mu_e'], '; G_R of the frame', B.G_R, '; cap as f_3', SQ2 * B.IN['cap'] / gw['v'])
    out = dict(cand=cand, tag=tag, mode=mode, frame=fr, md=md, fit_S1=dict(M=c['M'], vt=c['vt'], BR=c['BR'],
                                                                         ang=c['ang'], cls=c['cls']))
    try:
        card = B.Card('T0-P(real)', 'R', history='H2', free_osc=(c['ang'] == 'FREE'))
        cls = {q[0]: q for q in card.classes}[c['cls']]
        pt = card.point(np.atleast_2d(np.asarray(c['u'], float)), cls)
        k_fix = k0_of(card, cls, pt, c['vt'])
        log('K0 at the S1 vt %.4e:' % c['vt'], json.dumps({k: v for k, v in k_fix.items() if k != 'pf'}))
        out['k0_fixed_vt'] = k_fix
        wlo, whi = k_fix['window']
        vts = dict(S1=c['vt'], mid=(math.sqrt(wlo * whi) if wlo > 0 else whi / 3.0))
        if mode == 'quick':
            vts.update(lo=wlo * 1.02 if wlo > 0 else whi / 30.0, hi=whi * 0.98)
            # the vt that the engine's own computed type-II coefficient gives (record's formula vt = 4 c w T_b / M_D^2)
            t2 = eng.get('typeII', {}).get('at_mR')
            if t2 and 'c_eng' in t2:
                Tb = float(k_fix['pf']['T_b'])
                vts['eng'] = 4 * t2['c_eng'][0] * gw['v'] * Tb / md ** 2
                log('engine type-II coefficient', t2['c_eng'][0], '(ratio to ln(Lb^2/mR^2)/32pi^2:', t2['ratio'],
                    '); frame c_eff', k_fix['pf'].get('c_eff_Lambda'), 'band', k_fix['pf'].get('c_band'), '-> vt',
                    vts['eng'])
            # how tuned the type-I point is (GL-NT referee item 6): single heavy states' terms against the whole
            P = E.prepare(pt['mh'][0], pt['V'][0], card.D, ('fixed', vts['mid']), cls[2], apply_cap=False)
            if P.get('exists'):
                mDp = np.asarray(P['mDp']); Mh_ = np.asarray(P['M'])
                terms = [np.outer(mDp[:, i], mDp[:, i]) / Mh_[i] for i in range(3)]
                tot = sum(terms)
                nrm = [float(np.linalg.norm(t)) * 1e9 for t in terms]
                out['tuning'] = dict(single_eV=nrm, total_eV=float(np.linalg.norm(tot)) * 1e9,
                                     pair23_eV=float(np.linalg.norm(terms[1] + terms[2])) * 1e9,
                                     K=np.asarray(P['K']).sum(axis=-1).tolist(),
                                     h_abs=(np.abs(mDp) / B.V_EW).tolist())
                log('type-I terms |m^(i)| (eV):', nrm, '; |m^(2)+m^(3)|', out['tuning']['pair23_eV'], '; |sum|',
                    out['tuning']['total_eV'], '; K_i', out['tuning']['K'])
                log('|h| = |m_D\'|/v in the heavy basis (rows: Dirac family, columns: N_1, N_2, N_3):',
                    np.round(np.abs(mDp) / B.V_EW, 6).tolist())
        zl = None if mode == 'full' else (float(c['z_p']),)
        t0 = time.time()
        res = {}
        for nm, vt in vts.items():
            k0 = k0_of(card, cls, pt, vt)
            h3 = h3_of(card, cls, pt, vt, z_list=zl)
            res[nm] = dict(vt=vt, k0={k: v for k, v in k0.items() if k != 'pf'}, h3=h3)
            b = h3.get('best') or {}
            log('vt %-3s %.4e: K0 fit %s (in window %s, M3<=cap %s, Delta %.3f) M %s | H3 rows %s admitted %s best BR %s '
                'p %s z_p %s T_RH %s m_phi %s [%.0f s]' % (nm, vt, k0.get('fit'), k0.get('pf_consistent'),
                                                           k0.get('M3_le_cap'), k0.get('Delta', float('nan')), k0.get('M'),
                                                           h3.get('n_rows'), h3.get('n_adm'), b.get('BR_adm'), b.get('p'),
                                                           b.get('z_p'), b.get('T_RH'), b.get('m_phi'), time.time() - t0))
        out['vt_scan'] = res
        # N6 by hand: the fit's masses in this frame against the engine's couplings at its GW point
        use = res['S1'] if res['S1']['k0'].get('fit') else res['mid']
        M = use['k0']['M']
        f_need = [SQ2 * m / gw['v'] for m in M]
        f_used = eng['majorana']['f_mu_e']
        rel = [a / b - 1 for a, b in zip(f_used, f_need)]
        n6 = [(abs(a - b) <= 0.02 * b) if b > 0.01 else (abs(a - b) <= 0.002) for a, b in zip(f_used, f_need)]
        log('N6: f_need', f_need, 'f_used', f_used, 'rel', rel, 'each', n6)
        log('    strict relative reading for the two small couplings (2 %):', [abs(r) <= 0.02 for r in rel])
        out['N6'] = dict(f_need=f_need, f_used=f_used, rel=rel, each=n6)
        # reading: without the cap (C2)
        if not use['k0'].get('M3_le_cap', True) or not res['S1']['h3'].get('prepared'):
            k0 = k0_of(card, cls, pt, vts['mid'])
            h3 = h3_of(card, cls, pt, vts['mid'], z_list=zl, apply_cap=False)
            b = h3.get('best') or {}
            log('READING without the cap, vt mid %.4e: in window %s, Delta %.3f, M %s | rows %s admitted %s best BR %s p %s '
                'z_p %s T_RH %s m_phi %s' % (vts['mid'], k0.get('pf_consistent'), k0.get('Delta', float('nan')), h3.get('M'),
                                           h3.get('n_rows'), h3.get('n_adm'), b.get('BR_adm'), b.get('p'), b.get('z_p'),
                                           b.get('T_RH'), b.get('m_phi')))
            out['no_cap'] = dict(vt=vts['mid'], k0={k: v for k, v in k0.items() if k != 'pf'}, h3=h3)
    finally:
        L.restore()
    outp.write_text(json.dumps(L.jsonable(out), indent=1, default=str), encoding='utf-8', newline='\n')
    log('done', L.utc(), 'restored', L.is_restored())


if __name__ == '__main__':
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3], int(sys.argv[4]))
