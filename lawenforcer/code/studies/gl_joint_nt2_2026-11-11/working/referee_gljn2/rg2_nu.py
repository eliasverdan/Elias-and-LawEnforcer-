"""Referee driver for the neutrino side of Test GL-JN2 (Q5, Q9). python 3.11 WITHOUT SR/scripts/_deps, as GL-NT's
loaders require. GL-NT's code is imported read-only (glnt_lib, glnt_engine); nothing of gljn2/, of GL-JN's gljn/ or of
the first referee's folder is imported. The chart point of the candidate is read from the RAW S1 output (not from the
builder's candidate file); the frame is read from the REFEREE's own engine record (out/g01_record_k1_run1.json) for
K1, or from the builder's stored record where said.
Usage: py -3.11 -B rg2_nu.py MODE RUN
  MODE = k1     K1 in its own frame (referee's engine record): K0 parts, H3 on the full z grid, N6, vt across P_F's
                window (H3 at z = 10, 12, 15, 20), the engine's own type-II coefficient, tuning, Dirac basis
  MODE = k1var  K1: the frame varied (M_Delta, Lambda_beta, v, M_WR by a few per cent): K0 at the S1 vt and after the
                protocol's one move of vt, H3 at z = 12 and 15, and N6 against the engine's couplings
  MODE = k1A    K1 in A's frame (the S1 frame): the K0 margin and its parts
  MODE = k2     K2 in its own frame (builder's stored engine record), as k1 but shorter"""
import sys, os, math, json, time, pathlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
J2 = HERE.parents[1]; NOTES = J2.parent
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
BOUT = J2 / 'gljn2' / 'out'
sys.path.insert(0, str(GLMF / 'glnt'))
import glnt_lib as L                      # noqa: E402
import glnt_engine as E                   # noqa: E402
B, S, np = L.B, L.S, L.np
SQ2 = math.sqrt(2.0)
MODE = sys.argv[1]; RUN = int(sys.argv[2])
outp = HERE / 'out' / ('rg2_nu_%s_run%d.json' % (MODE, RUN))
logp = HERE / 'out' / ('rg2_nu_%s_run%d_output.txt' % (MODE, RUN))
assert not outp.exists() and not logp.exists()
logf = open(logp, 'w', encoding='utf-8', newline='\n')


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); logf.write(s + '\n'); logf.flush()


def frame(MWR, v, md, Lb):
    """the frame of one engine point (protocol s.3.1): GL-NT's set_frame at k = M_WR / m_R (tail rule, T_g, vt chart,
    window cap), then w = v, G_R = sqrt2 M_WR / v, one M_Delta, one Lambda_beta."""
    k = MWR / L.MR0
    L.set_frame(k, band='x2', lam='rec', tail='mov', cap='window')
    B.IN['w'] = float(v)
    B.G_R = SQ2 * B.M_WR / B.IN['w']
    B.M_DELTA = (float(md),); B.IN['mR'] = float(md)
    S.MD_LO = S.MD_HI = float(md)
    S.LAMBDA_U = S.MBAR_PL = float(Lb)
    return dict(k=k, M_WR=B.M_WR, w=B.IN['w'], G_R=B.G_R, T_G=B.T_G, TAIL_M=B.TAIL_M, cap=B.IN['cap'],
                M_DELTA=B.M_DELTA[0], Lambda_beta=S.LAMBDA_U, VT=(B.VT_LO, B.VT_HI))


def raw_fit(sset, idx, ang='BF'):
    o = json.loads((BOUT / ('S1_%s_%s_run1.json' % (ang, sset))).read_text(encoding='utf-8'))
    c = o['h3']['candidates'][idx]
    adm = [r for r in c['h3']['rows'] if r.get('admitted')]
    br = min(adm, key=lambda r: r['BR_adm'])
    return dict(ang=ang, u=c['u'], cls=c['cls'], vt=c['k0']['vt'], M=c['h3']['M'], F=c['k0']['F'], BR=br['BR_adm'],
                z_p=br['z_p'], k0=c['k0'], rows=[(r['p'], r['z_p'], r['BR_adm'], r.get('admitted')) for r in c['h3']['rows']])


def k0_of(card, cls, pt, vt):
    G, ok, vtu, cm = B.reconstruct_mp(pt['mh'][0], pt['V'][0], card.D, ('fixed', vt), B.IN['w'], cls[2])
    if not ok:
        return dict(exists=False, fit=False)
    M, mDp, Gd = B.heavy_basis_mp(G, pt['V'][0], card.D, B.IN['w'])
    pf = S.pf_record(vtu, Gd, pt['V'][0], card.D)
    Delta = float(max(cm)); vtr = float(np.real(vtu))
    wlo, whi = (float(x) for x in pf['window_abs_vt'])
    parts = dict(f_hi=math.log(whi / vtr) if whi > 0 else -math.inf, f_lo=math.log(vtr / wlo) if wlo > 0 else math.inf,
                 f_cap=math.log(B.IN['cap'] / M[2]), f_tune=math.log(B.TUNE / Delta))
    Xd = np.einsum('ij,jk,lk->il', np.conj(pt['V'][0]), Gd, np.conj(pt['V'][0]))
    return dict(exists=True, vt=vtr, M=[float(x) for x in M], Delta=Delta, window=[wlo, whi], parts=parts,
                F=min(parts.values()), sign=bool(pf['sign_consistent']), in_window=bool(pf['pf_consistent']),
                M3_le_cap=bool(M[2] <= B.IN['cap']), T_b=float(pf['T_b']), c_eff=float(pf['c_eff_Lambda']),
                c_band=[float(x) for x in pf['c_band']], L_s=float(pf['L_s']),
                c_used=vtr * B.IN['mR'] ** 2 / (4 * B.IN['w'] * float(pf['T_b'])),
                fit=bool(vtr > 0 and M[0] > 0 and M[2] <= B.IN['cap'] and pf['pf_consistent'] and Delta <= B.TUNE),
                size_only=bool(vtr > 0 and M[0] > 0 and M[2] <= B.IN['cap'] and Delta <= B.TUNE and pf['sign_consistent']
                               and not pf['pf_consistent']),
                f_dirac=(SQ2 * np.abs(Xd) / 1.0).tolist())


def h3_of(card, cls, pt, vt, z_list=None):
    P = E.prepare(pt['mh'][0], pt['V'][0], card.D, ('fixed', vt), cls[2])
    if not (P.get('exists') and P.get('accepted')):
        return dict(prepared=False), P
    rows = E.h3_point(P) if z_list is None else E.h3_point(P, z_list=z_list)
    adm = [r for r in rows if r.get('admitted')]
    best = min(adm, key=lambda r: r['BR_adm']) if adm else None
    tab = [(r['p'], r['z_p'], r['T_RH'], r['BR_adm'], bool(r.get('admitted')), r['prompt'], r['constraints_ok'])
           for r in rows]
    slim = None
    if best is not None:
        slim = {k: best[k] for k in ('p', 'M_p', 'T_RH', 'z_p', 'm_phi', 'BR_adm', 'BR_req', 'K_p', 'prompt', 'lam_eff',
                                     'Lambda5_over_mphi')}
    return dict(prepared=True, n_rows=len(rows), n_adm=len(adm), best=slim, table=tab), P


def n6(M, v, f_used):
    fn = [SQ2 * m / v for m in M]
    rel = [a / b - 1 for a, b in zip(f_used, fn)]
    ok = [(abs(a - b) <= 0.02 * b) if b > 0.01 else (abs(a - b) <= 0.002) for a, b in zip(f_used, fn)]
    return dict(f_need=fn, rel=rel, each=ok, all=bool(all(ok)), strict_rel_2pc=[abs(r) <= 0.02 for r in rel])


def eval_at(card, cls, pt, vt, v, f_used, z_list, tag):
    t0 = time.time()
    k0 = k0_of(card, cls, pt, vt)
    res = dict(vt=vt, k0=k0)
    if k0.get('exists'):
        h3, P = h3_of(card, cls, pt, vt, z_list=z_list)
        res['h3'] = h3
        res['n6'] = n6(k0['M'], v, f_used)
        b = h3.get('best') or {}
        log('  [%s] vt %.4e: K0 fit %s (F %.4f; parts %s) window [%.4e, %.4e] c_used %.5f of band %s | M %s | H3 admitted '
            'rows %s of %s, best BR %s p %s z_p %s T_RH %s | N6 rel %s -> %s [%.0f s]'
            % (tag, vt, k0['fit'], k0['F'], {k: round(x, 4) for k, x in k0['parts'].items()}, *k0['window'], k0['c_used'],
               [round(x, 5) for x in k0['c_band']], ['%.6e' % x for x in k0['M']], h3.get('n_adm'), h3.get('n_rows'),
               b.get('BR_adm'), b.get('p'), b.get('z_p'), b.get('T_RH'), ['%+.4f%%' % (100 * x) for x in res['n6']['rel']],
               res['n6']['all'], time.time() - t0))
    else:
        log('  [%s] vt %.4e: the reconstruction does not exist' % (tag, vt))
    return res


log('referee nu driver', MODE, RUN, L.utc(), 'python', sys.version.split()[0], 'numpy', np.__version__)
log('GL-NT pins:', L.pins_check(), '; _deps on path:', [p for p in sys.path if '_deps' in p])
out = dict(mode=MODE)
try:
    if MODE in ('k1', 'k1var', 'k1A'):
        fit = raw_fit('Q', 11)
        mine = json.loads((HERE / 'out' / 'g01_record_k1_run1.json').read_text(encoding='utf-8'))
        m1 = mine['gw']['M1']
        fr0 = dict(MWR=m1['MWR'], v=m1['v'], md=mine['L_levels'][0][0] * m1['MWR'], Lb=1.5e15)
        f_used = mine['majorana']['f_mu_e']
        t2 = json.loads((BOUT / 'S2_c1_it1.json').read_text(encoding='utf-8'))['final'].get('typeII', {}).get('at_mR')
    else:
        fit = raw_fit('Q', 10)
        fin = json.loads((BOUT / 'S2_c2_it1.json').read_text(encoding='utf-8'))['final']
        gw = fin['base']['GW']
        fr0 = dict(MWR=gw['MWR'], v=gw['v'], md=math.sqrt(fin['L_levels']['levels'][0][0]) * gw['v'], Lb=1.5e15)
        f_used = fin['majorana']['f_mu_e']
        t2 = fin.get('typeII', {}).get('at_mR')
    log('fit from the raw S1 output: M (A frame) %s vt %.6e F %.6f BR %.6e z_p %s ang %s cls %s'
        % (fit['M'], fit['vt'], fit['F'], fit['BR'], fit['z_p'], fit['ang'], fit['cls']))
    log('  stored K0 record of the fit (A frame): f_hi %s f_lo %s f_cap %s Delta %s ml %s Sigma %s mbb %s delta %s s23 %s'
        % tuple(fit['k0'].get(k) for k in ('f_hi', 'f_lo', 'f_cap', 'Delta', 'ml', 'Sigma', 'mbb', 'delta', 's23')))
    log('  stored H3 rows of producer 1 (z_p, BR_adm, admitted):',
        [(z, '%.4e' % float(b), a) for p, z, b, a in fit['rows'] if p == 1])
    out['fit'] = {k: v for k, v in fit.items() if k not in ('k0',)}
    card = B.Card('T0-P(real)', 'R', history='H2', free_osc=(fit['ang'] == 'FREE'))
    cls = {q[0]: q for q in card.classes}[fit['cls']]
    pt = card.point(np.atleast_2d(np.asarray(fit['u'], float)), cls)

    if MODE == 'k1A':
        fa = json.loads((NOTES / 'gl_joint_nt_2026-11-10' / 'working' / 'GLJN_FRAME_A.json').read_text())
        fr = frame(fa['MWR'], fa['v'], fa['md'], fa['Lb'])
        log('frame A:', json.dumps(fr))
        k0 = k0_of(card, cls, pt, fit['vt'])
        log('K1 in A\'s frame at the S1 vt: fit %s F %.6f parts %s window %s M %s c_used %.6f band %s c_eff %.6f'
            % (k0['fit'], k0['F'], k0['parts'], k0['window'], k0['M'], k0['c_used'], k0['c_band'], k0['c_eff']))
        out['A'] = k0
        # how far can vt go down before the fit is lost in A's frame, and the frame shifts that lose it
        for fac in (0.999, 0.9995, 1.001, 1.01):
            k = k0_of(card, cls, pt, fit['vt'] * fac)
            log('   vt x %.4f: fit %s F %.6f f_lo %.6f' % (fac, k['fit'], k['F'], k['parts']['f_lo']))
        for nm, kw in (('M_Delta x 0.999', dict(md=fa['md'] * 0.999)), ('M_Delta x 0.99', dict(md=fa['md'] * 0.99)),
                       ('M_Delta x 1.01', dict(md=fa['md'] * 1.01)), ('v x 1.001', dict(v=fa['v'] * 1.001)),
                       ('v x 0.999', dict(v=fa['v'] * 0.999))):
            q = dict(MWR=fa['MWR'], v=fa['v'], md=fa['md'], Lb=fa['Lb']); q.update(kw)
            frame(q['MWR'], q['v'], q['md'], q['Lb'])
            k = k0_of(card, cls, pt, fit['vt'])
            log('   A frame with %s: fit %s size_only %s F %.6f parts %s' % (nm, k['fit'], k['size_only'], k['F'],
                                                                          {a: round(b, 5) for a, b in k['parts'].items()}))
            out['A_' + nm] = dict(fit=k['fit'], F=k['F'], parts=k['parts'])

    if MODE in ('k1', 'k2'):
        fr = frame(fr0['MWR'], fr0['v'], fr0['md'], fr0['Lb'])
        log('own frame:', json.dumps(fr), '; M_Delta/M_WR', fr0['md'] / fr0['MWR'], '; cap as f_3', SQ2 * B.IN['cap'] / fr0['v'])
        out['frame'] = fr
        log('f used (engine, mu*):', f_used)
        res = {}
        res['S1_full'] = eval_at(card, cls, pt, fit['vt'], fr0['v'], f_used, None, 'S1 vt, full z grid')
        tab = res['S1_full']['h3']['table']
        log('  producer 1 rows (z_p, T_RH, BR_adm, admitted, prompt, constraints):',
            [(z, '%.3e' % T, '%.4e' % b, a, '%.1f' % pr, c) for p, z, T, b, a, pr, c in tab if p == 1])
        log('  admitted rows of other producers:', [(p, z, '%.4e' % b) for p, z, T, b, a, pr, c in tab if p != 1 and a])
        wlo, whi = res['S1_full']['k0']['window']
        zq = (10.0, 12.0, 15.0, 20.0)
        vts = [('lower edge', wlo), ('lower edge x 1.001', wlo * 1.001), ('lower x 0.98 (outside)', wlo * 0.98),
               ('geometric mean', math.sqrt(wlo * whi)), ('upper edge x 0.999', whi * 0.999),
               ('upper x 1.02 (outside)', whi * 1.02)]
        if t2 and 'c_eng' in t2:
            Tb = res['S1_full']['k0']['T_b']
            vts.append(('engine coefficient %.6f (builder stored, read at m_R)' % t2['c_eng'][0],
                        4 * t2['c_eng'][0] * fr0['v'] * Tb / fr0['md'] ** 2))
        for nm, vt in vts:
            res[nm] = eval_at(card, cls, pt, vt, fr0['v'], f_used, zq, nm)
        out['scan'] = res
        # tuning and the Dirac basis
        P = E.prepare(pt['mh'][0], pt['V'][0], card.D, ('fixed', fit['vt']), cls[2], apply_cap=False)
        mDp = np.asarray(P['mDp']); Mh_ = np.asarray(P['M'])
        terms = [np.outer(mDp[:, i], mDp[:, i]) / Mh_[i] for i in range(3)]
        tot = sum(terms)
        nrm = [float(np.linalg.norm(t)) * 1e9 for t in terms]; tt = float(np.linalg.norm(tot)) * 1e9
        ev = np.linalg.svd(tot, compute_uv=False) * 1e9
        log('type-I terms |m^(i)| (eV): %s ; |sum| %.5f eV ; factor max(|m2|,|m3|)/|sum| %.3f ; |m2+m3| %.5f ; singular '
            'values of the type-I sum (eV) %s ; K_i %s' % (nrm, tt, max(nrm[1], nrm[2]) / tt,
                                                          float(np.linalg.norm(terms[1] + terms[2])) * 1e9, ev.tolist(),
                                                          np.asarray(P['K']).sum(axis=-1).tolist()))
        log('|h| = |m_D\'|/v_EW in the heavy basis (rows Dirac family, columns N_1..N_3):',
            np.round(np.abs(mDp) / B.V_EW, 6).tolist())
        log('|f| in the basis where m_D is diagonal (own frame, S1 vt):',
            np.round(np.array(res['S1_full']['k0']['f_dirac']), 7).tolist())
        vtl = fit['vt']
        log('type-II part: vt %.4e GeV; |vt G| largest singular value (eV) %.5f' % (
            vtl, float(np.linalg.svd(vtl * np.asarray(P['Gd']), compute_uv=False)[0]) * 1e9))
        out['tuning'] = dict(single_eV=nrm, total_eV=tt, factor=max(nrm[1], nrm[2]) / tt, sv_eV=ev.tolist())

    if MODE == 'k1var':
        f0 = dict(fr0)
        res = {}
        zq = (12.0, 15.0)
        var = [('base', {}), ('M_Delta x 0.90', dict(md=0.90)), ('M_Delta x 0.95', dict(md=0.95)),
               ('M_Delta x 0.97', dict(md=0.97)), ('M_Delta x 1.05', dict(md=1.05)), ('M_Delta x 1.10', dict(md=1.10)),
               ('Lambda_b x 0.5', dict(Lb=0.5)), ('Lambda_b x 2', dict(Lb=2.0)), ('v x 0.98', dict(v=0.98)),
               ('v x 1.02', dict(v=1.02)), ('M_WR x 0.98', dict(MWR=0.98)), ('M_WR x 1.02', dict(MWR=1.02)),
               ('M_Delta = next level 0.8836 M_WR', dict(md=0.8835937502297676 / 0.730182261108864))]
        for nm, kw in var:
            q = dict(f0)
            for k_, x in kw.items():
                q[k_] = f0[k_] * x
            frame(q['MWR'], q['v'], q['md'], q['Lb'])
            r1 = eval_at(card, cls, pt, fit['vt'], q['v'], f_used, zq, nm + ' | S1 vt')
            ent = dict(frame=q, fixed=r1)
            if r1['k0'].get('size_only'):
                wlo, whi = r1['k0']['window']
                vt2 = math.sqrt(wlo * whi) if wlo > 0 else whi / 3.0
                ent['moved'] = eval_at(card, cls, pt, vt2, q['v'], f_used, zq, nm + ' | vt moved to the geometric mean')
            res[nm] = ent
        out['var'] = res
finally:
    L.restore()
outp.write_text(json.dumps(L.jsonable(out), indent=1, default=str), encoding='utf-8', newline='\n')
log('done', L.utc(), 'restored', L.is_restored())
