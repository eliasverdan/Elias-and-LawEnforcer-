"""Test GL-JN2, neutrino side (protocol ../working/GLJN2_PROTOCOL.txt). Runs under python 3.11 WITHOUT
SR/scripts/_deps (GL-NT's and GL-NR's loaders assert this). GL-JN's driver gljn_nu.py is imported read-only for its
frame setter and helpers (set_frame_point, set_c_scale, read_c_scale, frame_A, frame_from_engine, card_of, best_row,
tabs, f_of, same_point); its s1, select and s3 are NOT called (they assert GL-JN's freeze and write into GL-JN's
folder). Through it: GL-NT's glnt_lib, glnt_search (k0_search, h3_search), glnt_engine (prepare, h3_point).
Nothing outside N/gl_joint_nt2_2026-11-11/ is written.

Usage (py -3.11 -B gljn2_nu.py ...):
  control RUN            S0: X5's stored S3 row reproduced (C3); the candidate rule on the stored pool alone (C5);
                         a reduced plumbing run of the S1 driver in GL-NT's own k = 1.25 frame (C6; not a result)
  s1 ANG SET RUN         S1 (decisive): gate K0 and history H3 in point A's frame, ANG = BF or FREE, SET = P or Q
  select RUN             S1 (decisive): the pool (GL-JN's 17 stored fits + the new ones) and the candidates K1-K4
  s3 CAND TAG RUN        S3 (decisive): the candidate's fit in the candidate's own frame (engine output
                         out/S2_c<CAND>_<TAG>.json, TAG = it0, it1 or it2), N5, N6 and the read-outs"""
import sys, os, math, json, time, pathlib, traceback
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
os.environ.pop('GLJN_DRY', None)
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gljn2_common as C2                # noqa: E402
sys.path.insert(1, str(C2.J1 / 'gljn'))
import gljn_nu as JN                     # noqa: E402  (GL-JN, read-only)

L, GS, E, B, S, np = JN.L, JN.GS, JN.E, JN.B, JN.S, JN.np
SQ2 = math.sqrt(2.0)
PINS = ('gljn2/gljn2_nu.py',)
# new seed keys (GL-JN: 20261109100000/600000 and 200000/700000 with job indices 20, 21; its referee: 20261111...
# with job index 40). Seeds are key + 10000 job index + 10 class (glnt_search).
SEEDS = dict(P=dict(K0=dict(A=20261112100000, B=20261112600000), H3=dict(A=20261112200000, B=20261112700000),
                    JOB=dict(BF=50, FREE=51)),
             Q=dict(K0=dict(A=20261113100000, B=20261113600000), H3=dict(A=20261113200000, B=20261113700000),
                    JOB=dict(BF=60, FREE=61)))
DRY_K0 = dict(M_LOG2=10, NPOL=2, NEX=1, NOVER=1, NFEAS=1, MAXITER=100)
DRY_H3 = dict(M_LOG2=9, NPOL=1, NFIT=1, NSEARCH=1, NALL=1, MAXITER=50)


def nofile(p):
    if pathlib.Path(p).exists():
        raise SystemExit('ABORT: %s exists' % p)
    return p


# ====================================================================================================== S1
def s1(ang, sset, run, dry=False):
    """K0 and H3 (GL-NT's searches and sizes, unchanged) in point A's frame with the seed set sset. dry=True is the
    plumbing control: GL-NT's own k = 1.25 frame (one value each), reduced sizes, class 8 only; never a result."""
    h = 'DRY-RUN-NOT-A-RESULT' if dry else C2.assert_frozen(PINS, C2.NU_SOURCES)
    stem = ('dry_' if dry else '') + 'S1_%s_%s_run%d' % (ang, sset, run)
    outp = nofile(C2.OUT / (stem + '.json')); nofile(C2.OUT / (stem + '_output.txt'))
    sys.stdout = L.Tee(C2.OUT / (stem + '_output.txt'))
    sd = SEEDS[sset]
    print('GL-JN2 %s start %s ; prefix %s ; seeds %s' % (stem, C2.utc(), h, json.dumps(sd)))
    print('environment: %s' % json.dumps(L.environment(), default=str))
    JN.set_c_scale(JN.read_c_scale())
    if dry:
        src = C2.load(C2.GLMF / 'glnt' / 'h3_out' / 'h3_job_04_run1.json')['frame']
        fa = dict(MWR=src['M_WR'], v=src['w'], md=src['M_DELTA'][1], Lb=src['Lambda_beta'][0])
    else:
        fa = JN.frame_A()
    frame = JN.set_frame_point(fa['MWR'], fa['v'], fa['md'], fa['Lb'])
    print('frame: %s' % json.dumps(C2.clean(frame)))
    out = dict(ang=ang, sset=sset, seeds=sd, frame=frame, frame_engine=fa, frozen_prefix_sha256=h, failed=False,
               dry=dry)
    try:
        card = JN.card_of(ang)
        cls8 = [q for q in card.classes if q[0] == 8] if dry else None
        job = 99 if dry else sd['JOB'][ang]
        k0 = GS.k0_search(card, job, sd['K0'], sizes=DRY_K0 if dry else None, classes=cls8,
                          log=lambda s: print(s, flush=True), tag='K0 %s %s' % (ang, sset))
        fits = [e for e in k0['exact'] if e.get('fit')]
        print('K0 %s %s: exact %d, fits %d, F_exact max %.4f, diagnostics %s (%.0f s)'
              % (ang, sset, k0['n_exact'], k0['n_fits'], k0['F_exact_max'], k0['diagnostics'], k0['seconds']),
              flush=True)
        out['k0'] = k0
        if fits:
            h3 = GS.h3_search(card, job, fits, sd['H3'], JN.tabs(), sizes=DRY_H3 if dry else None, classes=cls8,
                              log=lambda s: print(s, flush=True), tag='H3 %s %s' % (ang, sset),
                              z_list=(10.0, 15.0, 20.0) if dry else None)
            out['h3'] = h3
            print('H3 %s %s: candidates %d, admitted %d (%.0f s)'
                  % (ang, sset, len(h3['candidates']),
                     sum(1 for c in h3['candidates'] if c['h3'].get('n_admitted', 0) > 0), h3['seconds']), flush=True)
    except Exception:
        out.update(failed=True, error=traceback.format_exc())
        print(out['error'], flush=True)
    finally:
        L.restore()
    C2.dump(outp, L.jsonable(out))
    print('%s done %s ; restored %s' % (stem, C2.utc(), L.is_restored()))
    return out


def entries_from(o, v, origin):
    """the admitted fits of one S1 output as pool entries (the fields of GL-JN's select)."""
    pool = []
    for i, c in enumerate(o.get('h3', {}).get('candidates', [])):
        hh = c['h3']
        if not hh.get('prepared'):
            continue
        br = JN.best_row(hh['rows'])
        if br is None:
            continue
        k0 = c['k0']
        pool.append(dict(ang=o['ang'], idx=i, src=c['src'], u=c['u'], cls=c['cls'], M=hh['M'], f=JN.f_of(hh['M'], v),
                         vt=k0['vt'], BR=br['BR_adm'], p=br['p'], T_RH=br['T_RH'], z_p=br['z_p'],
                         m_phi=br['m_phi'], K_p=br['K_p'], lam_eff=br['lam_eff'],
                         Lambda5_over_mphi=br['Lambda5_over_mphi'], n_adm_rows=hh['n_admitted'],
                         ml=k0['ml'], Sigma=k0['Sigma'], mbb=k0['mbb'], delta=k0['delta'], s23=k0['s23'],
                         f_need_glnt=k0['f_need'], pf=k0['pf'].get('verdict'), F=k0['F'], origin=origin))
    return pool


def rule(pool):
    """the candidate rule (protocol s.3.4). pool: entries with M, f, BR, origin. Returns (distinct, candidates)."""
    T = C2.T_F3; lo, hi = C2.F3_RANGE
    pool = sorted(pool, key=lambda q: q['BR'])
    distinct = []
    for q in pool:
        if not any(JN.same_point(q['M'], d['M']) for d in distinct):
            distinct.append(dict(q))
    for q in distinct:
        q['dist'] = abs(q['f'][2] - T)
        q['new'] = bool(q['origin'] != 'GL-JN')
    rank = sorted(distinct, key=lambda q: (q['dist'], q['BR']))
    cands = []

    def add(q, role, why, need_range):
        if q is None or len(cands) >= 4:
            return
        if any(q is c['_q'] for c in cands):
            return
        if need_range and not (lo <= q['f'][2] <= hi):
            return
        cands.append(dict(q, role=role, why=[why], _q=q))
    if rank:
        add(rank[0], 'K1', 'nearest |f_3 - %.2f| (%.6f)' % (T, rank[0]['dist']), False)
    if len(rank) > 1:
        add(rank[1], 'K2', 'second nearest |f_3 - %.2f| (%.6f)' % (T, rank[1]['dist']), False)
    newr = [q for q in rank if q['new']]
    if newr:
        add(newr[0], 'K3', 'nearest among the new-seed fits (%.6f)' % newr[0]['dist'], True)
    lowbr = [q for q in rank if q['BR'] < C2.BR_K4]
    if lowbr:
        add(lowbr[0], 'K4', 'nearest with BR below %.0e (%.6f)' % (C2.BR_K4, lowbr[0]['dist']), True)
    for i, c in enumerate(cands):
        c['id'] = i + 1
        del c['_q']
    return distinct, rank, cands


def dirac_basis(cands, fa):
    """read-out (ESTIMATE, not part of the rule): the Majorana matrix in the basis where m_D is diagonal (as
    GL-JN's select)."""
    JN.set_c_scale(JN.read_c_scale())
    JN.set_frame_point(fa['MWR'], fa['v'], fa['md'], fa['Lb'])
    try:
        for c in cands:
            card = JN.card_of(c['ang']); cls = {q[0]: q for q in card.classes}[c['cls']]
            pt = card.point(np.atleast_2d(np.asarray(c['u'], float)), cls)
            Gm, ok, vtu, cm = B.reconstruct_mp(pt['mh'][0], pt['V'][0], card.D, ('fixed', c['vt']), B.IN['w'], cls[2])
            Mx, mDp, Gd = B.heavy_basis_mp(Gm, pt['V'][0], card.D, B.IN['w'])
            Xd = np.einsum('ij,jk,lk->il', np.conj(pt['V'][0]), Gd, np.conj(pt['V'][0]))
            c['M_recheck'] = [float(x) for x in Mx]
            c['f_matrix_dirac_basis_abs'] = (SQ2 * np.abs(Xd)).tolist()
    finally:
        L.restore()


def latest(pattern):
    fs = sorted(C2.OUT.glob(pattern), key=lambda p: int(p.stem.rsplit('run', 1)[1]))
    return fs[-1] if fs else None


def select(run, control=False):
    """the pool and the candidates. control=True (before the freeze): the rule on GL-JN's stored 17 fits alone, output
    out/control_select_run<run>.json."""
    h = 'CONTROL' if control else C2.assert_frozen(PINS, C2.NU_SOURCES)
    stem = ('control_select_run%d' if control else 'S1_candidates_run%d') % run
    outp = nofile(C2.OUT / (stem + '.json'))
    if not control:
        sys.stdout = L.Tee(nofile(C2.OUT / ('S1_select_run%d_output.txt' % run)))
    fa = JN.frame_A(); v = fa['v']
    st = C2.load(C2.J1OUT / 'S1_candidates_run1.json')
    pool = [dict(q, origin='GL-JN') for q in st['admitted']]
    info = dict(n_stored=len(pool), new={})
    if not control:
        for sset in ('P', 'Q'):
            for ang in ('BF', 'FREE'):
                f = latest('S1_%s_%s_run*.json' % (ang, sset))
                if f is None:
                    raise SystemExit('ABORT: no S1 output for %s %s' % (ang, sset))
                o = C2.load(f)
                if o.get('failed'):
                    raise SystemExit('ABORT: %s is a failed run' % f.name)
                ent = entries_from(o, v, 'new %s %s' % (ang, sset))
                info['new']['%s %s' % (ang, sset)] = dict(file=f.name, k0_fits=o.get('k0', {}).get('n_fits', 0),
                                                         h3_candidates=len(o.get('h3', {}).get('candidates', [])),
                                                         admitted=len(ent))
                pool += ent
    distinct, rank, cands = rule(pool)
    dirac_basis(cands, fa)
    n_range = sum(1 for q in distinct if C2.F3_RANGE[0] <= q['f'][2] <= C2.F3_RANGE[1])
    print('pool: stored %d, new %s; admitted %d, distinct %d, with f_3 in [%.2f, %.4f]: %d'
          % (info['n_stored'], json.dumps(info['new']), len(pool), len(distinct), *C2.F3_RANGE, n_range))
    for q in rank:
        print('  %-14s %-4s M (%.3e, %.3e, %.3e) f_3 %.5f |f_3-T| %.5f BR %.4e p %d z_p %g T_RH %.3e vt %.2e F %.4f'
              % (q['origin'], q['ang'], *q['M'], q['f'][2], q['dist'], q['BR'], q['p'], q['z_p'], q['T_RH'], q['vt'],
                 q['F']))
    print('candidates:')
    for c in cands:
        print('  id %d %s [%s] %s %s: M (%.4e, %.4e, %.4e) GeV, f (%.3e, %.6e, %.6f), BR %.4e, T_RH %.3e, m_phi %.3e'
              % (c['id'], c['role'], '; '.join(c['why']), c['origin'], c['ang'], *c['M'], *c['f'], c['BR'], c['T_RH'],
                 c['m_phi']))
        print('      |f| in the basis where m_D is diagonal: %s'
              % np.round(np.array(c['f_matrix_dirac_basis_abs']), 6).tolist())
    out = dict(frozen_prefix_sha256=h, frame_engine=fa, info=info, T=C2.T_F3, admitted=pool, distinct=distinct,
               ranked=[dict(M=q['M'], f3=q['f'][2], dist=q['dist'], BR=q['BR'], origin=q['origin'], ang=q['ang'])
                       for q in rank], candidates=cands, n_in_range=n_range, c_scale=JN.read_c_scale())
    C2.dump(outp, out)
    return out


# ====================================================================================================== S3
def eval_fit(card, cls, pt, vt, z_list=None, h3=True):
    """GL-JN's gljn_nu.eval_fit (copied) with two options: z_list (a reduced z grid, for read-outs only) and h3=False
    (the K0 part alone: the masses and P_F's window)."""
    spec = ('fixed', vt)
    G, ok, vtu, cm = B.reconstruct_mp(pt['mh'][0], pt['V'][0], card.D, spec, B.IN['w'], cls[2])
    rec = dict(vt=float(np.real(vt)), exists=bool(ok), fit=False)
    if not ok:
        return rec
    M, mDp, Gd = B.heavy_basis_mp(G, pt['V'][0], card.D, B.IN['w'])
    vtr = float(np.real(vtu)); Delta = float(max(cm))
    pf = S.pf_record(vtu, Gd, pt['V'][0], card.D)
    wlo, whi = pf['window_abs_vt']
    fit = bool(vtr > 0 and M[0] > 0 and M[2] <= B.IN['cap'] and pf['pf_consistent'] and Delta <= B.TUNE)
    only_size = bool(vtr > 0 and M[0] > 0 and M[2] <= B.IN['cap'] and Delta <= B.TUNE and pf['sign_consistent']
                     and not pf['pf_consistent'])
    Xd = np.einsum('ij,jk,lk->il', np.conj(pt['V'][0]), Gd, np.conj(pt['V'][0]))
    rec.update(M=[float(x) for x in M], Delta=Delta, pf=pf, window=(wlo, whi), fit=fit, fails_by_size_only=only_size,
               cap=B.IN['cap'], M3_le_cap=bool(M[2] <= B.IN['cap']),
               f_matrix_dirac_basis_abs=(SQ2 * np.abs(Xd)).tolist(), f33_dirac_basis=float(SQ2 * abs(Xd[2, 2])))
    if not h3:
        return rec
    P = E.prepare(pt['mh'][0], pt['V'][0], card.D, spec, cls[2])
    if P.get('exists') and P.get('accepted'):
        rows = E.h3_point(P) if z_list is None else E.h3_point(P, z_list=z_list)
        br = JN.best_row(rows)
        rec.update(h3_rows=len(rows), n_admitted=sum(1 for r in rows if r.get('admitted')), best=br)
    else:
        rec.update(h3_rows=0, n_admitted=0, best=None)
    rec['admitted'] = bool(fit and rec['n_admitted'] > 0)
    return rec


def s3_eval(c, rec, log=print):
    """the candidate c's fit in the frame of the engine record rec: GL-JN's S3 (fixed vt; one move to the window's
    geometric mean if the fit fails by P_F's size window only), N5, N6, and the read-outs of the protocol s.3.6."""
    fe = JN.frame_from_engine(rec)
    JN.set_c_scale(JN.read_c_scale())
    frame = JN.set_frame_point(fe['MWR'], fe['v'], fe['md'], fe['Lb'])
    log('frame: %s' % json.dumps(C2.clean(frame)))
    f_used = rec['majorana']['f_mu_e']; M_eng = rec['majorana']['M']
    res = dict(frame=frame, frame_engine=fe, f_used=f_used, M_engine=M_eng)
    try:
        card = JN.card_of(c['ang']); cmap = {q[0]: q for q in card.classes}; cls = cmap[c['cls']]
        pt = card.point(np.atleast_2d(np.asarray(c['u'], float)), cls)
        t0 = time.time()
        r1 = eval_fit(card, cls, pt, c['vt'])
        used = r1; moved = None
        if r1.get('fails_by_size_only'):
            wlo, whi = r1['window']
            vt2 = math.sqrt(wlo * whi) if wlo > 0 else whi / 3.0
            moved = eval_fit(card, cls, pt, vt2)
            used = moved
        res.update(fixed_vt=r1, moved_vt=moved)
        log('fixed vt %.4e: fit %s admitted %s%s [%.0f s]'
            % (c['vt'], r1.get('fit'), r1.get('admitted'), '' if moved is None else
               ' ; vt moved to %.3e: fit %s admitted %s' % (moved['vt'], moved.get('fit'), moved.get('admitted')),
               time.time() - t0))
        if used.get('M'):
            f_need = JN.f_of(used['M'], fe['v'])
            ok6 = [C2.n6_ok(a, b) for a, b in zip(f_used, f_need)]
            res.update(M_fit=used['M'], f_need=f_need, dev=[a - b for a, b in zip(f_used, f_need)],
                       rel=[(a / b - 1) if b > 0 else None for a, b in zip(f_used, f_need)], N6_each=ok6,
                       N6=bool(all(ok6)), N5=bool(used.get('admitted')), best=used.get('best'), vt_used=used['vt'])
        else:
            res.update(N5=False, N6=False, note='the fit does not exist in this frame')
        # ---- read-outs (reported; they enter no flag)
        ro = {}
        if r1.get('exists'):
            wlo, whi = r1['window']
            vts = dict(S1=c['vt'], lower_edge=(wlo if wlo > 0 else None),
                       geo_mean=(math.sqrt(wlo * whi) if wlo > 0 else whi / 3.0), upper_edge=whi)
            resid = {}
            for nm, vt in vts.items():
                if vt is None or not vt > 0:
                    resid[nm] = None; continue
                k = eval_fit(card, cls, pt, vt, h3=False)
                if not k.get('M'):
                    resid[nm] = dict(vt=vt, exists=False); continue
                fn = JN.f_of(k['M'], fe['v'])
                resid[nm] = dict(vt=vt, M=k['M'], f_need=fn, rel=[(a / b - 1) for a, b in zip(f_used, fn)],
                                 in_window=bool(k['pf']['pf_consistent']), M3_le_cap=k['M3_le_cap'])
            ro['N6_residual_by_vt'] = resid
            log('N6 residual of f_3 by vt: %s' % {k: (None if (v is None or 'rel' not in v) else round(v['rel'][2], 5))
                                                   for k, v in resid.items()})
            # the engine's own type-II coefficient (referee S5): vt = 4 c w T_b / M_Delta^2
            t2 = (rec.get('typeII') or {}).get('at_mR')
            pf = r1['pf']
            if t2 and 'c_eng' in t2:
                Tb = float(pf['T_b'])
                vt_eng = 4 * t2['c_eng'][0] * fe['v'] * Tb / fe['md'] ** 2
                zb = None if not (used.get('best')) else (float(used['best']['z_p']),)
                re_ = eval_fit(card, cls, pt, vt_eng, z_list=zb) if vt_eng > 0 else dict(exists=False)
                ceff = pf.get('c_eff_Lambda')
                ro['typeII'] = dict(c_eng=t2['c_eng'][0], ratio_to_log_mR=t2.get('ratio'), c_eff_frame=ceff,
                                    c_band=pf.get('c_band'), vt_eng=vt_eng, fit=re_.get('fit'),
                                    admitted=re_.get('admitted'), M=re_.get('M'),
                                    BR=None if not re_.get('best') else re_['best']['BR_adm'],
                                    z_list=zb,
                                    ratio_to_c_eff=(t2['c_eng'][0] / float(ceff)) if ceff else None)
                log('engine type-II coefficient %s (%.3f of ln(Lb^2/mR^2)/32 pi^2; frame c_eff %s, band %s) -> vt %.4e: '
                    'fit %s admitted %s BR %s' % (t2['c_eng'][0], t2.get('ratio') or float('nan'), ceff,
                                                  pf.get('c_band'), vt_eng, re_.get('fit'), re_.get('admitted'),
                                                  ro['typeII']['BR']))
            # how tuned the type-I point is (referee S4): single heavy states' see-saw terms against the whole
            P = E.prepare(pt['mh'][0], pt['V'][0], card.D, ('fixed', used['vt']), cls[2], apply_cap=False)
            if P.get('exists'):
                mDp = np.asarray(P['mDp']); Mh_ = np.asarray(P['M'])
                terms = [np.outer(mDp[:, i], mDp[:, i]) / Mh_[i] for i in range(3)]
                tot = sum(terms)
                nrm = [float(np.linalg.norm(t)) * 1e9 for t in terms]
                tot_eV = float(np.linalg.norm(tot)) * 1e9
                ro['tuning'] = dict(single_eV=nrm, total_eV=tot_eV,
                                    pair23_eV=float(np.linalg.norm(terms[1] + terms[2])) * 1e9,
                                    factor=max(nrm[1], nrm[2]) / tot_eV,
                                    K=np.asarray(P['K']).sum(axis=-1).tolist() if np.ndim(P['K']) == 2 else None,
                                    h_abs=(np.abs(mDp) / B.V_EW).tolist())
                log('type-I terms |m^(i)| (eV): %s ; |sum| %.4f ; cancellation factor %.2f ; K_i %s'
                    % (nrm, tot_eV, ro['tuning']['factor'], ro['tuning']['K']))
        res['readouts'] = ro
    finally:
        L.restore()
    if res.get('M_fit'):
        b = res.get('best') or {}
        log('M_fit %s ; f_need %s ; f used (engine, mu_e) %s ; relative %s ; N6 each %s -> N6 %s ; N5 %s ; BR %s '
            'T_RH %s m_phi %s' % (res['M_fit'], res['f_need'], f_used, res['rel'], res['N6_each'], res['N6'],
                                  res['N5'], b.get('BR_adm'), b.get('T_RH'), b.get('m_phi')))
    return res


def s3(cand, tag, run):
    h = C2.assert_frozen(PINS, C2.NU_SOURCES)
    outp = nofile(C2.OUT / ('S3_c%d_%s.json' % (cand, tag)))
    sys.stdout = L.Tee(nofile(C2.OUT / ('S3_c%d_%s_run%d_output.txt' % (cand, tag, run))))
    print('GL-JN2 S3 candidate %d %s run %d %s ; prefix %s' % (cand, tag, run, C2.utc(), h))
    cs = C2.load(latest('S1_candidates_run*.json'))
    c = [q for q in cs['candidates'] if q['id'] == cand][0]
    eng = C2.load(C2.OUT / ('S2_c%d_%s.json' % (cand, tag)))
    rec = eng['final']
    out = dict(cand=cand, tag=tag, role=c['role'], frozen_prefix_sha256=h,
               fit_S1=dict(M=c['M'], f=c['f'], vt=c['vt'], BR=c['BR'], origin=c['origin']))
    if not (rec.get('adm') and rec.get('gw_ok') and rec['L_levels']['six_M_over_MWR']):
        out.update(frame=None, N5=None, N6=None, note='no GW point or no positive six-fold Delta_L level: no frame')
        print(out['note'])
        C2.dump(outp, out)
        return
    out.update(s3_eval(c, rec))
    C2.dump(outp, L.jsonable(out))
    print('S3 done %s ; restored %s' % (C2.utc(), L.is_restored()))


# ====================================================================================================== S0: controls
def control(run):
    C2.check_sources(C2.NU_SOURCES)
    outp = nofile(C2.OUT / ('control_nu_run%d.json' % run))
    sys.stdout = L.Tee(nofile(C2.OUT / ('control_nu_run%d_output.txt' % run)))
    print('GL-JN2 neutrino-side control run %d %s' % (run, C2.utc()))
    print('environment: %s' % json.dumps(L.environment(), default=str))
    out = dict(env=L.environment())
    # C3: X5's stored S3 row (GL-JN out/S3_c5_it0.json) reproduced by this test's s3_eval
    c5 = [q for q in C2.load(C2.J1OUT / 'S1_candidates_run2.json')['candidates'] if q['id'] == 5][0]
    rec = C2.load(C2.J1OUT / 'S2_c5_it0.json')['final']
    st = C2.load(C2.J1OUT / 'S3_c5_it0.json')
    t0 = time.time()
    res = s3_eval(c5, rec)
    dBR = abs(res['best']['BR_adm'] / st['best']['BR_adm'] - 1)
    dfn = max(abs(a / b - 1) for a, b in zip(res['f_need'], st['f_need']))
    ok3 = bool(dBR < 1e-9 and dfn < 1e-12 and res['N5'] == st['N5'] and res['N6'] == st['N6']
               and abs(res['best']['BR_adm'] - 2.163e-2) < 1e-5)
    print('C3: X5 S3 row: BR %.10e (stored %.10e, rel dev %.1e); f_need rel dev %.1e; N5 %s N6 %s [%.0f s] -> %s'
          % (res['best']['BR_adm'], st['best']['BR_adm'], dBR, dfn, res['N5'], res['N6'], time.time() - t0,
             'PASS' if ok3 else 'FAIL'))
    out['C3'] = dict(BR=res['best']['BR_adm'], BR_stored=st['best']['BR_adm'], dBR=dBR, dfn=dfn, N5=res['N5'],
                     N6=res['N6'], rel=res['rel'], readouts=res.get('readouts'), ok=ok3)
    # C5: the candidate rule on the stored pool alone
    sel = select(run, control=True)
    cc = sel['candidates']
    ok5 = bool(len(cc) == 2 and JN.same_point(cc[0]['M'], c5['M']) and abs(cc[0]['f'][2] - 0.4441124) < 1e-6
               and abs(cc[1]['f'][2] - 0.45348) < 1e-4 and len(sel['distinct']) == 17 and sel['n_in_range'] == 4)
    print('C5: the rule on the stored 17 fits alone: %s ; distinct %d ; in [0.20, 0.5682] %d -> %s'
          % ([(c['role'], round(c['f'][2], 5)) for c in cc], len(sel['distinct']), sel['n_in_range'],
             'PASS' if ok5 else 'FAIL'))
    out['C5'] = dict(cands=[(c['role'], c['f'][2], c['BR'], c['origin']) for c in cc], ok=ok5)
    # C5b: the pool entries built by entries_from from GL-JN's own S1 outputs equal GL-JN's stored pool
    stored = C2.load(C2.J1OUT / 'S1_candidates_run1.json')['admitted']
    vA = JN.frame_A()['v']
    n_eq = 0; n_all = 0
    for ang in ('BF', 'FREE'):
        ent = entries_from(C2.load(C2.J1OUT / ('S1_%s_run1.json' % ang)), vA, 'GL-JN')
        ref = [q for q in stored if q['ang'] == ang]
        n_all += len(ref)
        if len(ent) == len(ref):
            for a, b in zip(sorted(ent, key=lambda q: q['idx']), sorted(ref, key=lambda q: q['idx'])):
                a = dict(a); a.pop('origin')
                n_eq += int(json.dumps(C2.clean(a), sort_keys=True) == json.dumps(C2.clean(b), sort_keys=True))
    ok5b = bool(n_all == 17 and n_eq == 17)
    print('C5b: pool entries rebuilt from GL-JN\'s S1 outputs: %d of %d identical to the stored pool -> %s'
          % (n_eq, n_all, 'PASS' if ok5b else 'FAIL'))
    out['C5b'] = dict(n_equal=n_eq, n_all=n_all, ok=ok5b)
    ok5 = bool(ok5 and ok5b)
    sys.stdout.flush()
    # C6: plumbing of the S1 driver and of the pool entries (reduced sizes, GL-NT's own k = 1.25 frame; not a result)
    base = sys.stdout
    o = s1('BF', 'P', run, dry=True)
    sys.stdout = base
    ent = entries_from(o, o['frame_engine']['v'], 'dry') if not o.get('failed') else []
    keys_ok = all(set(st_.keys()) - {'origin'} <= set(e.keys()) for e in ent
                  for st_ in C2.load(C2.J1OUT / 'S1_candidates_run1.json')['admitted'][:1])
    ok6 = bool(not o.get('failed') and o['k0']['n_exact'] > 0 and keys_ok and L.is_restored())
    print('C6: dry S1 driver: failed %s, K0 exact %d fits %d, H3 candidates %s, pool entries %d (keys ok %s) -> %s'
          % (o.get('failed'), o.get('k0', {}).get('n_exact', 0), o.get('k0', {}).get('n_fits', 0),
             None if 'h3' not in o else len(o['h3']['candidates']), len(ent), keys_ok, 'PASS' if ok6 else 'FAIL'))
    out['C6'] = dict(failed=o.get('failed'), n_exact=o.get('k0', {}).get('n_exact'), n_entries=len(ent), ok=ok6)
    out['restored'] = L.is_restored()
    out['all_ok'] = bool(ok3 and ok5 and ok6 and out['restored'])
    print('restored %s ; NEUTRINO-SIDE CONTROLS: %s' % (out['restored'], 'ALL PASS' if out['all_ok'] else 'FAIL'))
    C2.dump(outp, L.jsonable(out))


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'control':
        control(int(sys.argv[2]))
    elif cmd == 's1':
        s1(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    elif cmd == 'select':
        select(int(sys.argv[2]))
    elif cmd == 's3':
        s3(int(sys.argv[2]), sys.argv[3], int(sys.argv[4]))
    else:
        raise SystemExit('unknown command')
