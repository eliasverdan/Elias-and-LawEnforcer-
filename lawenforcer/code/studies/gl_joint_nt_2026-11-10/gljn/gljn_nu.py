"""Test GL-JN, neutrino side (protocol ../working/GLJN_PROTOCOL.txt). Runs under python 3.11 WITHOUT SR/scripts/_deps
(GL-NT's and GL-NR's loaders assert this), with GL-NT's code imported read-only: glnt_lib (frame, K0 margin),
glnt_search (k0_search, h3_search, exact_h3), glnt_engine (prepare, h3_point). Nothing of GL-NT is edited or written.

What is added here: the frame of ONE engine point instead of GL-W's window rows:
  M_WR and w = v of the point (the engine's GW vev; M_i = f_i v / sqrt2), Lambda_beta = the point's Lambda_b (both
  ends of the band), M_Delta = the point's computed colour-singlet Delta_L level (one value: bracket and P_F window).

Usage (py -3.11 -B gljn_nu.py ...):
  control RUN            S0: one stored GL-NT row reproduced; the frame setter against GL-NT's own
  s1 ANG RUN             S1 (decisive): gate K0 and history H3 in point A's frame, ANG = BF or FREE
  select RUN S1RUN       S1 (decisive): the admitted fits and the candidates, by the frozen rule
  s3 CAND TAG RUN        S3 (decisive): the candidate's fit in the candidate's own frame (engine output
                         out/S2_c<CAND>_<TAG>.json, TAG = it0, it1, it2 or e1), N5, N6"""
import sys, os, math, json, time, pickle, pathlib, traceback
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gljn_common as CM                 # noqa: E402
sys.path.insert(0, str(CM.GLMF / 'glnt'))
import glnt_lib as L                     # noqa: E402  (GL-NT, read-only)
import glnt_search as GS                 # noqa: E402
import glnt_engine as E                  # noqa: E402

B, S, np, mp = L.B, L.S, L.np, L.mp
PINS = ('gljn/gljn_common.py', 'gljn/gljn_nu.py')
SEEDS_K0 = dict(A=20261109100000, B=20261109600000)       # GL-NT's seed keys; job indices 20 (BF), 21 (FREE) are new
SEEDS_H3 = dict(A=20261109200000, B=20261109700000)
JOB_IDX = dict(BF=20, FREE=21)
C_SCALE = 1.0                            # multiplies the leading-log type-II coefficient (protocol s.3.3)
# plumbing test only (never a result): GLJN_DRY = a scratch directory with mock inputs; outputs go there, the freeze
# is not asserted, the searches use small sizes and class 8 only
DRY = os.environ.get('GLJN_DRY')
OUTD = pathlib.Path(DRY) if DRY else CM.OUT
DRY_K0 = dict(M_LOG2=10, NPOL=2, NEX=1, NOVER=1, NFEAS=1, MAXITER=100)
DRY_H3 = dict(M_LOG2=9, NPOL=1, NFIT=1, NSEARCH=1, NALL=1, MAXITER=50)


def frozen():
    return 'DRY-RUN-NOT-A-RESULT' if DRY else CM.assert_frozen(PINS)
_ORIG_CEFF = S.c_eff


def set_c_scale(kappa):
    """the type-II coefficient of the frame = kappa x the record's leading log (kappa = 1: GL-NT's P_F rule)."""
    global C_SCALE
    C_SCALE = float(kappa)
    S.c_eff = (lambda Ls, Lam: C_SCALE * _ORIG_CEFF(Ls, Lam)) if C_SCALE != 1.0 else _ORIG_CEFF


def set_frame_point(MWR, v, md, lam):
    """The frame of one point. MWR, v in GeV; md = (lo, mid, hi) in GeV (CP-asymmetry bracket; P_F window [lo, hi];
    mid the central value) or one number; lam = (Lambda_beta,min, Lambda_beta,max) or one number.
    Built on GL-NT's set_frame (k = MWR / m_R: tail rule, T_g, H1, vt chart, the window cap f <= 0.5681), then
    w, G_R, the M_Delta values and the Lambda_beta band are overridden."""
    k = MWR / L.MR0
    L.set_frame(k, band='x2', lam='rec', tail='mov', cap='window')
    B.IN['w'] = float(v)
    B.G_R = math.sqrt(2.0) * B.M_WR / B.IN['w']
    if np.isscalar(md):
        lo = mid = hi = float(md); B.M_DELTA = (mid,)
    else:
        lo, mid, hi = (float(x) for x in md); B.M_DELTA = (lo, mid, hi)
    B.IN['mR'] = mid
    S.MD_LO, S.MD_HI = lo, hi
    l0, l1 = (float(lam), float(lam)) if np.isscalar(lam) else (float(lam[0]), float(lam[1]))
    S.LAMBDA_U, S.MBAR_PL = l0, l1
    L.FRAME.update(k=k, band='point', lam='point', M_WR=B.M_WR, w=B.IN['w'], cap_value=B.IN['cap'], T_G=B.T_G,
                   M_DELTA=tuple(B.M_DELTA), MD_band=(S.MD_LO, S.MD_HI), Lambda_beta=(S.LAMBDA_U, S.MBAR_PL),
                   TAIL_M=B.TAIL_M, VT=(B.VT_LO, B.VT_HI), G_R=B.G_R, c_scale=C_SCALE)
    return dict(L.FRAME)


def state_snapshot():
    return dict(IN={k: (v.tolist() if hasattr(v, 'tolist') else v) for k, v in B.IN.items()}, M_WR=B.M_WR, G_R=B.G_R,
                T_G=B.T_G, H1=B.HISTORIES['H1'], M_DELTA=tuple(B.M_DELTA), TAIL_M=B.TAIL_M, VT=(B.VT_LO, B.VT_HI),
                MD=(S.MD_LO, S.MD_HI), LAM=(S.LAMBDA_U, S.MBAR_PL))


def frame_from_engine(rec):
    """frame parameters from an engine record (gljn_eng.record): M_WR, v, the six-fold Delta_L level, Lambda_b."""
    gw = rec['base']['GW']
    six = rec['L_levels']['six_M_over_MWR']
    return dict(MWR=gw['MWR'], v=gw['v'], md_over_MWR=six, md=None if six is None else six * gw['MWR'],
                Lb=float(rec.get('Lb', CM.LB_A)),
                k_engine=rec['MWR_over_mR'])


def f_of(M, v):
    return [math.sqrt(2.0) * float(m) / v for m in M]


def tabs():
    with open(L.GLNR_DIR / 'kappa_tables.pkl', 'rb') as f:
        return pickle.load(f)


def card_of(ang):
    return B.Card('T0-P(real)', 'R', history='H2', free_osc=(ang == 'FREE'))


def best_row(rows):
    adm = [r for r in rows if r.get('admitted')]
    return min(adm, key=lambda r: r['BR_adm']) if adm else None


# ====================================================================================================== S0: control
def control(run):
    sys.stdout = L.Tee(CM.OUT / ('control_nu_run%d_output.txt' % run))
    print('GL-JN neutrino-side control run %d %s' % (run, CM.utc()))
    print('environment: %s' % json.dumps(L.environment(), default=str))
    out = dict(env=L.environment())
    src = json.loads((CM.GLMF / 'glnt' / 'h3_out' / 'h3_job_04_run1.json').read_text(encoding='utf-8'))
    cands = [c for c in src['candidates'] if c['h3'].get('prepared') and c['h3']['n_admitted'] > 0]
    c = min(cands, key=lambda q: q['h3']['BR_adm_min'])
    row0 = best_row(c['h3']['rows'])
    print('stored row: job 04 (k 1.25, BF), %s, cls %d, M %s, best row p %d z_p %g T_RH %.6e BR_adm %.10e'
          % (c['src'], c['cls'], c['h3']['M'], row0['p'], row0['z_p'], row0['T_RH'], row0['BR_adm']))
    # (a) GL-NT's own frame
    L.set_frame(1.25, band='x2', lam='lb', tail='mov', cap='window')
    snapA = state_snapshot()
    card = card_of('BF'); cmap = {q[0]: q for q in card.classes}
    t0 = time.time()
    ek = L.k0_exact(card, c['u'], cmap[c['cls']])
    ha = GS.exact_h3(card, c['u'], cmap[c['cls']], z_list=(row0['z_p'],))
    ra = best_row(ha['rows'])
    L.restore()
    dM = max(abs(a / b - 1) for a, b in zip(ha['M'], c['h3']['M']))
    dBR = abs(ra['BR_adm'] / row0['BR_adm'] - 1)
    okA = bool(ek['fit'] and dM < 1e-9 and dBR < 1e-9 and ra['p'] == row0['p'])
    print('(a) GL-NT frame: K0 fit %s (stored %s), F %.6f (stored %.6f); M rel dev %.2e; BR_adm %.10e (rel dev %.2e) '
          '[%.0f s] -> %s' % (ek['fit'], c['k0']['fit'], ek['F'], c['k0']['F'], dM, ra['BR_adm'], dBR, time.time() - t0,
                             'PASS' if okA else 'FAIL'))
    # (b) the point-frame setter with GL-NT's own numbers must give the same module state and the same row
    fr = src['frame']
    set_frame_point(fr['M_WR'], fr['w'], fr['M_DELTA'], fr['Lambda_beta'])
    snapB = state_snapshot()
    same = bool(json.dumps(CM.clean(snapA), sort_keys=True) == json.dumps(CM.clean(snapB), sort_keys=True))
    diffs = {k: (snapA[k], snapB[k]) for k in snapA if json.dumps(CM.clean(snapA[k]), sort_keys=True)
             != json.dumps(CM.clean(snapB[k]), sort_keys=True)}
    hb = GS.exact_h3(card_of('BF'), c['u'], cmap[c['cls']], z_list=(row0['z_p'],))
    rb = best_row(hb['rows'])
    L.restore()
    okB = bool(rb is not None and abs(rb['BR_adm'] / ra['BR_adm'] - 1) < 1e-9 and (same or all(
        isinstance(a, (float, tuple, list)) for a, _ in diffs.values())))
    print('(b) point-frame setter with GL-NT\'s numbers: module state identical %s; differences %s; BR_adm %.10e -> %s'
          % (same, json.dumps(CM.clean(diffs)), rb['BR_adm'] if rb else float('nan'), 'PASS' if okB else 'FAIL'))
    # (c) a one-value frame (the kind used in S1): machinery only, on the same stored point, GL-NT's k = 1.25 numbers
    #     with M_Delta collapsed to its central value and Lambda_beta to its lower end; no A number enters.
    set_frame_point(fr['M_WR'], fr['w'], fr['M_DELTA'][1], fr['Lambda_beta'][0])
    hc = GS.exact_h3(card_of('BF'), c['u'], cmap[c['cls']], z_list=(row0['z_p'],))
    ekc = L.k0_exact(card_of('BF'), c['u'], cmap[c['cls']])
    rc = best_row(hc['rows'])
    L.restore()
    okC = bool(hc.get('prepared') and len(hc['rows']) > 0)
    print('(c) one-value frame runs: prepared %s rows %d; K0 fit %s; BR_adm %s (not a result: GL-NT\'s k = 1.25 numbers, '
          'central M_Delta, lowest Lambda_b) -> %s' % (hc.get('prepared'), len(hc['rows']), ekc['fit'],
                                                        rc['BR_adm'] if rc else None, 'PASS' if okC else 'FAIL'))
    # (d) the searches run in a one-value frame (machinery only: reduced sizes, class 8 only, GL-NT's k = 1.25 numbers)
    set_frame_point(fr['M_WR'], fr['w'], fr['M_DELTA'][1], fr['Lambda_beta'][0])
    try:
        cardd = card_of('BF'); cls8 = [q for q in cardd.classes if q[0] == 8]
        t0 = time.time()
        k0d = GS.k0_search(cardd, 99, SEEDS_K0, sizes=dict(M_LOG2=10, NPOL=2, NEX=1, NOVER=1, NFEAS=1, MAXITER=100),
                           classes=cls8, log=lambda s: None)
        fitsd = [e for e in k0d['exact'] if e.get('fit')]
        h3d = GS.h3_search(cardd, 99, fitsd, SEEDS_H3, tabs(), sizes=dict(M_LOG2=9, NPOL=1, NFIT=1, NSEARCH=1, NALL=1,
                                                                         MAXITER=50),
                           classes=cls8, log=lambda s: None, z_list=(10.0, 15.0)) if fitsd else None
        okD = bool(k0d['n_exact'] > 0 and (h3d is None or all('error' not in q['h3'] for q in h3d['candidates'])))
        print('(d) reduced searches in a one-value frame: K0 exact %d fits %d; H3 candidates %s, errors %s [%.0f s] -> %s'
              % (k0d['n_exact'], k0d['n_fits'], None if h3d is None else len(h3d['candidates']),
                 None if h3d is None else sum(1 for q in h3d['candidates'] if 'error' in q['h3']), time.time() - t0,
                 'PASS' if okD else 'FAIL'))
    finally:
        L.restore()
    out.update(stored=dict(src=c['src'], M=c['h3']['M'], BR_adm=row0['BR_adm'], p=row0['p'], z_p=row0['z_p']),
               a=dict(fit=ek['fit'], F=ek['F'], dM=dM, BR_adm=ra['BR_adm'], dBR=dBR, ok=okA),
               b=dict(state_identical=same, diffs=diffs, BR_adm=rb['BR_adm'] if rb else None, ok=okB),
               c=dict(ok=okC, fit=ekc['fit'], BR_adm=rc['BR_adm'] if rc else None),
               d=dict(ok=okD, k0_exact=k0d['n_exact'], k0_fits=k0d['n_fits'],
                      h3_candidates=None if h3d is None else len(h3d['candidates'])),
               restored=L.is_restored(), all_ok=bool(okA and okB and okC and okD and L.is_restored()))
    print('restored %s ; NEUTRINO-SIDE CONTROLS: %s' % (L.is_restored(), 'ALL PASS' if out['all_ok'] else 'FAIL'))
    CM.dump(CM.OUT / ('control_nu_run%d.json' % run), out)


# ====================================================================================================== S1
def frame_A():
    """point A's frame from this test's own reproduction of A (working/GLJN_FRAME_A.json, written from the engine
    control's output before the freeze and pinned in the witness)."""
    return json.loads(((pathlib.Path(DRY) if DRY else CM.WORK) / 'GLJN_FRAME_A.json').read_text(encoding='utf-8'))


def s1(ang, run):
    h = frozen()
    sys.stdout = L.Tee(OUTD / ('S1_%s_run%d_output.txt' % (ang, run)))
    print('GL-JN S1 %s run %d start %s ; prefix %s' % (ang, run, CM.utc(), h))
    print('environment: %s' % json.dumps(L.environment(), default=str))
    fa = frame_A()
    set_c_scale(read_c_scale())
    frame = set_frame_point(fa['MWR'], fa['v'], fa['md'], fa['Lb'])
    print('frame: %s' % json.dumps(CM.clean(frame)))
    out = dict(ang=ang, frame=frame, frame_engine=fa, frozen_prefix_sha256=h, failed=False)
    try:
        card = card_of(ang)
        dry_cls = [q for q in card.classes if q[0] == 8] if DRY else None
        k0 = GS.k0_search(card, JOB_IDX[ang], SEEDS_K0, sizes=DRY_K0 if DRY else None, classes=dry_cls,
                          log=lambda s: print(s, flush=True), tag='K0 %s' % ang)
        fits = [e for e in k0['exact'] if e.get('fit')]
        print('K0 %s: exact %d, fits %d, F_exact max %.4f, diagnostics %s (%.0f s)'
              % (ang, k0['n_exact'], k0['n_fits'], k0['F_exact_max'], k0['diagnostics'], k0['seconds']), flush=True)
        out['k0'] = k0
        if fits:
            h3 = GS.h3_search(card, JOB_IDX[ang], fits, SEEDS_H3, tabs(), sizes=DRY_H3 if DRY else None,
                              classes=dry_cls, log=lambda s: print(s, flush=True), tag='H3 %s' % ang,
                              z_list=(10.0, 15.0, 20.0) if DRY else None)
            out['h3'] = h3
            print('H3 %s: candidates %d, admitted %d (%.0f s)'
                  % (ang, len(h3['candidates']), sum(1 for c in h3['candidates'] if c['h3'].get('n_admitted', 0) > 0),
                     h3['seconds']), flush=True)
    except Exception:
        out.update(failed=True, error=traceback.format_exc())
        print(out['error'], flush=True)
    finally:
        L.restore()
    CM.dump(OUTD / ('S1_%s_run%d.json' % (ang, run)), L.jsonable(out))
    print('S1 %s done %s ; restored %s' % (ang, CM.utc(), L.is_restored()))


def read_c_scale():
    """the frozen type-II scale factor (protocol s.3.3), stored beside the witness as one number."""
    if DRY:
        return 1.0
    return float((CM.WORK / 'GLJN_C_SCALE.txt').read_text(encoding='utf-8').split()[0])


def same_point(M1, M2, tol=0.01):
    return all(abs(a / b - 1) <= tol for a, b in zip(M1, M2))


def select(run, s1run):
    """the admitted fits of S1 and the candidates (frozen rule, protocol s.3.4)."""
    h = frozen()
    sys.stdout = L.Tee(OUTD / ('S1_select_run%d_output.txt' % run))
    fa = frame_A(); v = fa['v']
    pool = []; nfit = {}; ncand = {}
    for ang in ('BF', 'FREE'):
        o = json.loads((OUTD / ('S1_%s_run%d.json' % (ang, s1run))).read_text(encoding='utf-8'))
        nfit[ang] = o.get('k0', {}).get('n_fits', 0)
        cs = o.get('h3', {}).get('candidates', [])
        ncand[ang] = len(cs)
        for i, c in enumerate(cs):
            hh = c['h3']
            if not hh.get('prepared'):
                continue
            br = best_row(hh['rows'])
            if br is None:
                continue
            k0 = c['k0']
            pool.append(dict(ang=ang, idx=i, src=c['src'], u=c['u'], cls=c['cls'], M=hh['M'], f=f_of(hh['M'], v),
                             vt=k0['vt'], BR=br['BR_adm'], p=br['p'], T_RH=br['T_RH'], z_p=br['z_p'],
                             m_phi=br['m_phi'], K_p=br['K_p'], lam_eff=br['lam_eff'],
                             Lambda5_over_mphi=br['Lambda5_over_mphi'], n_adm_rows=hh['n_admitted'],
                             ml=k0['ml'], Sigma=k0['Sigma'], mbb=k0['mbb'], delta=k0['delta'], s23=k0['s23'],
                             f_need_glnt=k0['f_need'], pf=k0['pf'].get('verdict'), F=k0['F']))
    # distinct physical points: all three masses within 1 %; the smaller BR is kept
    pool.sort(key=lambda q: q['BR'])
    distinct = []
    for q in pool:
        if not any(same_point(q['M'], d['M']) for d in distinct):
            distinct.append(q)
    cands = []

    def add(q, why):
        if q is None:
            return
        for c in cands:
            if same_point(q['M'], c['M']):
                c['why'].append(why); return
        if len(cands) < 4:
            cands.append(dict(q, why=[why]))
    if distinct:
        add(distinct[0], 'smallest BR')
        add(max(distinct, key=lambda q: q['f'][2]), 'largest f_3')
        med = float(np.median([q['f'][2] for q in distinct]))
        add(min(distinct, key=lambda q: abs(q['f'][2] - med)), 'nearest the median f_3 (%.6f)' % med)
        other = 'FREE' if distinct[0]['ang'] == 'BF' else 'BF'
        oth = [q for q in distinct if q['ang'] == other]
        add(oth[0] if oth else None, 'smallest BR in the other angle setting (%s)' % other)
    for i, c in enumerate(cands):
        c['id'] = i + 1
    # read-out (ESTIMATE, not part of the rule): the Majorana matrix in the basis where m_D is diagonal
    set_c_scale(read_c_scale())
    set_frame_point(fa['MWR'], fa['v'], fa['md'], fa['Lb'])
    try:
        for c in cands:
            card = card_of(c['ang']); cls = {q[0]: q for q in card.classes}[c['cls']]
            pt = card.point(np.atleast_2d(np.asarray(c['u'], float)), cls)
            Gm, ok, vtu, cm = B.reconstruct_mp(pt['mh'][0], pt['V'][0], card.D, ('fixed', c['vt']), B.IN['w'], cls[2])
            Mx, mDp, Gd = B.heavy_basis_mp(Gm, pt['V'][0], card.D, B.IN['w'])
            Xd = np.einsum('ij,jk,lk->il', np.conj(pt['V'][0]), Gd, np.conj(pt['V'][0]))
            c['M_recheck'] = [float(x) for x in Mx]
            c['f_matrix_dirac_basis_abs'] = (math.sqrt(2.0) * np.abs(Xd)).tolist()
    finally:
        L.restore()
    print('S1: K0 fits %s; H3 candidates %s; admitted fits %d (distinct points %d)' % (nfit, ncand, len(pool),
                                                                                      len(distinct)))
    for q in distinct:
        print('  %-4s M (%.3e, %.3e, %.3e) f (%.2e, %.5f, %.5f) BR %.4e p %d z_p %g T_RH %.3e m_phi %.3e vt %.2e '
              'm_1 %.2e eV' % (q['ang'], *q['M'], *q['f'], q['BR'], q['p'], q['z_p'], q['T_RH'], q['m_phi'], q['vt'],
                               q['ml']))
    print('candidates:')
    for c in cands:
        print('  C%d [%s] %s: M (%.4e, %.4e, %.4e) GeV, f (%.3e, %.6f, %.6f), BR %.4e, T_RH %.3e, m_phi %.3e'
              % (c['id'], '; '.join(c['why']), c['ang'], *c['M'], *c['f'], c['BR'], c['T_RH'], c['m_phi']))
        print('      |f| in the basis where m_D is diagonal: %s' % np.round(np.array(c['f_matrix_dirac_basis_abs']), 6)
              .tolist())
    CM.dump(OUTD / ('S1_candidates_run%d.json' % run),
            dict(frozen_prefix_sha256=h, frame_engine=fa, n_k0_fits=nfit, n_h3_candidates=ncand, admitted=pool,
                 distinct=distinct, candidates=cands, c_scale=read_c_scale()))


# ====================================================================================================== S3
def eval_fit(card, cls, pt, vt):
    """the fit (light inputs of chart point pt, branch class cls) at a fixed vt in the CURRENT frame: K0 record (as
    glnt_lib.k0_exact, with spec ('fixed', vt)) and exact H3."""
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
    # G in the basis where m_D is diagonal (bau_sign_common.tb_of's X): how far the heavy states are from the Dirac
    # families (the engine has a family-diagonal Majorana coupling with the Dirac couplings on family 3). ESTIMATE.
    Xd = np.einsum('ij,jk,lk->il', np.conj(pt['V'][0]), Gd, np.conj(pt['V'][0]))
    rec.update(M=[float(x) for x in M], Delta=Delta, pf=pf, window=(wlo, whi), fit=fit, fails_by_size_only=only_size,
               cap=B.IN['cap'], M3_le_cap=bool(M[2] <= B.IN['cap']),
               f_matrix_dirac_basis_abs=(math.sqrt(2.0) * np.abs(Xd)).tolist(),
               f33_dirac_basis=float(math.sqrt(2.0) * abs(Xd[2, 2])))
    P = E.prepare(pt['mh'][0], pt['V'][0], card.D, spec, cls[2])
    if P.get('exists') and P.get('accepted'):
        rows = E.h3_point(P)
        br = best_row(rows)
        rec.update(h3_rows=len(rows), n_admitted=sum(1 for r in rows if r.get('admitted')), best=br)
    else:
        rec.update(h3_rows=0, n_admitted=0, best=None)
    rec['admitted'] = bool(fit and rec['n_admitted'] > 0)
    return rec


def s3(cand, tag, run):
    h = frozen()
    sys.stdout = L.Tee(OUTD / ('S3_c%d_%s_run%d_output.txt' % (cand, tag, run)))
    print('GL-JN S3 candidate %d %s run %d %s ; prefix %s' % (cand, tag, run, CM.utc(), h))
    cs = json.loads(sorted(OUTD.glob('S1_candidates_run*.json'))[-1].read_text(encoding='utf-8'))
    c = [q for q in cs['candidates'] if q['id'] == cand][0]
    eng = json.loads((OUTD / ('S2_c%d_%s.json' % (cand, tag))).read_text(encoding='utf-8'))
    rec = eng['final']
    out = dict(cand=cand, tag=tag, frozen_prefix_sha256=h, fit_S1=dict(M=c['M'], f=c['f'], vt=c['vt'], BR=c['BR']))
    if not (rec.get('adm') and rec.get('gw_ok') and rec['L_levels']['six_M_over_MWR']):
        out.update(frame=None, N5=None, N6=None, note='no GW point or no positive six-fold Delta_L level: no frame')
        print(out['note'])
        CM.dump(OUTD / ('S3_c%d_%s.json' % (cand, tag)), out)
        return
    fe = frame_from_engine(rec)
    set_c_scale(read_c_scale())
    frame = set_frame_point(fe['MWR'], fe['v'], fe['md'], fe['Lb'])
    print('frame: %s' % json.dumps(CM.clean(frame)))
    try:
        card = card_of(c['ang']); cmap = {q[0]: q for q in card.classes}; cls = cmap[c['cls']]
        pt = card.point(np.atleast_2d(np.asarray(c['u'], float)), cls)
        r1 = eval_fit(card, cls, pt, c['vt'])
        used = r1; moved = None
        if r1.get('fails_by_size_only'):
            wlo, whi = r1['window']
            vt2 = math.sqrt(wlo * whi) if wlo > 0 else whi / 3.0
            moved = eval_fit(card, cls, pt, vt2)
            used = moved
    finally:
        L.restore()
    f_used = rec['majorana']['f_mu_e']; M_eng = rec['majorana']['M']
    res = dict(frame=frame, frame_engine=fe, fixed_vt=r1, moved_vt=moved, f_used=f_used, M_engine=M_eng)
    if used.get('M'):
        f_need = f_of(used['M'], fe['v'])
        ok6 = [CM.n6_ok(a, b) for a, b in zip(f_used, f_need)]
        res.update(M_fit=used['M'], f_need=f_need, dev=[a - b for a, b in zip(f_used, f_need)],
                   rel=[(a / b - 1) if b > 0 else None for a, b in zip(f_used, f_need)], N6_each=ok6, N6=bool(all(ok6)),
                   N5=bool(used['admitted']), best=used.get('best'), vt_used=used['vt'])
    else:
        res.update(N5=False, N6=False, note='the fit does not exist in this frame')
    out.update(res)
    print('fixed vt: fit %s admitted %s%s' % (r1.get('fit'), r1.get('admitted'),
                                              '' if moved is None else ' ; vt moved to %.3e: fit %s admitted %s'
                                              % (moved['vt'], moved.get('fit'), moved.get('admitted'))))
    if used.get('M'):
        b = used.get('best') or {}
        print('M_fit %s ; f_need %s ; f used (engine, mu_e) %s ; relative %s ; N6 each %s -> N6 %s ; N5 %s ; BR %s '
              'T_RH %s m_phi %s' % (res['M_fit'], res['f_need'], f_used, res['rel'], res['N6_each'], res['N6'],
                                    res['N5'], b.get('BR_adm'), b.get('T_RH'), b.get('m_phi')))
    CM.dump(OUTD / ('S3_c%d_%s.json' % (cand, tag)), L.jsonable(out))


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'control':
        control(int(sys.argv[2]))
    elif cmd == 's1':
        s1(sys.argv[2], int(sys.argv[3]))
    elif cmd == 'select':
        select(int(sys.argv[2]), int(sys.argv[3]))
    elif cmd == 's3':
        s3(int(sys.argv[2]), sys.argv[3], int(sys.argv[4]))
    else:
        raise SystemExit('unknown command')
