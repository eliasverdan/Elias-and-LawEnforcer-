"""Check PP library (11 Nov 2026): the benchmark with the parity partners of its four PQ-charged couplings added.

The ONLY change to the physics is the boundary vector: b_hat -> b_hat' = b_hat + partners (complete()). Every engine
function is called unchanged with b_hat' as its argument:
  GL-HE  glhe_lib (HE): c0_L1, evaluate, light_fit, fixed_point / solve_amp (through GL-JN's solve);
  GL-JN  gljn_eng (EN): point_A, set_majorana, restore_setting, solve, record (through record2);
  GL-JN2 gljn2_eng (E2): record2, hess_check, summary. Its jobs (s2, order_job, margin_job, controls) are NOT called:
         they assert GL-JN2's freeze and write into GL-JN2's folder.
All of them are imported read-only (no bytecode); sha256 in SOURCES_SHA256.txt. Outputs: working/out/, never
overwritten (gljn2_common.dump aborts if the file exists).

Jobs (run inside pp_server.py by a stub that reloads this module):
  c0_job     C0: the stored records reproduced with the unmodified boundary (point A; K1 at iteration 1)
  c1_job     C1: the parity images of I_84, I_85, I_86, I_93 with the engine's own basis and parity map; the
             completed boundary; the Yukawa and gauge sides; the engine's running
  s1_job     S1: the completed boundary with the stored (a, y, s)
  s2_job     S2: the amplitude and (y, s) re-solved (GL-HE's solve through gljn_eng.solve), then the record
  order_job  S2: ORDER at the re-solved point: GL-S's 44 starts (own seed), kicked starts at D5 and at its mirror
             image, mirror images of the displaced starts, and mixed starts with both triplets and a doublet
  rg_job     the GL-JN2 referee's independent read-outs (rg2_lib) at the re-solved point"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
import gljn2_common as C2                 # helpers only: utc, clean, dump, load, in_window
import gljn2_eng as E2                    # record2, hess_check, summary

EN = E2.EN; HE = E2.HE; gr = E2.gr; G = E2.G
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
NOTES = HERE.parents[1]
J1OUT = NOTES / 'gl_joint_nt_2026-11-10' / 'gljn' / 'out'
J2OUT = NOTES / 'gl_joint_nt2_2026-11-11' / 'gljn2' / 'out'
TBW = NOTES / 'theta_bar_scoping_2026-11-11' / 'working'
NN = HE.NN
SRC = (84, 85, 86, 93)
PART = (125, 127, 128, 136)
C1_SEED = 1184125                         # this check's seeds (none used by an earlier test)
ORDER_NRAND = 24
ORDER_SEED = 20261184
KICK_SEED = 8486931
MIX_SEED = 1251271
TOL_GEV = 1e-5
TOL_REL = 1e-7


def complete(bhat):
    """b_hat' : the parity partners with the tied coefficients (brief s.1; verified in c1_job):
    b125 = 0.5 b84, b127 = b85 + b86, b128 = -b85, b136 = b93. b_hat has length 108 (basis indices 83..190)."""
    b = np.array(bhat, float).copy()
    i = lambda k: k - NN
    nz = sorted(int(k) + NN for k in np.where(b != 0)[0])
    assert nz == list(SRC), 'unexpected non-zero entries: %s' % nz
    b[i(125)] = 0.5 * b[i(84)]
    b[i(127)] = b[i(85)] + b[i(86)]
    b[i(128)] = -b[i(85)]
    b[i(136)] = b[i(93)]
    return b


def nonzero(b):
    return {str(int(k) + NN): float(b[k]) for k in np.where(np.asarray(b) != 0)[0]}


# ------------------------------------------------------------------------------------------------- the two points
def point(R, name):
    """the stored point: dict(p, bhat, a, y, s, sig, f_in (None = A's own setting 0.4 x (1, 1, 1)), stored)."""
    A = EN.point_A(R)
    if name == 'A':
        st = C2.load(J1OUT / 'control_engine_run1.json')['C_E1']['rec']
        return dict(name='A', p=dict(A['p']), bhat=np.array(A['bhat'], float), a=float(A['a']), y=float(A['y']),
                    s=float(A['s']), sig=A['sig'], f_in=None, stored=st)
    d = C2.load(J2OUT / 'S2_c1_it1.json'); fb = d['final_boundary']
    return dict(name='K1', p=dict(fb['p']), bhat=np.array(fb['bhat'], float), a=float(fb['a']), y=float(fb['y']),
                s=float(fb['s']), sig=A['sig'], f_in=[float(x) for x in d['f_in']], stored=d['final'],
                stored_solve=d['solve'], base0=C2.load(J2OUT / 'S2_c1_it0.json')['final_boundary'])


def setting(pt):
    EN.restore_setting()
    if pt['f_in'] is not None:
        EN.set_majorana(pt['f_in'])
    return HE.ST


def brief(rec, a=None):
    """the numbers of one record that the report's tables use."""
    if not rec.get('adm'):
        return dict(adm=False)
    b = rec['base']; gw = b['GW']; mt = b['match']; d = rec.get('dk1') or {}; h = rec.get('hess') or {}
    iv = rec.get('iv_full') or {}; lv = rec.get('L_levels') or {}; t2 = (rec.get('typeII') or {}).get('at_mR') or {}
    stb = d.get('stability') or {}; yk = rec['yuk']; mj = rec.get('majorana') or {}
    if not h and rec.get('order'):                  # GL-JN's record: the spherical Hessian's lowest non-zero eigenvalue
        h = dict(lowest_nonzero=rec['order'].get('sph_hess_min'))
    return dict(adm=True, a=a, y=rec['y'], s=rec['s'], tb=yk['tb'], RG=yk['RG'], fit_res=abs(yk['dy']) + abs(yk['ds']),
                S3=rec['N3_selfcons'], Enorm=yk['Enorm'], lam_h=yk['lam_h'], k=rec['MWR_over_mR'], conv=rec['conv'],
                mu_e=gw['mu_e'], v=gw['v'], MWR=gw['MWR'], B=gw['B'], A=gw['A'], K=mt.get('K'), Lam_h=mt.get('Lam_h'),
                lam_mR=mt.get('lam_mR'), Mh=rec.get('Mh'), dK1=d.get('dK1'), lam_dK1=d.get('lam_dK1'),
                Mh_dK1=rec.get('Mh_dK1'), long_lived=d.get('long_lived'), margin_min=stb.get('margin_min'),
                lam_min=stb.get('lam_min'), iv_CW=iv.get('CW'), iv_tree=iv.get('tree'), L_levels=lv.get('M_over_MWR'),
                six=lv.get('six'), six_M_over_MWR=lv.get('six_M_over_MWR'),
                t2_c_eng=(t2.get('c_eng') or [None])[0], t2_ratio=t2.get('ratio'), t2_share_six=t2.get('share_six'),
                t2_lamL=t2.get('lamL_six'), hess_nzero=h.get('nzero'), hess_rankT=h.get('rankT'),
                hess_lowest=h.get('lowest_nonzero'), hess_nneg=h.get('n_neg'), hess_ok=h.get('ok'),
                Lh_min=b.get('Lh_min'), f_mu_e=mj.get('f_mu_e'), M_i=mj.get('M'), N1=rec.get('N1'),
                N2_hess=rec.get('N2_hess'), N3=rec.get('N3'), N3_window=rec.get('N3_window'),
                N3_longlived=rec.get('N3_longlived'), N4=rec.get('N4'))


def _g(sh, key, kind, fmt):
    e = sh.get(key)
    return 'n/a' if (e is None or e.get(kind) is None) else format(e[kind], fmt)


SHIFT_KEYS = ('a', 'y', 's', 'tb', 'k', 'v', 'MWR', 'B', 'K', 'Lam_h', 'lam_mR', 'Mh', 'dK1', 'lam_dK1', 'Mh_dK1',
              'margin_min', 'iv_CW', 'six', 'six_M_over_MWR', 't2_c_eng', 'hess_lowest', 'Lh_min')


def shifts(new, old):
    out = {}
    for k in SHIFT_KEYS:
        x, y = new.get(k), old.get(k)
        if x is None or y is None:
            out[k] = None
        else:
            out[k] = dict(old=y, new=x, abs=x - y, rel=(x / y - 1) if y != 0 else None)
    return out


def show(log, tag, br):
    log(f"{tag}: a {br.get('a')} y {br['y']:.10f} s {br['s']:.10f} tb {br['tb']:.6f} | {br['conv']} k {br['k']:.10f} v "
        f"{br['v']:.8e} M_WR {br['MWR']:.8e} B {br['B']:.8e} | RG {br['RG']:+.3e} fit {br['fit_res']:.1e} S3 "
        f"{br['S3']} | M_h {br['Mh']} with dK1 {br['Mh_dK1']} long-lived {br['long_lived']} margin {br['margin_min']} | "
        f"(iv) {br['iv_CW']} | Delta_L {br['L_levels']} | type II c {br['t2_c_eng']} ({br['t2_ratio']} of the log) | "
        f"Hessian zero modes {br['hess_nzero']} (rank {br['hess_rankT']} + 1) lowest non-zero {br['hess_lowest']} "
        f"negative {br['hess_nneg']} | Lam_h min {br['Lh_min']} | N1 {br['N1']} N2_hess {br['N2_hess']} N3 {br['N3']} "
        f"N4 {br['N4']}")


# ------------------------------------------------------------------------------------------------- parity tools
def parity_data(R, CTX, npts=60):
    """unit-sphere field points, their parity images (the engine's own Content.parity), and the 191 basis invariants at
    both (the engine's own Basis.val). Cached per worker in CTX. Pm (I_k o P = sum_j Pm[k, j] I_j) is added by c1_job
    or read from its output."""
    if 'par' not in CTX:
        S = R.S; C = S.C; B = S.M.B
        rng = np.random.default_rng(C1_SEED + 7)
        pts = rng.normal(size=(npts, C.n)); pts /= np.linalg.norm(pts, axis=1, keepdims=True)
        ppts = np.array([C.parity(p) for p in pts])
        CTX['par'] = dict(pts=pts, ppts=ppts, V0=np.array([B.val(p) for p in pts]),
                          VP=np.array([B.val(p) for p in ppts]))
    if 'Pm' not in CTX['par']:
        f = sorted(OUT.glob('C1_Pm_run*.npz'))
        if f:
            CTX['par']['Pm'] = np.load(f[-1])['Pm']
    return CTX['par']


def par_res(R, CTX, c):
    """how far the quartic c.I is from parity invariance: max |V(P phi) - V(phi)| over the unit-sphere points (with
    max |V| there), and max |c Pm - c| on the coefficients if Pm is known."""
    pd = parity_data(R, CTX); c = np.asarray(c, float)
    v0 = pd['V0'] @ c; vp = pd['VP'] @ c
    out = dict(dV_max=float(np.abs(vp - v0).max()), V_max=float(np.abs(v0).max()), n_pts=int(len(v0)))
    if 'Pm' in pd:
        d = c @ pd['Pm'] - c
        k = int(np.argmax(np.abs(d)))
        out.update(dc_max=float(np.abs(d).max()), dc_at=k, c_max=float(np.abs(c).max()))
    return out


def run_parity(R, CTX, r, log=None, tag=''):
    """parity of the quartic after the engine's own running: at m_R and at the GW scale; and g_L - g_R on the run."""
    st = HE.ST
    out = dict(at_mR=par_res(R, CTX, r['c_m']))
    if 'gw' in r:
        out['at_mu_e'] = par_res(R, CTX, r['gw']['c_e'])
    ts = np.linspace(math.log(st.mend), math.log(HE.LB), 9)
    gs = [R.hs.unpack(r['su'].sol(t))[0] for t in ts]
    out['gL_minus_gR_max'] = float(max(abs(g['L'] - g['R']) for g in gs))
    out['g_mR'] = {k: float(v) for k, v in gs[0].items()}; out['g_Lb'] = {k: float(v) for k, v in gs[-1].items()}
    if log:
        log(f"   parity {tag}: at m_R max |V(P phi) - V(phi)| {out['at_mR']['dV_max']:.3e} (max |V| "
            f"{out['at_mR']['V_max']:.3e}; |c Pm - c| {out['at_mR'].get('dc_max')}); at mu_e "
            f"{out.get('at_mu_e', {}).get('dV_max')} ({out.get('at_mu_e', {}).get('dc_max')}); max |g_L - g_R| "
            f"{out['gL_minus_gR_max']:.2e}")
    return out


def hess_at(R, ce, n):
    """the spherical Hessian of the quartic at the unit vector n (gradient and Hessian from the basis), with the zero
    modes counted against rank(T n) + 1; as gljn2_eng.hess_check, at any point (used at the mirror image of D5)."""
    S = R.S; C = S.C; ce = np.asarray(ce)
    Vpp = np.tensordot(ce, np.array(S.M.B.hess(n)), axes=1); g = ce @ np.array(S.M.B.grad(n))
    P = np.eye(C.n) - np.outer(n, n)
    Hs = P @ (0.5 * (Vpp + Vpp.T) - (g @ n) * np.eye(C.n)) @ P
    w, U = np.linalg.eigh(0.5 * (Hs + Hs.T))
    Tn = C.t @ n
    rankT = int(np.linalg.matrix_rank(Tn, tol=1e-9))
    zero = np.abs(w) < 1e-9
    nz = w[~zero]
    Ug, sv, _ = np.linalg.svd(np.concatenate([Tn.T, n[:, None]], axis=1), full_matrices=False)
    Ug = Ug[:, sv > 1e-9 * sv.max()]
    Z = U[:, zero]
    return dict(V=float(ce @ np.asarray(S.M.B.val(n))), grad_tan=float(np.linalg.norm(P @ g)), nzero=int(zero.sum()),
                rankT=rankT, n_neg=int((w < -1e-9).sum()), lowest_nonzero=float(nz.min()),
                zres=float(np.linalg.norm(Z - Ug @ (Ug.T @ Z))), low=[float(x) for x in nz[:12]])


# ------------------------------------------------------------------------------------------------- C0
def c0_job(R, CTX, log, run, name):
    """C0: the stored record reproduced with the unmodified boundary. A: the record at A's (a, y, s).
    K1: the amplitude solve from iteration 0's final boundary with iteration 1's Majorana couplings (as GL-JN2's
    chain did it), then the record. Tolerance 1e-5 GeV on the masses, 1e-7 relative on the rest."""
    pt = point(R, name); st = pt['stored']; t0 = time.time()
    setting(pt)
    out = dict(point=name, utc=C2.utc(), f_in=pt['f_in'], b_nonzero=nonzero(pt['a'] * pt['bhat']))
    try:
        if name == 'A':
            a, y, s = pt['a'], pt['y'], pt['s']
            c0 = HE.c0_L1(R, pt['p'], a * pt['bhat'])
            dev_c0 = float(np.abs(c0 - EN.point_A(R)['c0']).max())
            out['c0_minus_A_json_b'] = dev_c0
        else:
            b0 = pt['base0']
            log(f"C0 K1: the amplitude solve from iteration 0's boundary (a {b0['a']:.8f}) with f_in {pt['f_in']}")
            sol = EN.solve(R, dict(b0['p']), np.array(b0['bhat'], float), pt['sig'], float(b0['a']), float(b0['y']),
                           float(b0['s']))
            out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
            if 'fail' in sol:
                out['ok'] = False
                log(f'C0 K1: the solve FAILED: {out["solve"]}')
                C2.dump(OUT / f'C0_{name}_run{run}.json', out); return out
            a, y, s = sol['a'], sol['y'], sol['s']; c0 = sol['c0']
            log(f"   a {a:.10f} (stored {pt['stored_solve']['a']:.10f}) y {y:.10f} s {s:.10f} [{time.time() - t0:.0f} s]")
        rec = E2.record2(R, c0, pt['sig'], y, s, log=log)
        br = brief(rec, a); show(log, f'C0 {name}', br)
        sth = st.get('hess', {}).get('lowest_nonzero') if name == 'K1' else st['order']['sph_hess_min']
        dev = dict(k=br['k'] / st['MWR_over_mR'] - 1, Mh=br['Mh'] - st['Mh'], Mh_dK1=br['Mh_dK1'] - st['Mh_dK1'],
                   iv=br['iv_CW'] / st['iv_full']['CW'] - 1, hess=br['hess_lowest'] / sth - 1,
                   v=br['v'] / st['base']['GW']['v'] - 1, six=br['six'] / st['L_levels']['six'] - 1)
        if name == 'K1':
            ss = pt['stored_solve']
            dev.update(a=a / ss['a'] - 1, y=y / ss['y'] - 1, s=s / ss['s'] - 1)
        ok = bool(all(abs(dev[k]) < TOL_GEV for k in ('Mh', 'Mh_dK1'))
                  and all(abs(v) < TOL_REL for k, v in dev.items() if k not in ('Mh', 'Mh_dK1'))
                  and br['hess_nzero'] == 10 and br['hess_rankT'] == 9 and rec['N1'] and rec['N2_hess'] and rec['N3']
                  and rec['N4'])
        # the brief's rounded numbers
        if name == 'A':
            bq = dict(k=br['k'] - 1.1229661820, Mh=br['Mh'] - 126.212167, Mh_dK1=br['Mh_dK1'] - 125.103962,
                      iv=br['iv_CW'] - 0.0331331)
            okb = bool(abs(bq['k']) < 1.2e-7 and abs(bq['Mh']) < 1e-5 and abs(bq['Mh_dK1']) < 1e-5
                       and abs(bq['iv']) < 1e-7)
        else:
            bq = dict(k=br['k'] - 1.1444516, a=a - 0.971553, Mh=br['Mh'] - 126.367898, Mh_dK1=br['Mh_dK1'] - 124.922427,
                      iv=br['iv_CW'] - 0.03356, hess=br['hess_lowest'] - 0.0366752)
            okb = bool(abs(bq['k']) < 1.2e-7 and abs(bq['a']) < 1e-6 and abs(bq['Mh']) < 1e-5 and abs(bq['Mh_dK1']) < 1e-5
                       and abs(bq['iv']) < 1e-5 and abs(bq['hess']) < 1e-7)
        r = HE.evaluate(R, c0, y, s, want_gw=True)
        out.update(a=a, y=y, s=s, rec=rec, brief=br, dev_vs_stored=dev, dev_vs_brief=bq, ok_stored=ok, ok_brief=okb,
                   ok=bool(ok and okb), parity_of_the_stored_point=run_parity(R, CTX, r, log, 'stored boundary'),
                   parity_at_Lb=par_res(R, CTX, c0), sec=round(time.time() - t0, 1))
        log(f"C0 {name}: deviations from the stored record {dev}; from the brief's numbers {bq} -> "
            f"{'PASS' if out['ok'] else 'FAIL'} [{out['sec']} s]")
    finally:
        EN.restore_setting()
    C2.dump(OUT / f'C0_{name}_run{run}.json', out)
    return out


# ------------------------------------------------------------------------------------------------- C1
def c1_job(R, CTX, log, run):
    """C1: the parity images of the basis invariants with the engine's own basis evaluator (Basis.val) and the
    engine's own parity map (R.S.C.parity = W1's Content.parity), on this check's own random points."""
    S = R.S; C = S.C; B = S.M.B; K = S.K; t0 = time.time()
    out = dict(utc=C2.utc(), seed=C1_SEED)
    rng = np.random.default_rng(C1_SEED)
    NP = 440
    pts = rng.normal(size=(NP, C.n))
    ppts = np.array([C.parity(p) for p in pts])
    out['P2_coords'] = float(max(np.abs(C.parity(q) - p).max() for p, q in zip(pts[:20], ppts[:20])))
    out['norms'] = float(max(abs(np.linalg.norm(q) / np.linalg.norm(p) - 1) for p, q in zip(pts[:20], ppts[:20])))
    V0 = np.array([B.val(p) for p in pts]); VP = np.array([B.val(p) for p in ppts])     # (NP, K)
    log(f'C1: {NP} points, {K} invariants evaluated at the points and at their parity images [{time.time() - t0:.0f} s]; '
        f'P^2 = 1 on the coordinates to {out["P2_coords"]:.1e}')
    sc = np.abs(V0).max(axis=0)
    sv = np.linalg.svd(V0 / np.linalg.norm(V0, axis=0, keepdims=True), compute_uv=False)
    out['rank'] = int((sv > 1e-9 * sv[0]).sum())
    X, *_ = np.linalg.lstsq(V0, VP, rcond=None)              # V0 X = VP, X = Pm^T
    Pm = X.T
    out['closure_res'] = float(np.abs(V0 @ X - VP).max() / np.abs(VP).max())
    out['P2_basis'] = float(np.abs(Pm @ Pm - np.eye(K)).max())
    log(f"   rank {out['rank']}; P closes on the 191 (residual {out['closure_res']:.1e}); |Pm^2 - 1| {out['P2_basis']:.1e}")
    # the four relations, directly on the values (no fit)
    rel = {
        '84': ('I_84 o P = 0.5 I_125', VP[:, 84] - 0.5 * V0[:, 125], VP[:, 84]),
        '85': ('I_85 o P = I_127 - I_128', VP[:, 85] - (V0[:, 127] - V0[:, 128]), VP[:, 85]),
        '86': ('I_86 o P = I_127', VP[:, 86] - V0[:, 127], VP[:, 86]),
        '93': ('I_93 o P = I_136', VP[:, 93] - V0[:, 136], VP[:, 93]),
        '125': ('I_125 o P = 2 I_84', VP[:, 125] - 2 * V0[:, 84], VP[:, 125]),
        '127': ('I_127 o P = I_86', VP[:, 127] - V0[:, 86], VP[:, 127]),
        '128': ('I_128 o P = I_86 - I_85', VP[:, 128] - (V0[:, 86] - V0[:, 85]), VP[:, 128]),
        '136': ('I_136 o P = I_93', VP[:, 136] - V0[:, 93], VP[:, 136]),
    }
    out['relations'] = {}
    for k, (txt, d, ref) in rel.items():
        res = float(np.abs(d).max() / np.abs(ref).max())
        row = Pm[int(k)]; nzj = np.where(np.abs(row) > 1e-8)[0]
        out['relations'][k] = dict(text=txt, residual=res, row=[(int(j), float(row[j])) for j in nzj],
                                   slots=''.join(f + ('~' if cj else '') for f, cj in B.terms[int(k)][0]),
                                   part=B.terms[int(k)][3])
        log(f"   {txt}: residual {res:.1e}; fitted row of Pm {out['relations'][k]['row']}; "
            f"I_{k} = {out['relations'][k]['slots']} {out['relations'][k]['part']}")
    out['relations_ok'] = bool(all(v['residual'] < 1e-10 for v in out['relations'].values()))
    # against the scoping's matrix
    try:
        PmT = np.load(TBW / 's1_Pm_Cm.npz')['Pm']
        out['Pm_minus_scoping'] = float(np.abs(Pm - PmT).max())
        log(f"   max |Pm - the scoping's Pm| {out['Pm_minus_scoping']:.1e}")
    except Exception as e:
        out['Pm_minus_scoping'] = repr(e)
    np.savez(OUT / f'C1_Pm_run{run}.npz', Pm=Pm)
    if 'par' in CTX:
        CTX['par'].pop('Pm', None)
    pd = parity_data(R, CTX)
    # the boundaries
    out['boundary'] = {}
    for name in ('A', 'K1'):
        pt = point(R, name)
        b = pt['a'] * pt['bhat']; bp = pt['a'] * complete(pt['bhat'])
        c = HE.c0_L1(R, pt['p'], b); cp = HE.c0_L1(R, pt['p'], bp)
        cn = HE.c0_L1(R, pt['p'], None)
        ent = dict(b_nonzero=nonzero(b), b_completed_nonzero=nonzero(bp), n_changed=int(np.sum(c != cp)),
                   changed_at=[int(k) for k in np.where(c != cp)[0]], neutral=par_res(R, CTX, cn),
                   stored=par_res(R, CTX, c), completed=par_res(R, CTX, cp))
        # many more random points for the completed boundary (the brief's 1e-12)
        v0 = V0 @ cp; vp = VP @ cp
        nrm4 = np.linalg.norm(pts, axis=1) ** 4
        ent['completed_440pts_unit_sphere'] = float(np.abs((vp - v0) / nrm4).max())
        ent['completed_440pts_V_max_unit_sphere'] = float(np.abs(v0 / nrm4).max())
        v0 = V0 @ c; vp = VP @ c
        ent['stored_440pts_unit_sphere'] = float(np.abs((vp - v0) / nrm4).max())
        ent['ok'] = bool(ent['completed']['dV_max'] < 1e-12 and ent['completed_440pts_unit_sphere'] < 1e-12
                         and ent['completed']['dc_max'] < 1e-12 and ent['changed_at'] == list(PART))
        out['boundary'][name] = ent
        log(f"   {name}: b {ent['b_nonzero']} -> b' {ent['b_completed_nonzero']}; entries changed {ent['changed_at']}")
        log(f"      max |V(P phi) - V(phi)| on the unit sphere: neutral part {ent['neutral']['dV_max']:.2e}, stored "
            f"boundary {ent['stored']['dV_max']:.3e} ({ent['stored_440pts_unit_sphere']:.3e} on the 440 points), "
            f"completed {ent['completed']['dV_max']:.2e} ({ent['completed_440pts_unit_sphere']:.2e}; max |V| "
            f"{ent['completed_440pts_V_max_unit_sphere']:.3e}); |c Pm - c|: stored {ent['stored']['dc_max']:.3e}, "
            f"completed {ent['completed']['dc_max']:.2e} -> {'PASS' if ent['ok'] else 'FAIL'}")
    # the Yukawa side: M(P phi) = X conj(M(phi)) X with X the exchange psi_L <-> psi^c, structure by structure
    Xs = np.zeros((16, 16)); Xs[:8, 8:] = np.eye(8); Xs[8:, :8] = np.eye(8)
    yk = {}
    for nm, fn in S.M.ys.items():
        w = 0.0; sc_ = 0.0
        for p, q in zip(pd['pts'][:12], pd['ppts'][:12]):
            M0 = fn(p); M1 = fn(q)
            w = max(w, float(np.abs(M1 - Xs @ M0.conj() @ Xs).max())); sc_ = max(sc_, float(np.abs(M0).max()))
        yk[nm] = w / sc_
    out['yukawa_covariance'] = yk
    # the spectra of the full fermion matrix with the engine's couplings (one f for both triplets), and of the vectors
    pt = point(R, 'K1'); setting(pt)
    try:
        c0p = HE.c0_L1(R, pt['p'], pt['a'] * complete(pt['bhat']))
        r = HE.evaluate(R, c0p, pt['y'], pt['s'], want_gw=True)
        g, fam = r['gw']['g'], r['gw']['fam']
        dF = 0.0; dV = 0.0; dVbad = 0.0
        for p, q in zip(pd['pts'][:12], pd['ppts'][:12]):
            for cp_ in fam:
                s0 = np.linalg.svd(sum(cp_[k] * S.M.ys[k](p) for k in S.names), compute_uv=False)
                s1 = np.linalg.svd(sum(cp_[k] * S.M.ys[k](q) for k in S.names), compute_uv=False)
                dF = max(dF, float(np.abs(s0 - s1).max()))
            gg = {0: g['4'], 1: g['L'], 2: g['R']}
            m0 = np.linalg.eigvalsh(C.mass2(p, gg)); m1 = np.linalg.eigvalsh(C.mass2(q, gg))
            dV = max(dV, float(np.abs(m0 - m1).max()))
            gb = {0: g['4'], 1: g['L'], 2: 1.1 * g['R']}
            m0 = np.linalg.eigvalsh(C.mass2(p, gb)); m1 = np.linalg.eigvalsh(C.mass2(q, gb))
            dVbad = max(dVbad, float(np.abs(m0 - m1).max()))
        out['one_loop_spectra'] = dict(fermion_sv_diff=dF, vector_m2_diff=dV, vector_m2_diff_if_gR_were_10pc_off=dVbad,
                                       g_mu_e={k: float(v) for k, v in g.items()},
                                       gauge_b={k: float(v) for k, v in S.b.items()})
        log(f"   Yukawa side: |M(P phi) - X conj(M(phi)) X| / |M| per structure {yk}; fermion singular values at phi "
            f"and P phi differ by {dF:.1e}, vector masses by {dV:.1e} (with g_R 10 % off they would differ by "
            f"{dVbad:.1e}); one-loop gauge coefficients b {out['one_loop_spectra']['gauge_b']}")
        # the engine's running: the completed boundary run to m_R and to the GW scale
        out['running_completed_K1'] = run_parity(R, CTX, r, log, 'K1 completed boundary, stored (a, y, s)')
        c0s = HE.c0_L1(R, pt['p'], pt['a'] * pt['bhat'])
        rs = HE.evaluate(R, c0s, pt['y'], pt['s'], want_gw=True)
        out['running_stored_K1'] = run_parity(R, CTX, rs, log, 'K1 stored boundary')
        # the parity-odd part that the stored boundary carries at m_R, in the Delta_L block and in the doublet block
        dm = np.asarray(r['c_m']) - np.asarray(rs['c_m'])
        k = np.argsort(-np.abs(dm))[:12]
        out['c_m_completed_minus_stored'] = dict(max=float(np.abs(dm).max()),
                                                 top=[(int(i), float(dm[i]), float(rs['c_m'][i])) for i in k])
        log(f"   c(m_R) completed minus stored: max {np.abs(dm).max():.3e}; largest (index, shift, stored value) "
            f"{out['c_m_completed_minus_stored']['top'][:6]}")
    finally:
        EN.restore_setting()
    rp = out['running_completed_K1']
    out['running_respects_parity'] = bool(rp['at_mR']['dV_max'] < 1e-7 and rp['at_mu_e']['dV_max'] < 1e-7
                                          and rp['gL_minus_gR_max'] < 1e-12)
    out['ok'] = bool(out['relations_ok'] and all(v['ok'] for v in out['boundary'].values())
                     and max(yk.values()) < 1e-12)
    out['sec'] = round(time.time() - t0, 1)
    log(f"C1: relations {out['relations_ok']}; completed boundaries invariant "
        f"{[v['ok'] for v in out['boundary'].values()]}; the engine's running respects parity "
        f"{out['running_respects_parity']} -> {'PASS' if out['ok'] else 'FAIL'} [{out['sec']} s]")
    C2.dump(OUT / f'C1_run{run}.json', out)
    return out


# ------------------------------------------------------------------------------------------------- S1, S2
def s1_job(R, CTX, log, run, name):
    """S1 'as is': the completed boundary with the stored (a, y, s)."""
    pt = point(R, name); t0 = time.time()
    setting(pt)
    bp = complete(pt['bhat'])
    out = dict(point=name, utc=C2.utc(), f_in=pt['f_in'], b_completed=nonzero(pt['a'] * bp))
    try:
        c0 = HE.c0_L1(R, pt['p'], pt['a'] * bp)
        rec = E2.record2(R, c0, pt['sig'], pt['y'], pt['s'], log=log)
        br = brief(rec, pt['a'])
        out.update(rec=rec, brief=br, stored_brief=brief(pt['stored'], pt['a']))
        if rec.get('adm'):
            show(log, f'S1 {name}', br)
            out['shift'] = shifts(br, out['stored_brief'])
            r = HE.evaluate(R, c0, pt['y'], pt['s'], want_gw=True)
            out['parity'] = run_parity(R, CTX, r, log, 'completed boundary')
            sh = out['shift']
            log(f"S1 {name} minus stored: k {_g(sh, 'k', 'rel', '+.3e')} (rel) v {_g(sh, 'v', 'rel', '+.3e')} M_h {_g(sh, 'Mh', 'abs', '+.6f')} "
                f"with dK1 {_g(sh, 'Mh_dK1', 'abs', '+.6f')} GeV (iv) {_g(sh, 'iv_CW', 'abs', '+.3e')} six-fold Delta_L level "
                f"{_g(sh, 'six', 'rel', '+.3e')} M/M_WR {_g(sh, 'six_M_over_MWR', 'rel', '+.3e')} Hessian "
                f"{_g(sh, 'hess_lowest', 'abs', '+.3e')}; fit residual RG {br['RG']:+.3e} |dy|+|ds| {br['fit_res']:.2e}")
        else:
            log(f'S1 {name}: INADMISSIBLE')
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C2.dump(OUT / f'S1_{name}_run{run}.json', out)
    return out


def s2_job(R, CTX, log, run, name):
    """S2: the amplitude a of b' = a b_hat' and (y, s) re-solved with GL-HE's solve (gljn_eng.solve: RG = 0 on the
    fixed point of (y, s)), from the stored (a, y, s); then the record. The output has the keys of GL-JN2's
    S2_c<cand>_it<it>.json that its neutrino side reads (f_in, final, final_boundary)."""
    pt = point(R, name); t0 = time.time()
    setting(pt)
    bp = complete(pt['bhat'])
    out = dict(point=name, utc=C2.utc(), f_in=pt['f_in'], stored_brief=brief(pt['stored'], pt['a']))
    try:
        log(f"S2 {name}: the solve with b_hat' from a {pt['a']:.10f} y {pt['y']:.10f} s {pt['s']:.10f}")
        sol = EN.solve(R, pt['p'], bp, pt['sig'], pt['a'], pt['y'], pt['s'], log=log)
        out['solve'] = {k: v for k, v in sol.items() if k != 'c0'}
        if 'fail' in sol:
            log(f'S2 {name}: NO amplitude solution: {out["solve"]}')
            out['final'] = dict(adm=False)
            C2.dump(OUT / f'S2_{name}_run{run}.json', out); return out
        log(f"   a {sol['a']:.10f} (stored {pt['a']:.10f}, {sol['a'] / pt['a'] - 1:+.3e}) y {sol['y']:.10f} "
            f"({sol['y'] / pt['y'] - 1:+.3e}) s {sol['s']:.10f} ({sol['s'] / pt['s'] - 1:+.3e}) [{time.time() - t0:.0f} s]")
        rec = E2.record2(R, sol['c0'], pt['sig'], sol['y'], sol['s'], log=log)
        br = brief(rec, sol['a'])
        out.update(final=rec, brief=br,
                   final_boundary=dict(p=pt['p'], bhat=bp.tolist(), a=sol['a'], y=sol['y'], s=sol['s'],
                                       Lb=float(HE.LB), b_nonzero=nonzero(sol['a'] * bp)))
        if rec.get('adm'):
            show(log, f'S2 {name}', br)
            sh = shifts(br, out['stored_brief']); out['shift'] = sh
            r = HE.evaluate(R, sol['c0'], sol['y'], sol['s'], want_gw=True)
            out['parity'] = run_parity(R, CTX, r, log, 're-solved completed boundary')
            # the mirror image of D5 at the GW coefficients
            ce = r['gw']['c_e']; nL = R.S.sp['D5_L']
            out['hess_mirror'] = hess_at(R, ce, nL); out['hess_D5_own'] = hess_at(R, ce, R.S.nD5)
            hm = out['hess_mirror']
            log(f"   mirror image of D5 (Delta_L): V {hm['V']:+.3e} (D5 {out['hess_D5_own']['V']:+.3e}); zero modes "
                f"{hm['nzero']} (rank {hm['rankT']} + 1), negative {hm['n_neg']}, lowest non-zero "
                f"{hm['lowest_nonzero']:+.7f} (D5 {out['hess_D5_own']['lowest_nonzero']:+.7f})")
            # Delta_R's own levels at D5 next to Delta_L's, for the report
            C = R.S.C
            Vpp = np.tensordot(np.asarray(ce), R.S.H_D5, axes=1)
            out['levels'] = {}
            for nm in ('R', 'L'):
                sl = slice(C.off[nm], C.off[nm] + 2 * C.nc[nm])
                w = np.linalg.eigvalsh(0.5 * (Vpp[sl, sl] + Vpp[sl, sl].T))
                out['levels'][nm] = EN.clusters(w)
            log(f"S2 {name} minus stored: a {_g(sh, 'a', 'rel', '+.3e')} (rel) k {_g(sh, 'k', 'rel', '+.3e')} v {_g(sh, 'v', 'rel', '+.3e')} "
                f"M_h {_g(sh, 'Mh', 'abs', '+.6f')} with dK1 {_g(sh, 'Mh_dK1', 'abs', '+.6f')} GeV (iv) {_g(sh, 'iv_CW', 'abs', '+.3e')} "
                f"six-fold Delta_L level {_g(sh, 'six', 'rel', '+.3e')} M_Delta/M_WR {_g(sh, 'six_M_over_MWR', 'rel', '+.3e')} "
                f"Hessian {_g(sh, 'hess_lowest', 'abs', '+.3e')} type II c {_g(sh, 't2_c_eng', 'rel', '+.3e')}")
            out['flags'] = {k: rec.get(k) for k in ('N1', 'N2_hess', 'N3', 'N4')}
    finally:
        EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C2.dump(OUT / f'S2_{name}_run{run}.json', out)
    return out


# ------------------------------------------------------------------------------------------------- ORDER
def order_starts(R, r, sig):
    """the list of starts (name, group, vector, ftol), the same in every worker."""
    S = R.S; C = S.C; n = S.nD5; nL = S.sp['D5_L']
    starts = []
    sp = dict(S.sp); sg = gr.sigma_starts(S)
    for k, v in sp.items():
        starts.append((k, 'flat', v, 1e-14))
    for k, v in sg.items():
        starts.append((k, 'flat', v, 1e-14))
    rng = np.random.default_rng(ORDER_SEED)
    for j in range(ORDER_NRAND):
        starts.append((f'random{j}', 'flat', rng.normal(size=C.n), 1e-14))
    assert len(starts) == 44
    # kicked starts at D5 (as gljn_eng.order_check: relative size 1e-2, two per block) and at its mirror image
    rng = np.random.default_rng(KICK_SEED)
    blk = {'all': np.arange(C.n)}
    for nm in ('R', 'L', 'P', 'S'):
        blk[nm] = np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm])
    for base, tag, reps in ((n, 'kickD5', 2), (nL, 'kickD5L', 1)):
        for nm, idx in blk.items():
            for j in range(reps):
                k = np.zeros(C.n); k[idx] = rng.normal(size=len(idx)); k -= (k @ base) * base
                starts.append((f'{tag}_{nm}{j}', tag, base + 1e-2 * k / np.linalg.norm(k), 1e-15))
    # mirror images of the displaced starts
    for k in ('D5_R+Phi_up', 'D5_R+Phi_dn'):
        starts.append(('P(' + k + ')', 'mirror', C.parity(sp[k]), 1e-14))
    for k in ('D5_R+Sig15_up', 'D5_R+Sig_LQ1', 'D5_R+Sig_oct'):
        starts.append(('P(' + k + ')', 'mirror', C.parity(sg[k]), 1e-14))
    # mixed starts: both triplets and a doublet non-zero
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    rl = R.H.real_dir(lf['h'].astype(complex)); rl = rl / np.linalg.norm(rl)
    u = lambda x: x / np.linalg.norm(x)
    dbl = dict(Phi_up=u(sp['Phi_up']), Phi_dn=u(sp['Phi_dn']), Phi_diag=u(sp['Phi_diag']), Sig15_up=u(sg['Sig15_up']),
               light=rl)
    e = lambda i, a: np.eye(8)[2 * i + a]
    nL2 = u(C.assemble({'L': np.outer(e(0, 1), e(0, 1)).reshape(4, 2, 4, 2).astype(complex)}))
    for nm, d in dbl.items():
        starts.append((f'D5_R+D5_L+0.3 {nm}', 'mixed', (n + nL) / math.sqrt(2) + 0.3 * d, 1e-14))
    for nm in ('Phi_up', 'Phi_dn', 'light'):
        starts.append((f'D5_R+0.5 D5_L+0.5 {nm}', 'mixed', n + 0.5 * nL + 0.5 * dbl[nm], 1e-14))
        starts.append((f'D5_R+D5_L+1.0 {nm}', 'mixed', n + nL + dbl[nm], 1e-14))
    for nm in ('Phi_up', 'Phi_dn'):
        starts.append((f'D5_R+D5_L(colour 0, weak 1)+0.5 {nm}', 'mixed', n + nL2 + 0.5 * dbl[nm], 1e-14))
    rng = np.random.default_rng(MIX_SEED)
    D = list(R.H.DOUB)
    for j in range(6):
        x = np.zeros(C.n)
        for idx in (blk['R'], blk['L'], np.array(D)):
            k = rng.normal(size=len(idx)); x[idx] = k / np.linalg.norm(k)
        starts.append((f'random R + random L + random doublet {j}', 'mixed', x, 1e-14))
    return [(nm, grp, v / np.linalg.norm(v), ft) for nm, grp, v, ft in starts], dbl, nL2


def plane_scan(R, fv, dbl, nL2, log=None, ng=41):
    """V on the unit sphere of span(D5_R, D5_L or a second Delta_L orientation, one doublet direction): a grid in the
    two angles; the lowest value and where (all three non-zero only in the interior)."""
    S = R.S; n = S.nD5; res = []
    t0 = time.time()
    fv.val_grad(np.array([n] * 40))
    per = (time.time() - t0) / 40
    ng = 41 if 20 * 41 * 41 * per < 420 else (21 if 20 * 21 * 21 * per < 420 else 11)
    if log:
        log(f'   plane scan: {per * 1e3:.1f} ms per evaluation -> grid {ng} x {ng}')
    th = np.linspace(0, math.pi / 2, ng)
    for lname, nl in (('D5_L', S.sp['D5_L']), ('D5_L(colour 0, weak 1)', nL2)):
        for dname, d in dbl.items():
            for sgn in (1.0, -1.0):
                T, Ph = np.meshgrid(th, th, indexing='ij')
                a = np.cos(T) * np.cos(Ph); b = sgn * np.sin(T) * np.cos(Ph); cc = np.sin(Ph)
                X = a.ravel()[:, None] * n[None, :] + b.ravel()[:, None] * nl[None, :] + cc.ravel()[:, None] * d[None, :]
                X /= np.linalg.norm(X, axis=1, keepdims=True)
                v = np.concatenate([fv.val_grad(X[i:i + 200])[0] for i in range(0, len(X), 200)])
                inter = (np.abs(a.ravel()) > 1e-9) & (np.abs(b.ravel()) > 1e-9) & (np.abs(cc.ravel()) > 1e-9)
                k = int(np.argmin(v)); ki = int(np.argmin(np.where(inter, v, np.inf)))
                arc = v.reshape(ng, ng)[:, 0]
                ent = dict(L=lname, doublet=dname, sign_L=sgn, min=float(v[k]),
                           at=(float(a.ravel()[k]), float(b.ravel()[k]), float(cc.ravel()[k])),
                           min_interior=float(v[ki]),
                           at_interior=(float(a.ravel()[ki]), float(b.ravel()[ki]), float(cc.ravel()[ki])),
                           arc_R_to_L_max=float(arc.max()), arc_R_to_L_min=float(arc.min()),
                           n_negative=int((v < -1e-9).sum()))
                res.append(ent)
                if log:
                    log(f"   plane (D5_R, {sgn:+.0f} {lname}, {dname}): min {ent['min']:+.3e} at {ent['at']}; interior min "
                        f"{ent['min_interior']:+.3e} at {tuple(round(x, 3) for x in ent['at_interior'])}; on the arc "
                        f"D5_R -> Delta_L max {ent['arc_R_to_L_max']:+.4e}; points below -1e-9: {ent['n_negative']}")
    return res


def order_job(R, CTX, log, run, name, part, nparts, s2run=1, do_scan=None):
    """ORDER at the re-solved completed point of out/S2_<name>_run<s2run>.json: every start with index % nparts ==
    part. One line per start in out/ORDER_<name>_part<part>of<nparts>_run<run>.jsonl as it finishes; the summary in
    the .json of the same name. pp_merge.py puts the parts together."""
    d = C2.load(OUT / f'S2_{name}_run{s2run}.json'); fb = d['final_boundary']; fin = d['final']
    pt = point(R, name); setting(pt); t0 = time.time()
    stem = f'ORDER_{name}_part{part}of{nparts}_run{run}'
    assert not (OUT / (stem + '.jsonl')).exists() and not (OUT / (stem + '.json')).exists()
    S = R.S
    try:
        c0 = HE.c0_L1(R, fb['p'], fb['a'] * np.array(fb['bhat'], float))
        r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
        ce = np.asarray(r['gw']['c_e'])
        starts, dbl, nL2 = order_starts(R, r, pt['sig'])
        fv = gr.FastVS(S, ce)
        n = S.nD5; nL = S.sp['D5_L']
        vD5 = float(fv.val_grad(n[None, :])[0][0]); vD5L = float(fv.val_grad(nL[None, :])[0][0])
        hess = E2.hess_check(R, ce)
        log(f"ORDER {name} part {part} of {nparts}: {len(starts)} starts in all, "
            f"{len([1 for i in range(len(starts)) if i % nparts == part])} here; evaluator built [{time.time() - t0:.0f} s]; "
            f"V(D5) {vD5:+.3e} V(mirror) {vD5L:+.3e}; mu_e {r['gw']['mu_e']:.8e}; Hessian zero modes {hess['nzero']} "
            f"lowest non-zero {hess['lowest_nonzero']}")
        rows = []
        fh = open(OUT / (stem + '.jsonl'), 'w', encoding='utf-8', newline='\n', buffering=1)
        for i, (nm, grp, x0, ft) in enumerate(starts):
            if i % nparts != part:
                continue
            t1 = time.time()
            v, x = gr.sphere_min_lbfgs(fv, np.array([x0]), gtol=1e-10, ftol=ft)[0]
            info = gr.orbit_info_S(S, x)
            row = dict(i=i, name=nm, group=grp, value=float(v), isD5=bool(gr.is_D5_S(info)),
                       side=('R' if info['normR'] >= info['normL'] else 'L'), normR=info['normR'], normL=info['normL'],
                       normP=info['normP'], normS=info['normS'], rankR=info['rankR'], rankL=info['rankL'],
                       stab=info['stab'], v_start=float(fv.val_grad(x0[None, :])[0][0]), sec=round(time.time() - t1, 1))
            rows.append(row); fh.write(json.dumps(row) + '\n')
            log(f"  [{i:2d}] {grp:8s} {nm}: V {v:+.3e} D5 {row['isD5']} ({row['side']}) |R| {info['normR']:.4f} |L| "
                f"{info['normL']:.4f} |P| {info['normP']:.4f} |S| {info['normS']:.4f} stab {info['stab']} "
                f"[{row['sec']:.0f} s]")
        fh.close()
        out = dict(point=name, part=part, nparts=nparts, utc=C2.utc(), s2=f'S2_{name}_run{s2run}.json',
                   seeds=dict(order=ORDER_SEED, nrand=ORDER_NRAND, kick=KICK_SEED, mix=MIX_SEED), n_starts=len(starts),
                   names=[(i, s[0], s[1]) for i, s in enumerate(starts)], rows=rows, V_D5=vD5, V_D5L=vD5L, hess=hess,
                   Lh_min=fin['base'].get('Lh_min'), mu_e=r['gw']['mu_e'], ce_sha=float(np.sum(ce * np.arange(len(ce)))))
        if do_scan if do_scan is not None else (part == 0):
            try:
                out['plane_scan'] = plane_scan(R, fv, dbl, nL2, log=log)
            except Exception as e:                   # reported, never decisive
                out['plane_scan'] = dict(error=repr(e))
                log(f'   plane scan failed: {e!r}')
        out['sec'] = round(time.time() - t0, 1)
        C2.dump(OUT / (stem + '.json'), out)
        log(f"ORDER {name} part {part}: lowest {min(x['value'] for x in rows):+.3e}; not D5: "
            f"{[(x['name'], x['value']) for x in rows if not x['isD5']]} [{out['sec']} s]")
    finally:
        EN.restore_setting()
    return out


# ------------------------------------------------------------------------------------------------- referee read-outs
def rg_job(R, CTX, log, run, name, s2run=1, which='completed'):
    """the GL-JN2 referee's independent read-outs (rg2_lib: own GW point, own matching with projected and exact
    spectra, own (iv), own Hessian) at the re-solved completed point, or (which='stored') at the stored point."""
    import rg2_lib as RL2
    t0 = time.time()
    pt = point(R, name)
    if which == 'stored':
        fb = dict(p=pt['p'], bhat=pt['bhat'], a=pt['a'], y=pt['y'], s=pt['s'])
    else:
        fb = C2.load(OUT / f'S2_{name}_run{s2run}.json')['final_boundary']
    RL2.restore()
    if pt['f_in'] is not None:
        RL2.setting(pt['f_in'])
    out = dict(point=name, which=which, utc=C2.utc())
    try:
        c0 = HE.c0_L1(R, fb['p'], fb['a'] * np.array(fb['bhat'], float))
        r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
        gw = RL2.gw_own(R, r); m1 = gw['M1']
        log(f"rg {name} {which}: own GW M1 mu* {m1['mu']:.9e} B {m1['B']:.10e} v {m1['v']:.9e} k {m1['k']:.10f}; "
            f"engine k {r['gw']['MWR'] / HE.MR:.10f}")
        out['gw'] = {cv: {k: v for k, v in gw[cv].items() if k not in ('c', 'g', 'fam')} for cv in ('M1', 'EXT')}
        M = RL2.matching(R, r, sig=pt['sig'], conv='M1', gw=gw, log=log)
        out['matching'] = M
        gwp = dict(c=m1['c'], g=m1['g'], fam=m1['fam'], v=m1['v'], mu=m1['mu'])
        liE = RL2.light_own(R, m1['c'], pt['sig'])
        out['iv'] = RL2.iv_own(R, gwp, liE['r'])
        out['hess'] = RL2.hessian_own(R, m1['c'])
        log(f"   own (iv) CW {out['iv']['CW']:+.8f}; own Hessian: zero modes {out['hess']['nzero']} (rank "
            f"{out['hess']['rankT']} + 1) negative {out['hess']['n_neg']} lowest non-zero {out['hess']['lowest_nonzero']}"
            f"; own M_h projected {M['modes']['proj']['Mh']} with dK1 {M['modes']['proj']['Mh_dK1']}; exact "
            f"{M['modes']['exact']['Mh_dK1']}")
    finally:
        RL2.restore(); EN.restore_setting()
    out['sec'] = round(time.time() - t0, 1)
    C2.dump(OUT / f'RG_{name}_{which}_run{run}.json', out)
    return out
