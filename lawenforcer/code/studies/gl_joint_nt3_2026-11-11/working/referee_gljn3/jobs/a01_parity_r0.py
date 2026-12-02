# Referee job Q2: own parity map, the relations, the completed boundary, the other CP-even completion, the running.
import importlib, math, time, json, pathlib
import rf3_lib as F3
importlib.reload(F3)
import gljn_eng as EN

S = R.S; C = S.C; B = S.M.B; M = S.M
res = dict(job=JOBNAME, run=RUN)
NN = F3.NN

# ---- 1. the maps
P = F3.own_parity_matrix(C)
rng = np.random.default_rng(9311117)
xs = rng.normal(size=(20, C.n))
d_eng = max(float(np.abs(P @ x - C.parity(x)).max()) for x in xs)
Pd, rder, rank = F3.derived_parity_matrix(M, C)
res['maps'] = dict(own_minus_engine=d_eng, own_minus_derived=float(np.abs(P - Pd).max()), derived_resid=rder,
                   yukawa_map_rank=rank, n=int(C.n), involution=float(np.abs(P @ P - np.eye(C.n)).max()))
log('own parity matrix: max |P_own x - Content.parity(x)|', d_eng, '; derived from the fermions: rank', rank,
    'resid', rder, 'max |P_derived - P_own|', res['maps']['own_minus_derived'])
# gauge generators: P t_A P^T = t_sigma(A), sigma = L <-> R
sig_ = list(range(15)) + [18, 19, 20, 15, 16, 17]
gd = max(float(np.abs(P @ C.t[A] @ P.T - C.t[sig_[A]]).max()) for A in range(21))
gd_same = max(float(np.abs(P @ C.t[A] @ P.T - C.t[A]).max()) for A in range(15, 21))
res['maps'].update(gauge_swap=gd, gauge_noswap_LR=gd_same)
log('gauge: max |P t_A P^T - t_sigma(A)|', gd, '(without the L<->R swap of generators:', gd_same, ')')
# vector masses at phi and P phi with g_L = g_R, and with g_R 10 % off
x = xs[0]
m_eq = np.linalg.eigvalsh(C.mass2(x, {0: 0.6, 1: 0.55, 2: 0.55})); m_eqP = np.linalg.eigvalsh(C.mass2(P @ x, {0: 0.6, 1: 0.55, 2: 0.55}))
m_ne = np.linalg.eigvalsh(C.mass2(x, {0: 0.6, 1: 0.55, 2: 0.605})); m_neP = np.linalg.eigvalsh(C.mass2(P @ x, {0: 0.6, 1: 0.55, 2: 0.605}))
res['maps'].update(vec_mass_equal_g=float(np.abs(m_eq - m_eqP).max()), vec_mass_unequal_g=float(np.abs(m_ne - m_neP).max()))
log('vector masses phi vs P phi: g_L = g_R', res['maps']['vec_mass_equal_g'], '; g_R 10 % off', res['maps']['vec_mass_unequal_g'])
# PQ on the fermions: M_s(U phi) = F* M_s(phi) F*, F = diag(e^{i th} on psi_L, 1 on psi^c)
out_pq = {}
for th in (0.3, math.pi / 2):
    U = F3.pq_matrix(C, th)
    Fc = np.diag(np.concatenate([np.exp(-1j * th) * np.ones(8), np.ones(8)]))
    w = 0.0
    for s_, fn in M.ys.items():
        w = max(w, float(np.abs(fn(U @ x) - Fc @ fn(x) @ Fc).max()))
    gcomm = max(float(np.abs(U @ C.t[A] - C.t[A] @ U).max()) for A in range(21))
    Pth = P @ U
    ph = np.concatenate([np.ones(8), np.exp(1j * th) * np.ones(8)])
    Pd_th, r_th, _ = F3.derived_parity_matrix(M, C, phase=ph)
    out_pq['%.6f' % th] = dict(yukawa_cov=w, gauge_comm=gcomm, involution=float(np.abs(Pth @ Pth - np.eye(C.n)).max()),
                               derived_minus_PU=float(np.abs(Pd_th - Pth).max()), derived_resid=r_th)
    log(f'PQ rotation theta {th:.4f}: Yukawa covariance {w:.2e}, commutes with the gauge generators {gcomm:.2e}; '
        f'P_theta = P U: involution {out_pq["%.6f" % th]["involution"]:.2e}; derived from the fermions with phases '
        f'(1, e^(i theta)): |P_derived - P U| {out_pq["%.6f" % th]["derived_minus_PU"]:.2e} (resid {r_th:.2e})')
res['pq'] = out_pq

# ---- 2. the basis at own points
NP = 400
pts = F3.sphere_points(C.n, NP, 9311118)
t0 = time.time()
V0 = np.array([B.val(p) for p in pts])
log(f'basis at {NP} points: {time.time() - t0:.0f} s')
VP = np.array([B.val(P @ p) for p in pts])
Uh = F3.pq_matrix(C, math.pi / 2)
VH = np.array([B.val(P @ (Uh @ p)) for p in pts])
Ug = F3.pq_matrix(C, 0.3)
VG = np.array([B.val(Ug @ p) for p in pts])
VE = np.array([B.val(C.parity(p)) for p in pts[:40]])
log(f'basis at the images: {time.time() - t0:.0f} s; max |I(P_own phi) - I(Content.parity phi)| {np.abs(VE - VP[:40]).max():.2e}')
Pm, rP = F3.image_matrix(V0, VP)
Ph, rH = F3.image_matrix(V0, VH)
Um, rG = F3.image_matrix(V0, VG)
np.savez(OUT / f'a01_Pm_run{RUN}.npz', Pm=Pm, Pm_half=Ph, pts=pts)
terms = B.terms
PQc = dict(R=0, L=2, P=1, S=1)
def typ(m):
    slots = terms[m][0]
    return ''.join(f + ('~' if cj else '') for f, cj in slots), terms[m][3], sum((-1 if cj else 1) * PQc[f] for f, cj in slots)
info = [typ(m) for m in range(B.K)]
res['basis'] = dict(K=int(B.K), n_re=sum(1 for t in info if t[1] == 're'), n_im=sum(1 for t in info if t[1] == 'im'),
                    n_re_charged=sum(1 for t in info[NN:] if t[1] == 're'), n_im_charged=sum(1 for t in info[NN:] if t[1] == 'im'),
                    pq_charges_charged=sorted(set(t[2] for t in info[NN:])), pq_charges_neutral=sorted(set(t[2] for t in info[:NN])),
                    closure_P=rP, closure_P_half=rH, closure_U03=rG,
                    Pm_sq=float(np.abs(Pm @ Pm - np.eye(B.K)).max()), Ph_sq=float(np.abs(Ph @ Ph - np.eye(B.K)).max()))
log('basis:', res['basis'])
rel = {}
for k in F3.SRC + F3.PART:
    row = {int(j): float(Pm[k, j]) for j in np.where(np.abs(Pm[k]) > 1e-9)[0]}
    rowh = {int(j): float(Ph[k, j]) for j in np.where(np.abs(Ph[k]) > 1e-9)[0]}
    rel[k] = dict(type=info[k], image_P=row, image_P_half=rowh)
    log(f'  I_{k} {info[k]}: o P = {row} ; o P_(pi/2) = {rowh}')
res['relations'] = rel
exp = np.zeros((B.K, B.K))
want = {84: {125: 0.5}, 85: {127: 1.0, 128: -1.0}, 86: {127: 1.0}, 93: {136: 1.0},
        125: {84: 2.0}, 127: {86: 1.0}, 128: {86: 1.0, 85: -1.0}, 136: {93: 1.0}}
dev = 0.0
for k, w in want.items():
    e = np.zeros(B.K)
    for j, v in w.items():
        e[j] = v
    dev = max(dev, float(np.abs(Pm[k] - e).max()))
res['relations_dev'] = dev
log('the four relations and their inverses against my Pm: max deviation', dev)
# direct on the values
dirv = dict(r84=float(np.abs(VP[:, 84] - 0.5 * V0[:, 125]).max()), r85=float(np.abs(VP[:, 85] - V0[:, 127] + V0[:, 128]).max()),
            r86=float(np.abs(VP[:, 86] - V0[:, 127]).max()), r93=float(np.abs(VP[:, 93] - V0[:, 136]).max()),
            scale=float(np.abs(V0[:, [84, 85, 86, 93]]).max()))
res['relations_direct'] = dirv
log('directly on the values:', dirv)
# against the builder's and Check PP's matrices
for nm, f in (('builder_C3', F3.J3 / 'gljn3' / 'out' / 'C3_Pm_run1.npz'),
              ('checkPP_C1', F3.NOTES / 'parity_partner_check_2026-11-11' / 'working' / 'out' / 'C1_Pm_run1.npz')):
    try:
        Z = np.load(f)
        key = 'Pm' if 'Pm' in Z.files else Z.files[0]
        res['Pm_vs_' + nm] = float(np.abs(Z[key] - Pm).max())
        log('max |Pm_own - Pm of', nm, '|', res['Pm_vs_' + nm], '(keys', Z.files, ')')
    except Exception as e:
        res['Pm_vs_' + nm] = repr(e); log('could not compare with', nm, repr(e))
# the U(pi/2) action: Ph = Pm Um(pi/2); sign pattern of P_half against P
sgn = np.array([(-1.0 if (abs(t[2]) % 4 == 2) else 1.0) for t in info])
res['P_half_is_signed_P'] = float(np.abs(Ph - Pm * sgn[None, :]).max())
log('Pm_half = Pm x (sign -1 on the PQ charge +-2 elements):', res['P_half_is_signed_P'])
# uniqueness: parity-invariant coefficient vectors (c Pm = c) in the charged block with the four source entries zero
ch = np.arange(NN, B.K)
A_inv = (Pm.T - np.eye(B.K))                          # c Pm = c  <=>  (Pm^T - 1) c = 0
def nulldim(Amat, cols, zero=()):
    keep = [j for j in cols if j not in zero]
    sv = np.linalg.svd(Amat[:, keep], compute_uv=False)
    return int((sv < 1e-8 * sv.max()).sum()), len(keep)
res['uniqueness'] = dict(
    invariant_dim_all=nulldim(A_inv, list(range(B.K)))[0],
    invariant_dim_charged=nulldim(A_inv[:, :], list(ch))[0],
    invariant_dim_charged_sources_zero=nulldim(A_inv, list(ch), zero=F3.SRC)[0],
    invariant_dim_charged_sources_and_partners_zero=nulldim(A_inv, list(ch), zero=F3.SRC + F3.PART)[0],
    invariant_dim_neutral=nulldim(A_inv, list(range(NN)))[0])
A_h = (Ph.T - np.eye(B.K))
res['uniqueness'].update(half_invariant_dim_charged=nulldim(A_h, list(ch))[0],
                         half_invariant_dim_charged_sources_zero=nulldim(A_h, list(ch), zero=F3.SRC)[0])
log('uniqueness:', res['uniqueness'])

# ---- 3. the boundaries
def dV(c, VT):
    c = np.asarray(c, float)
    return dict(dV_max=float(np.abs(VT @ c - V0 @ c).max()), V_max=float(np.abs(V0 @ c).max()))
def dc(c, Pmat):
    c = np.asarray(c, float); d = c @ Pmat - c
    return dict(dc_max=float(np.abs(d).max()), at=int(np.argmax(np.abs(d))))
d3 = F3.load(F3.J3 / 'gljn3' / 'out' / 'S2_c1_it1.json'); fb = d3['final_boundary']
d2 = F3.load(F3.NOTES / 'gl_joint_nt2_2026-11-11' / 'gljn2' / 'out' / 'S2_c1_it1.json'); fb2 = d2['final_boundary']
A = EN.point_A(R); sig = A['sig']
bsrc = np.array(fb['bhat_src'], float)
res['bhat_src_vs_A'] = float(np.abs(bsrc - np.asarray(A['bhat'], float)).max())
res['bhat_src_vs_gljn2'] = float(np.abs(bsrc - np.asarray(fb2['bhat'], float)).max())
bc = F3.complete(bsrc, +1); bf = F3.complete(bsrc, -1)
res['builder_bhat_vs_own_completion'] = float(np.abs(np.asarray(fb['bhat'], float) - bc).max())
nzb = {int(k) + NN: float(v) for k, v in zip(np.where(np.asarray(fb['bhat']) != 0)[0], np.asarray(fb['bhat'])[np.asarray(fb['bhat']) != 0])}
res['builder_bhat_nonzero'] = nzb
log('A direction vs the record:', res['bhat_src_vs_A'], res['bhat_src_vs_gljn2'], '; builder completed direction vs mine:',
    res['builder_bhat_vs_own_completion'], nzb)
p3 = fb['p']; a3, y3, s3 = fb['a'], fb['y'], fb['s']
p2 = fb2['p']; a2, y2, s2_ = fb2['a'], fb2['y'], fb2['s']
bnd = dict(
    K1_completed=HE.c0_L1(R, p3, a3 * bc),
    K1_flipped_same_a=HE.c0_L1(R, p3, a3 * bf),
    K1_sources_only_same_a=HE.c0_L1(R, p3, a3 * bsrc),
    K1_neutral_only=HE.c0_L1(R, p3, None),
    stored_K1=HE.c0_L1(R, p2, a2 * np.asarray(fb2['bhat'], float)),
    A_stored=A['c0'],
    A_completed=HE.c0_L1(R, A['p'], A['a'] * F3.complete(A['bhat'], +1)),
    A_neutral_only=HE.c0_L1(R, A['p'], None))
res['boundaries'] = {}
for nm, c in bnd.items():
    e = dict(P=dV(c, VP), P_half=dV(c, VH), cP=dc(c, Pm), cP_half=dc(c, Ph))
    res['boundaries'][nm] = e
    log(f"boundary {nm:26s}: max |V(P phi) - V(phi)| {e['P']['dV_max']:.3e} (max |V| {e['P']['V_max']:.3f}; |c Pm - c| "
        f"{e['cP']['dc_max']:.3e}) ; under P_(pi/2): {e['P_half']['dV_max']:.3e} (|c Ph - c| {e['cP_half']['dc_max']:.3e})")
# the builder's 60 points and seed, with my map, for the 6.2e-5
rngb = np.random.default_rng(31184127)
pb = rngb.normal(size=(60, C.n)); pb /= np.linalg.norm(pb, axis=1, keepdims=True)
Vb0 = np.array([B.val(p_) for p_ in pb]); VbP = np.array([B.val(P @ p_) for p_ in pb])
res['on_builder_points'] = {nm: float(np.abs(VbP @ c - Vb0 @ c).max()) for nm, c in bnd.items()}
log('on the builder\'s 60 points (seed 31184127) with MY map:', res['on_builder_points'])

# ---- 4. the running
def run_at(nm, c0, y, s, f_in):
    EN.restore_setting(); EN.set_majorana(f_in)
    try:
        r = HE.evaluate(R, c0, y, s, want_gw=True)
        if not r['adm']:
            return dict(adm=False)
        lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
        cm = np.asarray(r['c_m'], float)
        o = dict(adm=True, at_mR=dict(P=dV(cm, VP), P_half=dV(cm, VH), cP=dc(cm, Pm), cP_half=dc(cm, Ph)),
                 c_mR={str(k): float(cm[k]) for k in (38, 84, 85, 86, 93, 125, 127, 128, 136, 161, 168)},
                 fit=dict(y_fit=lf['y'], s_fit=lf['s'], RG=lf['RG'], tb=lf['tb'], d=[float(q) for q in lf['d']],
                          u=[float(q) for q in lf['u']], gap=lf['gap'], lam_h=lf['lam_h'], Enorm=lf['Enorm'],
                          dy=lf['y'] - y, ds=lf['s'] - s))
        if 'gw' in r and r['gw'].get('c_e') is not None:
            ce = np.asarray(r['gw']['c_e'], float)
            o['at_mu_e'] = dict(P=dV(ce, VP), P_half=dV(ce, VH), cP=dc(ce, Pm), cP_half=dc(ce, Ph))
            o['gw'] = dict(conv=r['gw']['conv'], mu_e=r['gw']['mu_e'], B=r['gw']['B'], v=r['gw']['v'], MWR=r['gw']['MWR'])
        ts = np.linspace(math.log(HE.ST.mend), math.log(HE.LB), 9)
        gs = [R.hs.unpack(r['su'].sol(t))[0] for t in ts]
        o['gL_minus_gR_max'] = float(max(abs(g['L'] - g['R']) for g in gs))
        o['g_at_mR'] = {k: float(v) for k, v in gs[0].items()}
        fams = [R.hs.unpack(r['su'].sol(t))[1] for t in (ts[0], ts[-1])]
        o['fam_at_mR'] = [{k: float(v) for k, v in f_.items()} for f_ in fams[0]]
        log(f"run {nm:26s}: at m_R max |V(P phi) - V(phi)| {o['at_mR']['P']['dV_max']:.3e}, under P_(pi/2) "
            f"{o['at_mR']['P_half']['dV_max']:.3e}; at mu_e {o.get('at_mu_e', {}).get('P', {}).get('dV_max')} / "
            f"{o.get('at_mu_e', {}).get('P_half', {}).get('dV_max')}; |g_L - g_R| {o['gL_minus_gR_max']:.1e}; fit: RG "
            f"{lf['RG']:+.4e} y_fit {lf['y']:.6f} (in {y:.6f}) s_fit {lf['s']:.7f} tb {lf['tb']:.5f} d_Phi {lf['d'][0]:.5f} "
            f"gap {lf['gap']:.5f}; c_85(m_R) {cm[85]:+.3e} c_84 {cm[84]:+.3e} c_86 {cm[86]:+.4e} c_127 {cm[127]:+.4e}")
        return o
    finally:
        EN.restore_setting()
res['runs'] = {}
res['runs']['K1_completed'] = run_at('K1_completed', bnd['K1_completed'], y3, s3, d3['f_in'])
res['runs']['K1_flipped_same_ays'] = run_at('K1_flipped_same_ays', bnd['K1_flipped_same_a'], y3, s3, d3['f_in'])
res['runs']['K1_sources_only_same_ays'] = run_at('K1_sources_only_same_ays', bnd['K1_sources_only_same_a'], y3, s3, d3['f_in'])
res['runs']['stored_K1'] = run_at('stored_K1', bnd['stored_K1'], y2, s2_, d2['f_in'])
# the three boundaries at the STORED (a, y, s), sAF = 1 (Check PP's "as is"), and the flipped one there
res['runs']['asis_completed_at_stored'] = run_at('asis_completed_at_stored', HE.c0_L1(R, p2, a2 * bc), y2, s2_, d2['f_in'])
res['runs']['asis_flipped_at_stored'] = run_at('asis_flipped_at_stored', HE.c0_L1(R, p2, a2 * bf), y2, s2_, d2['f_in'])
F3.dump(OUT / f'a01_parity_run{RUN}.json', res)
log('written', f'a01_parity_run{RUN}.json')
