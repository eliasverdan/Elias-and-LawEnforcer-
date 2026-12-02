"""RO Q3: RG-improved rerun of P2 T2(a) with the complex bidoublet (80 fields, record yD = g) at Test M's g;
renormalised and bare modes; the vacuum tilt eta_tree,vac and the CW at mu = e^t Lambda (RO_FROZEN.txt Q3, rule (c)).

Usage: python ro_q3_rg.py <run_id>
Writes ro_q3_rg_run<id>.json (stdout captured to ro_q3_rg_run<id>_output.txt).
"""
import sys, json, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ro_common import *

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
OUT = {'checks': [], 'rows': {}}
JS = HERE/f'ro_q3_rg_run{RUN}.json'
def dump(): JS.write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
def show(k, v):
    OUT[k] = v; print(k, '=', v, flush=True); dump()
def check(name, ok, detail=''):
    OUT['checks'].append(dict(name=name, ok=bool(ok), detail=str(detail)))
    print(('PASS ' if ok else 'FAIL ') + name + ' | ' + str(detail), flush=True); dump()
rng = np.random.default_rng(20261019)
T0 = time.time()
def el(): return round(time.time() - T0, 1)

gM = 0.53513; GSQ = gM**2; bM = 1/(8*GSQ); yM = np.sqrt(8)*gM
Lam_GeV, MN_GeV, mR_GeV = 9.766e14, 1.479e14, 4.431e13
WPHYS = {'M_N': MN_GeV/Lam_GeV, 'm_R': mR_GeV/Lam_GeV}
tM = float(np.log(MN_GeV/Lam_GeV)); tR = float(np.log(mR_GeV/Lam_GeV))
DGRID = [k/40 for k in range(11)]
show('inputs', dict(g=gM, b=bM, tM=tM, tR=tR, w_over_Lambda=WPHYS))

m80 = PSModel('complex')
choice = None
for cp in (False, True):
    for ch in (False, True):
        r = invariance_residual(m80.build_Y(gM, yM, cp, ch), m80.theta, m80.tauF, rng)
        if r < 1e-9 and choice is None: choice = (cp, ch)
check('Q3 gauge-invariant Yukawa convention (True, False)', choice == (True, False), choice)
Y0 = m80.build_Y(gM, yM, *choice)
eng = Engine(m80.theta, m80.tauF, m80.grp, 3, 3, [4, 2, 2])
lam0 = Engine.three_channels(eng.fermion_tensor(Y0))/GSQ
QD = {d: m80.rank_one_q(s2_of_delta(d)) for d in DGRID}

def rhs(lam, Y, g, bare):
    dl, dY, dg = eng.beta(lam, Y, g, bare=bare); return dl/PI16, dY/PI16, dg/PI16
def rk4_step(s0, h, bare):
    """P2's RK4 driver (p2_massrun.py) for (lam, Y, g, U), U' = B U/16pi^2; bare switch per RO_FROZEN D4."""
    def full(s):
        lam_, Y_, g_, U_ = s
        a = rhs(lam_, Y_, g_, bare); Bm, _ = mass_beta_matrix(eng, m80, lam_, Y_, g_, bare)
        return a + ((Bm@U_)/PI16,)
    k1 = full(s0)
    k2 = full(tuple(x + h/2*k for x, k in zip(s0, k1)))
    k3 = full(tuple(x + h/2*k for x, k in zip(s0, k2)))
    k4 = full(tuple(x + h*k for x, k in zip(s0, k3)))
    new = tuple(x + h*(a + 2*b + 2*c_ + d)/6 for x, a, b, c_, d in zip(s0, k1, k2, k3, k4))
    del k1, k2, k3, k4
    return new

def diag(state, t):
    lam, Y, g, U = state
    m_eq = U@np.array([-1.0, -1.0, -1.0]); m10, m6, mphi = (float(v) for v in m_eq)
    Q = {d: quartic_value(lam, QD[d]) for d in DGRID}
    m2d = {d: m10*(1 - d) + m6*d for d in DGRID}
    Vmin = {d: -m2d[d]**2/(16*Q[d]) for d in DGRID}
    r0 = float(np.sqrt(-m2d[0.0]/(4*Q[0.0])))
    qs = r0*QD[0.0]
    MF = np.tensordot(qs, Y, axes=(0, 0)); wt = float(np.max(np.linalg.svd(MF, compute_uv=False)))
    W4 = wt**4
    eta_tv_prof = [4*(Vmin[d] - Vmin[0.0])/W4 for d in DGRID]
    eta_split = 0.5*(m6 - m10)*r0**2/W4
    eta_fn = 4*(Q[0.25] - Q[0.0])*r0**4/W4
    # one-loop CW ingredients on the tree orbit at D5's radius (mass units: / wt^2)
    ing = {}
    for d in (0.0, 0.25):
        q = r0*QD[d]
        mv = np.clip(np.linalg.eigvalsh(vector_mass2(m80, g, q)), 0, None)/wt**2
        Hs = quartic_hess(lam, q)
        ephi = np.linalg.eigvalsh(Hs[72:, 72:])/wt**2
        Hm = (m10*m80.P10 + m6*m80.P6)[:72, :72] + Hs[:72, :72]
        eH = np.linalg.eigvalsh(Hm)/wt**2
        sv = np.linalg.svd(np.tensordot(q, Y, axes=(0, 0)), compute_uv=False)/wt
        ing[d] = dict(mv=mv[mv > 1e-12], ephi=ephi, eH=eH, sv=sv)
    sig = float(np.max(ing[0.0]['ephi']) - np.min(ing[0.0]['ephi']))
    affine = dict(D5=np.sort(ing[0.0]['ephi']).round(10).tolist(), E=np.sort(ing[0.25]['ephi']).round(10).tolist())
    cw = {}
    mu2 = float(np.exp(2*t))
    for wl, w in WPHYS.items():
        w2 = w*w; V = {}
        for d in (0.0, 0.25):
            V[('vec', d)] = 3*cw_sum(ing[d]['mv']*w2, mu2, 5/6)/(64*np.pi**2)
            for aos in (0.0, 1.0):
                V[(f'phi_a{int(aos)}', d)] = cw_sum(ing[d]['ephi']*w2 + aos*sig*w2, mu2, 1.5)/(64*np.pi**2)
            V[('H_diag', d)] = cw_sum(ing[d]['eH']*w2, mu2, 1.5)/(64*np.pi**2)
            V[('F_diag', d)] = -2*cw_sum((ing[d]['sv']**2)*w2, mu2, 1.5)/(64*np.pi**2)
        etas = {k: 4*(V[(k, 0.25)] - V[(k, 0.0)])/w**4 for k in ('vec', 'phi_a0', 'phi_a1', 'H_diag', 'F_diag')}
        etas['RG_a0'] = eta_tv_prof[-1] + etas['vec'] + etas['phi_a0']
        etas['RG_a1'] = eta_tv_prof[-1] + etas['vec'] + etas['phi_a1']
        cw[wl] = etas
    return dict(t=t, g=[float(v) for v in g], m10=m10, m6=m6, mphi=mphi, split_over_abs_m10=(m6 - m10)/abs(m10),
                V_prod=Q[0.0], V_ent=Q[0.25], Q_mass_D5=Q[0.0]*r0**4/W4, w_t=wt, r0=r0,
                eta_tree_vac=eta_tv_prof[-1], eta_tree_vac_profile=eta_tv_prof, eta_split=eta_split, eta_fixed_norm=eta_fn,
                eta_split_plus_fn=eta_split + eta_fn, sigma_hat=sig, phi_eigs_over_w2=affine,
                vec_D5=ing[0.0]['mv'].round(10).tolist(), vec_E=ing[0.25]['mv'].round(10).tolist(), cw=cw)

def run(mode, segments, label):
    bare = (mode == 'bare')
    state = (lam0.copy(), Y0.copy(), np.array([gM]*3), np.eye(3)); t = 0.0
    rows = [diag(state, t)]; print(label, 'row', json.dumps(rows[-1]['cw']), flush=True)
    OUT['rows'][label] = rows; dump()
    for (t_end, nsteps) in segments:
        h = (t_end - t)/nsteps
        for k in range(nsteps):
            ts = time.time()
            state = rk4_step(state, h, bare); t = t + h
            if k == nsteps - 1: t = t_end
            rows.append(diag(state, t))
            r_ = rows[-1]
            print(f'{label} step t={t:.6f} ({round(time.time()-ts, 1)} s, elapsed {el()} s): split={r_["split_over_abs_m10"]:.6f} '
                  f'eta_tv={r_["eta_tree_vac"]:.6e} eta_split={r_["eta_split"]:.6e} eta_fn={r_["eta_fixed_norm"]:.6e} '
                  f'RG(M_N,a0)={r_["cw"]["M_N"]["RG_a0"]:.6e} RG(m_R,a0)={r_["cw"]["m_R"]["RG_a0"]:.6e}', flush=True)
            OUT['rows'][label] = rows; dump()
    del state
    return rows

rows_ren = run('ren', [(tM, 4), (tR, 3)], 'renormalised')
rows_bare = run('bare', [(tM, 4), (tR, 3)], 'bare')
rows_half = run('ren', [(tM, 8)], 'renormalised_halfstep')

def at(rows, tt): return min(rows, key=lambda r: abs(r['t'] - tt))
summ = {}
for lab, rows in (('renormalised', rows_ren), ('bare', rows_bare)):
    rM = at(rows, tM); rR = at(rows, tR)
    summ[lab] = dict(at_tM_wMN=dict(eta_tree_vac=rM['eta_tree_vac'], vec=rM['cw']['M_N']['vec'], phi_a0=rM['cw']['M_N']['phi_a0'],
                                     phi_a1=rM['cw']['M_N']['phi_a1'], RG_a0=rM['cw']['M_N']['RG_a0'], RG_a1=rM['cw']['M_N']['RG_a1']),
                     at_tR_wmR=dict(eta_tree_vac=rR['eta_tree_vac'], vec=rR['cw']['m_R']['vec'], phi_a0=rR['cw']['m_R']['phi_a0'],
                                     phi_a1=rR['cw']['m_R']['phi_a1'], RG_a0=rR['cw']['m_R']['RG_a0'], RG_a1=rR['cw']['m_R']['RG_a1']))
show('Q3 summary at the frozen points', summ)
crit_c = all(summ[lab][pt][k] > 0 for lab in summ for pt in ('at_tM_wMN', 'at_tR_wmR') for k in ('RG_a0', 'RG_a1'))
check('Q3 decision criterion (c): eta_RG > 0 at (t_M, M_N) and (t_R, m_R), both modes, a/sigma in {0, 1}', crit_c)
rh = at(rows_half, tM); rf = at(rows_ren, tM)
sh = {k: abs(rh[k] - rf[k])/max(abs(rf[k]), 1e-30) for k in ('eta_tree_vac', 'eta_split', 'eta_fixed_norm', 'split_over_abs_m10', 'V_prod', 'V_ent')}
show('Q3 step-halving check at t_M (relative differences, 8 vs 4 steps)', sh)
check('Q3 step-halving: eta_tree_vac stable to 1e-4 relative', sh['eta_tree_vac'] < 1e-4, sh['eta_tree_vac'])
idd = {f't={r["t"]:.4f}': dict(ren=r['eta_tree_vac'], bare=rb['eta_tree_vac'], diff=r['eta_tree_vac'] - rb['eta_tree_vac'],
                                ren_split=r['eta_split'], ren_fn=r['eta_fixed_norm'], bare_split=rb['eta_split'], bare_fn=rb['eta_fixed_norm'])
       for r, rb in zip(rows_ren, rows_bare)}
show('Q3 eta_tree_vac: renormalised vs bare (the identity beyond one step)', idd)
show('Q3 eta_RG(t; w = M_N), renormalised, a = 0 and a = sigma (mu-independence diagnostic)',
     {f'{r["t"]:.4f}': [r['cw']['M_N']['RG_a0'], r['cw']['M_N']['RG_a1']] for r in rows_ren})
show('SUMMARY', f'{sum(c["ok"] for c in OUT["checks"])}/{len(OUT["checks"])} checks pass; elapsed {el()} s')
print('DONE', flush=True)
