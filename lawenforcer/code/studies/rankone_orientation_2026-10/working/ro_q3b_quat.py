"""RO Q3b (addition A2; reported only, not deciding; see RO_FROZEN.txt 'after Q3 run 1'):
the Q3 diagnostics on P2's 76-field QUATERNIONIC model at Test M's g, renormalised mode, 4 RK4 steps to t_M.
Purpose: a like-for-like comparison for piece 1 (the decuplet-sextet split with the quaternionic vs the complex
bidoublet at the same g and steps) and the vacuum tilt when the bidoublet gives no tilt (vector box alone).
yD = g/sqrt2 is the record-normalised value for the quaternionic basis (RO_FROZEN O1).

Usage: python ro_q3b_quat.py <run_id>
"""
import sys, json, time, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ro_common import *

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
OUT = {'rows': []}
JS = HERE/f'ro_q3b_quat_run{RUN}.json'
def dump(): JS.write_text(json.dumps(OUT, indent=1, default=str), encoding='utf-8')
rng = np.random.default_rng(20261019)
T0 = time.time()
gM = 0.53513; GSQ = gM**2; yM = np.sqrt(8)*gM; yD = gM/np.sqrt(2)
Lam_GeV, MN_GeV, mR_GeV = 9.766e14, 1.479e14, 4.431e13
WPHYS = {'M_N': MN_GeV/Lam_GeV, 'm_R': mR_GeV/Lam_GeV}
tM = float(np.log(MN_GeV/Lam_GeV))
DGRID = [k/40 for k in range(11)]
m76 = PSModel('quat')
choice = None
for cp in (False, True):
    for ch in (False, True):
        r = invariance_residual(m76.build_Y(yD, yM, cp, ch), m76.theta, m76.tauF, rng)
        if r < 1e-9 and choice is None: choice = (cp, ch)
OUT['convention'] = choice
Y0 = m76.build_Y(yD, yM, *choice)
eng = Engine(m76.theta, m76.tauF, m76.grp, 3, 3, [4, 2, 2])
lam0 = Engine.three_channels(eng.fermion_tensor(Y0))/GSQ
QD = {d: m76.rank_one_q(s2_of_delta(d)) for d in DGRID}
nS = m76.nS

def rk4_step(s0, h):
    def full(s):
        lam_, Y_, g_, U_ = s
        dl, dY, dg = eng.beta(lam_, Y_, g_); Bm, _ = mass_beta_matrix(eng, m76, lam_, Y_, g_)
        return (dl/PI16, dY/PI16, dg/PI16, (Bm@U_)/PI16)
    k1 = full(s0)
    k2 = full(tuple(x + h/2*k for x, k in zip(s0, k1)))
    k3 = full(tuple(x + h/2*k for x, k in zip(s0, k2)))
    k4 = full(tuple(x + h*k for x, k in zip(s0, k3)))
    return tuple(x + h*(a + 2*b + 2*c_ + d)/6 for x, a, b, c_, d in zip(s0, k1, k2, k3, k4))

def diag(state, t):
    lam, Y, g, U = state
    m_eq = U@np.array([-1.0, -1.0, -1.0]); m10, m6, mphi = (float(v) for v in m_eq)
    Q = {d: quartic_value(lam, QD[d]) for d in DGRID}
    m2d = {d: m10*(1 - d) + m6*d for d in DGRID}
    Vmin = {d: -m2d[d]**2/(16*Q[d]) for d in DGRID}
    r0 = float(np.sqrt(-m2d[0.0]/(4*Q[0.0])))
    MF = np.tensordot(r0*QD[0.0], Y, axes=(0, 0)); wt = float(np.max(np.linalg.svd(MF, compute_uv=False))); W4 = wt**4
    ing = {}
    for d in (0.0, 0.25):
        q = r0*QD[d]
        mv = np.clip(np.linalg.eigvalsh(vector_mass2(m76, g, q)), 0, None)/wt**2
        ephi = np.linalg.eigvalsh(quartic_hess(lam, q)[72:, 72:])/wt**2
        ing[d] = dict(mv=mv[mv > 1e-12], ephi=ephi)
    sig = float(np.max(ing[0.0]['ephi']) - np.min(ing[0.0]['ephi']))
    mu2 = float(np.exp(2*t)); cw = {}
    for wl, w in WPHYS.items():
        V = {}
        for d in (0.0, 0.25):
            V[('vec', d)] = 3*cw_sum(ing[d]['mv']*w*w, mu2, 5/6)/(64*np.pi**2)
            V[('phi', d)] = cw_sum(ing[d]['ephi']*w*w, mu2, 1.5)/(64*np.pi**2)
        cw[wl] = {k: 4*(V[(k, 0.25)] - V[(k, 0.0)])/w**4 for k in ('vec', 'phi')}
        cw[wl]['RG'] = 4*(Vmin[0.25] - Vmin[0.0])/W4 + cw[wl]['vec'] + cw[wl]['phi']
    return dict(t=t, m10=m10, m6=m6, mphi=mphi, split_over_abs_m10=(m6 - m10)/abs(m10), V_prod=Q[0.0], V_ent=Q[0.25],
                eta_tree_vac=4*(Vmin[0.25] - Vmin[0.0])/W4, eta_split=0.5*(m6 - m10)*r0**2/W4,
                eta_fixed_norm=4*(Q[0.25] - Q[0.0])*r0**4/W4, phi_splitting_over_w2=sig,
                phi_eigs_D5=np.sort(ing[0.0]['ephi']).round(12).tolist(), phi_eigs_E=np.sort(ing[0.25]['ephi']).round(12).tolist(),
                cw=cw)

state = (lam0.copy(), Y0.copy(), np.array([gM]*3), np.eye(3)); t = 0.0
OUT['rows'].append(diag(state, t)); dump(); print('row', OUT['rows'][-1]['cw'], flush=True)
h = tM/4
for k in range(4):
    ts = time.time(); state = rk4_step(state, h); t = t + h
    if k == 3: t = tM
    OUT['rows'].append(diag(state, t)); dump(); r_ = OUT['rows'][-1]
    print(f'quat step t={t:.6f} ({round(time.time()-ts, 1)} s): split={r_["split_over_abs_m10"]:.6f} eta_tv={r_["eta_tree_vac"]:.6e} '
          f'eta_split={r_["eta_split"]:.6e} eta_fn={r_["eta_fixed_norm"]:.6e} RG(M_N)={r_["cw"]["M_N"]["RG"]:.6e} '
          f'phi_tilt(M_N)={r_["cw"]["M_N"]["phi"]:.2e}', flush=True)
OUT['elapsed_s'] = round(time.time() - T0, 1); dump()
print('DONE', flush=True)
