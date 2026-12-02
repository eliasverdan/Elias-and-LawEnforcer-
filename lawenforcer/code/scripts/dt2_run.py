"""dt2_run.py -- test T2 of the frozen protocol RESULTS_2026-09-25_T2_planck_orientation.md (prefix sha256 d8e337c4...0db6):
the 22 dimensionless quartics of Test M's LRT content run from zero at k_tr to m_R along Test M's central trajectory;
(i) LR.2's one-sided condition, (ii) the SM orientation with jl_common's machinery, (iii) the light doublet's type.

Imported unchanged (hashes checked, no startup() called): pt_engine.py, pl_common.py (with its E.upper_start rebinding),
jl_common.py (with swap_content), mp_common.py. The running is in dt2_quartics.py (new, this protocol).

Usage (Codex 3.12 runtime, PYTHONIOENCODING=utf-8):  python dt2_run.py > ../results/dt2_run_runN_output.txt
Record: ../results/dt2_run.json
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dt_common as D
D.startup(__file__, 'T2', imports=['pt_engine.py', 'pl_common.py', 'jl_common.py', 'mp_common.py', 'dt2_quartics.py'])
import math, json, time, warnings
import numpy as np
from scipy.integrate import solve_ivp
import mp_common as M
import dt2_quartics as QT

E, C, J = M.E, M.C, M.J
say = D.say
T0 = time.time()
rng = np.random.default_rng(250925)
rec = dict(controls={})
IDX = QT.IDX
K1 = QT.K1

# Test M's central record (results/mp_run.json)
MP = json.loads((D.RESULTS / 'mp_run.json').read_text(encoding='utf-8'))
CEN = MP['central']
NSTAR, MT_REC, MH_REC = CEN['n'], CEN['Mt'], CEN['Mh']
BETA_L2 = 1.946967                     # J's L2 lock beta (spectral-quartic threshold), protocol section 0.2
C_NAT = BETA_L2 / 10.0

# ======================================================================================================================
# 1. the one-loop machinery
# ======================================================================================================================
say('\n================ building the one-loop machinery (46 fields, 22 invariants) ================')
bt = QT.Beta(log=say)

# tensor checks: the tensors reproduce the invariant polynomials; gauge invariance
errs = []
for _ in range(5):
    phi = rng.normal(size=QT.NF)
    a, b = QT.invariants_direct(phi), QT.invariants_tensor(bt.T, phi)
    errs.append(float(np.max(np.abs(a - b) / np.maximum(np.abs(a), 1e-12))))
ginv = QT.gauge_invariance_residual(bt)
rec['controls']['tensors'] = dict(poly_rel_err=max(errs), gauge_invariance=ginv, ok=bool(max(errs) < 1e-10 and ginv < 1e-10))
say('tensor check: invariant polynomials reproduced to %.1e ; gauge invariance %.1e -> %s'
    % (max(errs), ginv, 'PASS' if rec['controls']['tensors']['ok'] else 'FAIL'))
say('projection residuals: boxes %.1e, legs %.1e' % (bt.box_res, bt.leg_res))

# K-T2-1: the explicit machinery against VA and the engine
i_tR, i_qR, i_P1, i_p1, i_p2 = IDX['tR'], IDX['qR'], IDX['Phi1'], IDX['pi1R'], IDX['pi2R']
Qs = lambda k, i, j: bt.Q[k, i, j] + (bt.Q[k, j, i] if i != j else 0.0)
chk = dict(
    box_alpha=(bt.box['44'][i_tR], bt.box['4R'][i_tR], bt.box['RR'][i_tR]),
    box_beta=(bt.box['44'][i_qR], bt.box['4R'][i_qR], bt.box['RR'][i_qR]),
    scal_alpha=(Qs(i_tR, i_tR, i_tR), Qs(i_tR, i_tR, i_qR), Qs(i_tR, i_qR, i_qR)),
    scal_beta=(Qs(i_qR, i_tR, i_tR), Qs(i_qR, i_tR, i_qR), Qs(i_qR, i_qR, i_qR)),
    cas_X=(bt.S['4'][i_tR, i_tR] / 4, bt.S['R'][i_tR, i_tR] / 4),
    box_lams=(bt.box['44'][i_tR] + bt.box['44'][i_qR], bt.box['4R'][i_tR] + bt.box['4R'][i_qR],
              bt.box['RR'][i_tR] + bt.box['RR'][i_qR]),
    box_lamhs_RR=(bt.box['RR'][i_p1] + bt.box['RR'][i_p2]) / 2,
    box_pi2R_all=max(abs(bt.box[k][i_p2]) for k in bt.box),
    box_lamh=(bt.box['LL'][i_P1], bt.box['RR'][i_P1], bt.box['LR'][i_P1]),
    cas_h=(bt.S['L'][i_P1, i_P1] / 4, bt.S['R'][i_P1, i_P1] / 4),
    yleg=(bt.Y['Phi'][i_P1, i_P1], bt.Y['XR'][i_tR, i_tR], bt.Y['Phi'][i_p1, i_p1], bt.Y['XR'][i_p1, i_p1]))
want = dict(box_alpha=(0.84375, 3.375, 1.125), box_beta=(2.25, -2.25, 0.0), scal_alpha=(48.0, 48.0, 12.0),
            scal_beta=(0.0, 24.0, 24.0), cas_X=(1.875, 0.75), box_lams=(99 / 32, 9 / 8, 9 / 8), box_lamhs_RR=9 / 8,
            box_pi2R_all=0.0, box_lamh=(9 / 8, 9 / 8, 3 / 4), cas_h=(0.75, 0.75), yleg=(4.0, 4.0, 2.0, 2.0))
dev = max(float(np.max(np.abs(np.atleast_1d(chk[k]) - np.atleast_1d(want[k])))) for k in want)
rec['controls']['K-T2-1'] = dict(got={k: np.atleast_1d(v).tolist() for k, v in chk.items()}, want=want, max_dev=dev,
                                 ok=bool(dev < 1e-10))
for k in want:
    say('  K-T2-1 %-13s got %s want %s' % (k, np.round(np.atleast_1d(chk[k]), 12).tolist(), want[k]))
say('K-T2-1: max deviation %.1e -> %s' % (dev, 'PASS' if dev < 1e-10 else 'FAIL'))

# K-T2-2: closure of the full beta tensor on the 22 invariants
cl = []
for _ in range(3):
    c = rng.normal(scale=0.1, size=22)
    g4, gL, gR, yt, yn, f, fL = rng.uniform(0.3, 0.8, size=7)
    B = bt.full_beta_tensor(c, g4, gL, gR, yt, yn, f, fL)
    coef, res = bt.project(B)
    fast = bt.beta(c, g4, gL, gR, yt, yn, f, fL)
    # the fast beta includes the Yukawa boxes (added in the invariant basis); remove them for the comparison
    ybox = bt.beta(np.zeros(22), 0, 0, 0, yt, yn, f, fL)
    cl.append((res, float(np.max(np.abs(coef - (fast - ybox))))))
rec['controls']['K-T2-2'] = dict(residuals=[x[0] for x in cl], fast_vs_full=[x[1] for x in cl],
                                 ok=bool(max(x[0] for x in cl) < 1e-10 and max(x[1] for x in cl) < 1e-8))
say('K-T2-2: closure residuals %s ; fast vs full beta %s -> %s'
    % (['%.1e' % x[0] for x in cl], ['%.1e' % x[1] for x in cl], 'PASS' if rec['controls']['K-T2-2']['ok'] else 'FAIL'))


# ======================================================================================================================
# 2. running along a trajectory
# ======================================================================================================================
def run_quartics(tr, t_hi, t_lo, fL_mode='f', active=None):
    """integrate the 22 couplings from zero at t_hi down to t_lo along the PS trajectory tr."""
    mask = np.ones(22) if active is None else np.array([1.0 if i in active else 0.0 for i in range(22)])

    def rhs(t, c):
        y = E.ps_state(tr, t)[0]
        f = y[5]
        fL = f if fL_mode == 'f' else 0.0
        return K1 * mask * bt.beta(c * mask, y[0], y[1], y[2], y[3], y[4], f, fL)
    sol = solve_ivp(rhs, (t_hi, t_lo), np.zeros(22), method='DOP853', rtol=1e-10, atol=1e-13, dense_output=True)
    if sol.status < 0:
        raise RuntimeError(sol.message)
    return sol


# K-T2-3: VA-Q control along the frozen Q central solution (composite content)
say('\n================ K-T2-3: VA-Q control ================')
qj = json.loads((D.RESULTS / 'pl_Q_run.json').read_text(encoding='utf-8'))['central']
cfgQ = C.cfg_pl()
cfgQ['Mt_in'] = qj.get('Mt_in', E.INPUTS['Mt'])
ptQ = C.run_point(np.array(qj['u'], float), cfgQ)
trQ = ptQ['tr']
solQ = run_quartics(trQ, trQ.t_start, max(trQ.x[0], trQ.tm), active={i_tR, i_qR})
aQ, bQ = float(solQ.y[i_tR, -1]), float(solQ.y[i_qR, -1])
dQ = max(abs(aQ - (-0.036282190629557357)), abs(bQ - 0.13914007923961502))
rec['controls']['K-T2-3'] = dict(alpha=aQ, beta=bQ, dev=dQ, ok=bool(dQ < 1e-6),
                                 Q_recomputed=dict(Mh=ptQ['Mh'], Mt=ptQ['Mt']))
say('K-T2-3: along Q (recomputed M_h %.6f, M_t %.6f): (alpha, beta)(m_R) = (%.9f, %.9f) against VA-Q (-0.036282191, '
    '0.139140079): dev %.1e -> %s' % (ptQ['Mh'], ptQ['Mt'], aQ, bQ, dQ, 'PASS' if dQ < 1e-6 else 'FAIL'))


# Test M's trajectories (K-T2-0 and V1a/V1b)
def testM_point(n, kw, Mt_rec):
    with J.swap_content(M.CONTENTS['LRT']):
        u0, Mt0 = M.content_guess('LRT', log=say)
        state = dict(u=np.array(u0, float), Mt=Mt_rec, s=None)
        s = M.q_at(n, kw, state, (np.array(u0, float), Mt0))
        cons = M.consistency(s, kw)
    return s, cons


say('\n================ K-T2-0: Test M central point ================')
sM, consM = testM_point(NSTAR, {}, MT_REC)
ptM = sM['point']
trM = ptM['tr']
d_ktr = float(np.max(np.abs(np.array(ptM['y_ktr'][:6]) - np.array(CEN['y_ktr'][:6])) / np.abs(np.array(CEN['y_ktr'][:6]))))
d_mR = float(np.max(np.abs(np.array(ptM['y_mR']) - np.array(CEN['y_mR'])) / np.maximum(np.abs(np.array(CEN['y_mR'])), 1e-6)))
k0 = dict(Mt=ptM['Mt'], Mh=ptM['Mh'], dMt=abs(ptM['Mt'] - MT_REC), dMh=abs(ptM['Mh'] - MH_REC), d_ktr=d_ktr, d_mR=d_mR,
          consistent=bool(consM['consistent']))
k0['ok'] = bool(k0['dMt'] < 1e-4 and k0['dMh'] < 1e-4 and d_ktr < 1e-6 and d_mR < 1e-6)
rec['controls']['K-T2-0'] = k0
say('K-T2-0: M_t = %.6f (record %.6f), M_h = %.6f (record %.6f); y(k_tr) rel dev %.1e, y(m_R) rel dev %.1e; Test M '
    'consistency %s -> %s' % (ptM['Mt'], MT_REC, ptM['Mh'], MH_REC, d_ktr, d_mR, consM['consistent'],
                              'PASS' if k0['ok'] else 'FAIL'))

# K-T2-4: the MPP condition in the explicit running at k_tr
yk = ptM['y_ktr']
b0 = bt.beta(np.zeros(22), yk[0], yk[1], yk[2], yk[3], yk[4], yk[5], yk[5])
boxh = C.box_h(yk[1], yk[2])
rec['controls']['K-T2-4'] = dict(beta_Phi1_ktr=float(b0[i_P1]), box_h=boxh, rel=float(abs(b0[i_P1]) / boxh),
                                 ok=bool(abs(b0[i_P1]) / boxh < 1e-10))
say('K-T2-4: beta(c_Phi1) at k_tr = %.3e against box_h = %.5f (rel %.1e) -> %s'
    % (b0[i_P1], boxh, abs(b0[i_P1]) / boxh, 'PASS' if rec['controls']['K-T2-4']['ok'] else 'FAIL'))


# ======================================================================================================================
# 3. the vacuum machinery (jl_common) with the radiative couplings
# ======================================================================================================================
def jl_params(c, cT, M2, stabilised=False):
    muT = 2.0 * math.sqrt(M2) * math.sqrt(max(cT, 0.0))
    p = J.params(mX2=-1.0, alpha=float(c[IDX['tR']]), beta=float(c[IDX['qR']]), mA2=M2, a3=0.0, lA1=0.5, lA2=0.0,
                 mT2=M2, lT=float(c[IDX['TR']]), muA=0.0, muT=muT, kA=0.0, kpA=0.0, kT=float(c[IDX['kRR']]), kAT=0.0,
                 kATX=0.0, rho=float(c[IDX['rho']]), rhop=float(c[IDX['rhop']]), rhopp=0.0, lTT=float(c[IDX['TT']]),
                 kTx=float(c[IDX['kRL']]))
    if stabilised:
        p.update(lT=0.5, kT=0.0, kTx=0.0, lTT=0.0)
    return p


def solve_filtered(kind, p, rng_, nrand=16):
    """jl_common's multistart (seeds_J/seeds_LR, local_min, classify_J/LR) with runaway starts removed."""
    if kind == 'J':
        fun, seeds, unpack, cls = J.vj, J.seeds_J(p, rng_, nrand), J.unpack_J, J.classify_J
    else:
        fun, seeds, unpack, cls = J.vlr, J.seeds_LR(p, rng_, nrand), J.unpack_LR, J.classify_LR
    ts = J.t_scales(p)
    zmax = 30.0 * math.sqrt(max(ts)) + 30.0
    res, allres, nrun = [], [], 0
    for z0 in seeds:
        try:
            with np.errstate(all='ignore'), warnings.catch_warnings():
                warnings.simplefilter('ignore')
                V, z = J.local_min(fun, z0, p)
        except Exception:
            nrun += 1
            continue
        if (not np.isfinite(V)) or V < -1e6 or float(np.max(np.abs(z))) > zmax:
            nrun += 1
            allres.append((V, 'RUNAWAY'))
            continue
        cc = cls(*unpack(z), tscale=ts[0])
        res.append((V, z, cc))
        allres.append((V, cc['cls']))
    if not res:
        return dict(V=None, cls='NONE-FOUND', runaways=nrun, gap=None, ambiguous=False)
    res.sort(key=lambda r: r[0])
    V0, z0, c0 = res[0]
    Vsm = min([r[0] for r in res if r[2]['cls'] == 'SM'], default=float('inf'))
    Vno = min([r[0] for r in res if r[2]['cls'] != 'SM'], default=float('inf'))
    gap = Vsm - Vno
    amb = bool(np.isfinite(gap) and abs(gap) < 1e-9 * max(1.0, abs(V0)))
    return dict(V=float(V0), z=z0, cls=c0['cls'], info=c0, gap=float(gap) if np.isfinite(gap) else None,
                ambiguous=amb, runaways=nrun)


def bounded(kind, p, rng_):
    fun, dim = (J.vj, 20) if kind == 'J' else (J.vlr, 37)
    with np.errstate(all='ignore'):
        return float(J.quartic_min_on_sphere(fun, p, rng_, dim, nstart=16))


# K-T2-5: the filtered minimiser reproduces solve_point at bounded points (J's L1 lock, triplet window)
say('\n================ K-T2-5: filtered minimiser against solve_point ================')
a1, b1 = J.lock_L1()
k5 = []
for cT in (0.15, 0.17, 0.19):
    for kind in ('J', 'LR'):
        p = J.params(mX2=-1.0, alpha=a1, beta=b1, mA2=64.0, lA1=0.5, mT2=64.0, lT=0.5, muT=2 * 8.0 * math.sqrt(cT),
                     rho=3 * (a1 + b1))
        r1 = J.solve_point(kind, p, np.random.default_rng(7), nrand=16)
        r2 = solve_filtered(kind, p, np.random.default_rng(7), nrand=16)
        ok = (r1['cls'] == r2['cls'] and abs(r1['V'] - r2['V']) < 1e-9 * max(1, abs(r1['V'])))
        k5.append(dict(cT=cT, kind=kind, cls1=r1['cls'], cls2=r2['cls'], V1=r1['V'], V2=r2['V'], ok=ok))
        say('  c_T = %.2f %-2s: solve_point %s V = %.10f ; filtered %s V = %.10f (runaways %d) -> %s'
            % (cT, kind, r1['cls'], r1['V'], r2['cls'], r2['V'], r2['runaways'], ok))
rec['controls']['K-T2-5'] = dict(rows=k5, ok=all(x['ok'] for x in k5))


# ======================================================================================================================
# 4. the main analysis on a trajectory
# ======================================================================================================================
def analyse(label, tr, fL_mode='f', scans=True, M2s=(64.0,), stabilised_scan=False):
    out = dict(label=label)
    tk, tR = tr.t_start, tr.tm
    sol = run_quartics(tr, tk, tR, fL_mode)
    c = sol.y[:, -1]
    out['c_mR'] = {n: float(c[IDX[n]]) for n in QT.NAMES}
    tL = tr.tL if tR <= tr.tL <= tk else None
    if tL is not None:
        out['c_Lambda'] = {n: float(sol.sol(tL)[IDX[n]]) for n in QT.NAMES}
    say('\n---------------- %s: couplings at m_R = %.4e GeV (running over %.2f e-folds, f_L = %s) ----------------'
        % (label, math.exp(tR), tk - tR, fL_mode))
    for n in QT.NAMES:
        say('   %-5s %+.6e' % (n, c[IDX[n]]))
    yR = E.ps_state(tr, tR)[0]
    say('   engine reduced couplings at m_R: lam_h %.6f  lam_hs %.6f  lam_s %.6f ; full running: c_Phi1 %.6f  '
        '(c_pi1R + c_pi2R)/2 %.6f  c_tR + c_qR %.6f' % (yR[6], yR[7], yR[8], c[i_P1], (c[i_p1] + c[i_p2]) / 2,
                                                          c[i_tR] + c[i_qR]))
    out['engine_reduced_mR'] = dict(lam_h=float(yR[6]), lam_hs=float(yR[7]), lam_s=float(yR[8]))
    lam0 = float(c[i_tR] + c[i_qR])
    rho, rhop = float(c[IDX['rho']]), float(c[IDX['rhop']])
    # (i) D6 one-sided condition
    cT_1s = 2 * lam0 - min(rho, rho + rhop)
    out['i'] = dict(lambda0=lam0, rho=rho, rhop=rhop, two_lambda0=2 * lam0, cT_one_sided_D6=cT_1s,
                    D1_threshold_beta=float(c[i_qR]), EFT_edge=2 * lam0,
                    one_sided_at_cT0=bool(rho > 2 * lam0 and rho + rhop > 2 * lam0))
    say('   (i) lambda0 = alpha + beta = %.6f ; rho = %+.6f ; rho\' = %+.6f ; one-sided at c_T = 0 (rho > 2 lambda0): %s ; '
        'D6 needs c_T > %.6f ; D1 needs c_T > beta = %.6f ; EFT boundedness edge 2 lambda0 = %.6f'
        % (lam0, rho, rhop, out['i']['one_sided_at_cT0'], cT_1s, c[i_qR], 2 * lam0))
    # (iii) doublet
    out['iii'] = dict(c_pi1R=float(c[i_p1]), c_pi2R=float(c[i_p2]),
                      label='UP-LIGHT' if c[i_p2] < 0 else 'DOWN-LIGHT')
    say('   (iii) c_pi1R = %+.6f, c_pi2R = %+.6f -> m^2(h_u) - m^2(h_d) = c_pi2R |x|^2 : %s'
        % (c[i_p1], c[i_p2], out['iii']['label']))
    # boundedness of the pieces
    out['pieces'] = dict(
        XR_rank1=float(c[i_tR] + c[i_qR]), XR_spread=float(c[i_tR] + c[i_qR] / 2),
        XL_rank1=float(c[IDX['tL']] + c[IDX['qL']]), XL_spread=float(c[IDX['tL']] + c[IDX['qL']] / 2),
        lam_T=float(c[IDX['TR']]), kappa_T=float(c[IDX['kRR']]), lam_TT=float(c[IDX['TT']]), kappa_Tx=float(c[IDX['kRL']]))
    say('   pieces: X_R (rank one, spread) = (%+.5f, %+.5f) ; X_L = (%+.5f, %+.5f) ; lambda_T = %+.6f ; kappa_T = %+.6f ; '
        'lambda_TT = %+.2e ; kappa_Tx = %+.2e' % tuple(out['pieces'].values()))
    if abs(c[IDX['TR']]) > 0 and c[IDX['TR']] < 0:
        out['pieces']['fubini_S_estimate'] = 8 * math.pi ** 2 / (3 * abs(c[IDX['TR']]))
        say('   the triplet quartic is negative: tree potential unbounded along T; Fubini-type bounce estimate '
            'S ~ 8 pi^2/(3 |lambda_T|) = %.0f' % out['pieces']['fubini_S_estimate'])
    if not scans:
        return out, sol
    # (ii) scans
    out['scans'] = {}
    for M2 in M2s:
        for stab in ((False, True) if (stabilised_scan and M2 == 64.0) else (False,)):
            key = 'M2=%g%s' % (M2, '|stabilised' if stab else '')
            p0 = jl_params(c, 0.0, M2, stab)
            bJ = [bounded('J', jl_params(c, x * lam0, M2, stab), np.random.default_rng(11)) for x in (0.0, 1.0, 3.0)]
            bLR = [bounded('LR', jl_params(c, x * lam0, M2, stab), np.random.default_rng(11)) for x in (0.0, 1.0, 3.0)]
            isb = dict(J=min(bJ) > -1e-12, LR=min(bLR) > -1e-12)
            rows = []
            for x in np.round(np.arange(0.0, 4.0001, 0.05), 2):
                cT = float(x * lam0)
                row = dict(cT_rel=float(x), cT=cT)
                for kind in ('J', 'LR'):
                    r = solve_filtered(kind, jl_params(c, cT, M2, stab), rng, nrand=16)
                    row[kind] = dict(cls=r['cls'], V=r['V'], gap=r['gap'], amb=r['ambiguous'], runaways=r['runaways'],
                                     info={k: v for k, v in (r.get('info') or {}).items() if k in ('cls', 'd', 'side', 't', 'r')})
                rows.append(row)
            def first_sm(kind, primary):
                for row in rows:
                    ok = row[kind]['cls'] == 'SM' and not row[kind]['amb']
                    if primary:
                        ok = ok and isb[kind] and row[kind]['runaways'] == 0
                    if ok:
                        return row['cT']
                return None
            res = dict(bounded=dict(J=bJ, LR=bLR), is_bounded=isb, rows=rows,
                       cTmin_J_primary=first_sm('J', True), cTmin_LR_primary=first_sm('LR', True),
                       cTmin_J_mRscale=first_sm('J', False), cTmin_LR_mRscale=first_sm('LR', False),
                       n_SM_LR=sum(1 for r in rows if r['LR']['cls'] == 'SM' and not r['LR']['amb']),
                       n_SM_J=sum(1 for r in rows if r['J']['cls'] == 'SM' and not r['J']['amb']),
                       runaways_total=sum(r['J']['runaways'] + r['LR']['runaways'] for r in rows))
            out['scans'][key] = res
            say('   (ii) %s: quartic part bounded? J %s (min V4 %.3e), LR %s (min V4 %.3e)'
                % (key, isb['J'], min(bJ), isb['LR'], min(bLR)))
            say('        SM points: J %d/81, LR %d/81 ; runaway starts %d ; c_T,min (primary: global minimum) J %s, LR %s ; '
                '(m_R-scale vacuum) J %s, LR %s'
                % (res['n_SM_J'], res['n_SM_LR'], res['runaways_total'], res['cTmin_J_primary'], res['cTmin_LR_primary'],
                   res['cTmin_J_mRscale'], res['cTmin_LR_mRscale']))
            cls_line = ' '.join('%.2f:%s/%s' % (r['cT_rel'], r['J']['cls'][:2], r['LR']['cls'][:2]) for r in rows[::4])
            say('        classes (c_T/lambda0: J/LR) every 0.2: %s' % cls_line)
    return out, sol


def label_of(out, key='M2=64'):
    s = out['scans'][key]
    cmin = s['cTmin_LR_primary']
    if cmin is None:
        return 'MISALIGNED'
    return 'ALIGNED-NATURAL' if cmin <= C_NAT else 'ALIGNED-TUNED'


def label_secondary(out, key='M2=64'):
    s = out['scans'][key]
    cmin = s['cTmin_LR_mRscale']
    if cmin is None:
        return 'MISALIGNED'
    return 'ALIGNED-NATURAL' if cmin <= C_NAT else 'ALIGNED-TUNED'


say('\n================ central: Test M (LRT, n* = %.6f), f_L = f ================' % NSTAR)
cen, solC = analyse('central', trM, 'f', scans=True, M2s=(64.0, 16.0, 256.0), stabilised_scan=True)
rec['central'] = cen

say('\n================ recorded: f_L = 0 (Test M\'s literal truncation) ================')
cen0, _ = analyse('fL=0', trM, '0', scans=False)
rec['fL0'] = cen0

say('\n================ V1a, V1b: Test M\'s W1a and W1b fits ================')
var = {}
for (lab, kw) in (('W1a', dict(k_tr=E.MPL_RED / 10)), ('W1b', dict(k_tr=E.MPL_RED * 10))):
    vrec = MP['variants'][lab]
    try:
        sV, consV = testM_point(vrec['n'], kw, vrec['Mt'])
        say('  %s: recomputed M_t = %.6f (record %.6f), M_h = %.6f' % (lab, sV['point']['Mt'], vrec['Mt'], sV['point']['Mh']))
        o, _ = analyse('V1' + lab[-1], sV['point']['tr'], 'f', scans=True, M2s=(64.0,))
        o['recomputed'] = dict(Mt=sV['point']['Mt'], Mh=sV['point']['Mh'], Mt_record=vrec['Mt'])
        var['V1' + lab[-1]] = o
    except Exception as ex:
        say('  %s FAILED: %s' % (lab, ex))
        var['V1' + lab[-1]] = dict(error=str(ex))
rec['variants'] = var

# ======================================================================================================================
# 5. decision
# ======================================================================================================================
say('\n================ decision (protocol section 3) ================')
ctrl_ok = all(v.get('ok', False) for v in rec['controls'].values())
say('controls: %s' % {k: v.get('ok') for k, v in rec['controls'].items()})
lab_c = label_of(cen, 'M2=64')
labs = dict(central=lab_c)
for key in ('M2=16', 'M2=256'):
    labs['V2 ' + key] = label_of(cen, key)
for k, o in var.items():
    if 'error' not in o:
        labs[k] = label_of(o, 'M2=64')
    else:
        labs[k] = 'NO-TRAJECTORY'
dl = dict(central=cen['iii']['label'])
for k, o in var.items():
    if 'error' not in o:
        dl[k] = o['iii']['label']
label = lab_c if all(v == lab_c for v in labs.values()) else 'UNDETERMINED'
dlabel = dl['central'] if all(v == dl['central'] for v in dl.values()) else 'UNDETERMINED'
say('vacuum-structure labels: %s -> T2 label %s' % (labs, label))
say('doublet labels: %s -> %s' % (dl, dlabel))
sec = dict(central=label_secondary(cen, 'M2=64'), stabilised=label_secondary(cen, 'M2=64|stabilised'))
say('secondary (m_R-scale vacuum; recorded): %s' % sec)
reading = 'ONE PRINCIPLE SUPPLIES THE VACUUM STRUCTURE' if (label.startswith('ALIGNED') and dlabel == 'UP-LIGHT') else \
    'THE VACUUM STRUCTURE IS NOT SUPPLIED'
rec['decision'] = dict(controls_ok=ctrl_ok, labels=labs, label=label, doublet_labels=dl, doublet=dlabel,
                       secondary=sec, reading=reading, c_nat=C_NAT)
D.save_json('dt2_run.json', rec)
say('\nSUMMARY T2: controls %s ; label %s ; doublet %s ; secondary %s ; reading: %s ; time %.0f s'
    % (ctrl_ok, label, dlabel, sec, reading, time.time() - T0))
