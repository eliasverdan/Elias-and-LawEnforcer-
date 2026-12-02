"""Referee check 5: is leaving the cone 'generic' over the running available? W1's full one-loop flow (running gauge
and Yukawa couplings, P1 at m_R) from Lambda = 1e16 GeV and from 2.435e18 GeV down to m_R, from bounded starts of
several sizes. 'Exit' = V_c(mu) < 0 on one of my 6111 directions (a negative value proves the exit; 'no exit' is only
at the level of this direction set). Also the certificate's bound on the number of e-folds.
Usage: python ref_gw.py"""
import sys, json, time, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import null_space
from ref_lib import Ref, G0, fam_of, MR, K16, margin
sys.stdout.reconfigure(encoding='utf-8')
r = Ref(); K = r.K; n = r.n; w = r.w; t0 = time.time()
P = lambda *a: print(*a, flush=True)
D = np.load('ref_scan_dirs.npz', allow_pickle=True); Pm = D['Pm']; kind = D['kind']; X = D['X']
PT = np.array(w.Pm).T; QE = null_space(PT - np.eye(K), rcond=1e-9)
_rng = np.random.default_rng(3); _pts = [_rng.normal(size=n) for _ in range(90)]
cN = np.linalg.lstsq(np.array([r.p(x) for x in _pts]), np.array([(x @ x) ** 2 / 4 for x in _pts]), rcond=None)[0]
nN = np.linalg.norm(cN)
out = {}
for Lb in (1.0e16, 2.435e18):
    su = w.run_up(MR, dict(G0), fam_of(0.5, 'D'), Lb)
    gL_, famL_ = w.unpack(su.sol(math.log(Lb)))
    N = math.log(Lb / MR)
    # certificate margin along the trajectory, for the direction that is best at m_R
    s, d = r.sd(dict(G0), fam_of(0.5, 'D'))
    q0 = None; mlist = []
    for t in np.linspace(math.log(MR), math.log(Lb), 7):
        g_, fam_ = w.unpack(su.sol(t)); g_ = {k: float(v) for k, v in g_.items()}; fam_ = [{k: float(v) for k, v in f_.items()} for f_ in fam_]
        s_, d_ = r.sd(g_, fam_)
        j = 0                                                # D5_R, with the pseudo-inverse
        A = r.A_fit(Pm[j]); b = Pm[j] * d_; Ap = np.linalg.pinv(A, rcond=1e-9)
        assert np.linalg.norm(A @ (Ap @ b) - b) < 1e-8 * np.linalg.norm(b)
        mlist.append(float(Pm[j] @ s_ - 0.5 * b @ Ap @ b))
    P(f'Lambda = {Lb:.3e} GeV: {N:.2f} e-folds down to m_R; f(Lambda) = {[round(float(x["f"]), 3) for x in famL_]}, g = {[round(float(v), 4) for v in gL_.values()]}; '
      f'D5 margin along the trajectory (m_R to Lambda): {[round(x, 3) for x in mlist]}')
    mmin = min(mlist)
    P(f'   bound: V(D5) falls by at least {mmin:.3f}/(16 pi^2) per e-fold, so a start with V(D5) <= {mmin * N / K16:.4f} at Lambda must exit before m_R '
      f'(norm coupling lambda_N <= {4 * mmin * N / K16:.3f}); and a start with V(D5) = v lasts at most {K16 / mmin:.0f} v e-folds')
    rng = np.random.default_rng(2026 + int(math.log10(Lb)))
    for eps in (0.3, 1.0):
        for lam in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0):
            cnt = {'exit': 0, 'no exit': 0, 'blow-up': 0}; labs = {}; tried = 0; got = 0; exits_at = []
            while got < 24 and tried < 4000:
                tried += 1
                eta = QE @ rng.normal(size=QE.shape[1]); c0 = lam * (cN + eps * nN * eta / np.linalg.norm(eta))
                if (Pm @ c0).min() <= 0: continue
                got += 1
                def rhs(t, c):
                    g_, fam_ = w.unpack(su.sol(t)); return w.beta_c(c, g_, fam_)
                ev = lambda t, c: (Pm @ c).min()
                ev.terminal = True; ev.direction = -1
                big = lambda t, c: np.linalg.norm(c) - 1e4
                big.terminal = True
                sol = solve_ivp(rhs, (math.log(Lb), math.log(MR)), c0, method='LSODA', rtol=1e-8, atol=1e-12, events=[ev, big])
                if sol.status == 1 and len(sol.t_events[0]):
                    cnt['exit'] += 1; j = int(np.argmin(Pm @ sol.y[:, -1])); labs[str(kind[j])] = labs.get(str(kind[j]), 0) + 1
                    exits_at.append(math.log(Lb) - sol.t[-1])
                elif sol.status == 1: cnt['blow-up'] += 1
                else: cnt['no exit'] += 1
            P(f'   starts lam (cN + {eps} |cN| eta), lam = {lam}: accepted {got} of {tried} draws; {cnt}; first negative direction by kind {labs}; '
              f'e-folds to exit: ' + (f'{min(exits_at):.2f} to {max(exits_at):.2f}' if exits_at else '-'))
            out[f'{Lb:.3e}_{eps}_{lam}'] = dict(cnt=cnt, labs=labs, accepted=got, tried=tried)
json.dump(out, open('ref_gw.json', 'w'))
P('sec', round(time.time() - t0, 1))
