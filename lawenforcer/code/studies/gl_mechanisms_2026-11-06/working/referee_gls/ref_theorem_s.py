"""Referee (GL-S), item 3 follow-up: which coupling sources the second-order column asymmetry at f = 0?
Runs at the E1 parameters (Lambda_b 1e16, lambda_N 0.6219327719, pattern D) with f = 0 and
 (a) y = 0.7369 (F(0.5)'s y), s = 0;  (b) y = 0, s = -0.3065 (F(0.5)'s s);  (c) y = 0.7369, s = -0.3065.
Reports the eigenvalues of the column asymmetry A(c(mu*)) (as in ref_theorem.py) and Delta_ii.
Usage: python ref_theorem_s.py"""
import sys, math, pathlib
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_lib as rl

M = rl.Model(with_sigma=True, beta_cache=HERE / 'ref_beta_sigma.pkl', verbose=False)
M.setup_sectors()
C = M.C; nP = C.nc['P']
S = np.zeros((64, 64), complex)
for k in range(64):
    z = np.zeros(64, complex); z[k] = 1.0
    P_ = np.tensordot(z[:nP], C.B['P'], axes=1)[:, ::-1]
    S_ = np.tensordot(z[nP:], C.B['S'], axes=1)[:, :, :, ::-1]
    S[:, k] = np.concatenate([C.B['P'].reshape(nP, -1).conj() @ P_.reshape(-1), C.B['S'].reshape(60, -1).conj() @ S_.reshape(-1)])
kup = [k for k in M.secs if abs(k[1]) < 1e-6 and abs(k[0] - M.Yup) < 1e-6][0]
Qup = M.secs[kup]
def asym(c):
    Mh = M.herm_block(c)[0]
    A = Qup.conj().T @ (Mh - S.conj().T @ Mh @ S) @ Qup
    return np.linalg.eigvalsh(0.5 * (A + A.conj().T))
for lab, y, s in (('(a) y = 0.7369, s = 0', 0.7369293404652495, 0.0), ('(b) y = 0, s = -0.3065', 0.0, -0.30650079237673233),
                  ('(c) y = 0.7369, s = -0.3065', 0.7369293404652495, -0.30650079237673233)):
    fam0 = [{'f': 0.0, 'y': 0.0, 's': 0.0}, {'f': 0.0, 'y': 0.0, 's': 0.0}, {'f': 0.0, 'y': y, 's': s}]
    su = M.run_up(fam0, 1e16); sd = M.run_down(su, 0.6219327719 * M.cN, 1e16); G = M.gw(sd, su, 1e16)
    c = G['cs']
    an = M.analyze(c)
    print(f"f = 0, {lab}: A(c(mu*)) eigenvalues {np.array2string(asym(c), precision=3)}; Delta_ii(mu*) {an['Delta_ii']:+.3e}; "
          f"Delta_ii(m_R) {M.analyze(sd.sol(math.log(rl.MR)))['Delta_ii']:+.3e}", flush=True)
