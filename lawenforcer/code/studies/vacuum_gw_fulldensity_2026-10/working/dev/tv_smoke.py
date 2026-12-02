"""Pre-freeze tests for tv_check (TV_FROZEN.txt). Synthetic planes, and the code paths of parts A, B and C at
kappa = 1.0225 (in no grid of the check), part C on the bidoublet test's saved record-model state with a stand-in
U = P_u and a two-node flow (mu0 and t*): nothing of the check's deciding numbers is computed.
Usage: python dev/tv_smoke.py <plane|AB|C> > dev/tv_smoke_<part>_run<k>_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '12')
os.environ.setdefault('OMP_NUM_THREADS', os.environ['OPENBLAS_NUM_THREADS'])
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
os.environ['TV_RUN'] = 'smoke'
import tv_check as TV  # noqa: E402
import numpy as np  # noqa: E402
BC, F23 = TV.BC, TV.F23
T0 = time.time()
BD_SCR = pathlib.Path(str(_REPO / "scratch/bd_tensors"))
part = sys.argv[1]
if part == 'plane':
    rng = np.random.default_rng(5)
    worst = 0.0
    kinds = {}
    for i in range(200):
        Q, d = np.exp(rng.uniform(-3, 0)), np.exp(rng.uniform(-3, 0))
        k = rng.uniform(-1.5, 1.5)*4*np.sqrt(Q*d)
        mH2, mu2 = -np.exp(rng.uniform(-3, 0)), (-np.exp(rng.uniform(-3, 0)) if i % 3 else np.exp(rng.uniform(-3, 0)))
        pl = TV.plane(Q, k, d, mH2, mu2)
        if pl['global_name'] == 'UNBOUNDED':
            kinds['UNBOUNDED'] = kinds.get('UNBOUNDED', 0) + 1
            continue
        rg = TV.plane_range(pl)
        bb = TV.plane_brute(Q, k, d, mH2, mu2, rg, rg)
        rel = abs(bb[0] - pl['global_V'])/max(abs(pl['global_V']), 1e-300)
        worst = max(worst, rel)
        kinds[pl['global_name']] = kinds.get(pl['global_name'], 0) + 1
        if rel > 1e-6:
            print('MISMATCH', i, Q, k, d, mH2, mu2, pl, bb)
    print(f'200 random planes: worst |analytic - grid| / |V| = {worst:.2e}; global kinds {kinds}')
    # the tuned case's identities
    Q, k, d, rho = 0.146, 0.839, 0.0524, 0.1
    pl = TV.plane(Q, k, d, -2*Q*rho**2, -k*rho**2)
    print('tuned identities: D5 V', pl['points']['D5']['V'], 'vs -Q rho^4', -Q*rho**4, '| doublet V',
          pl['points']['doublet']['V'], 'vs -k^2 rho^4/(16 d)', -k*k*rho**4/(16*d), '| D5 dV/dP', pl['points']['D5']['dVdP'],
          '| d_eff', pl['d_eff'], 'vs d - k^2/(16Q)', d - k*k/(16*Q))
elif part == 'AB':
    TV.part_A(kas=[1.0225], name='smokeA')
    TV.part_B(kas=[1.0225], name='smokeB')
elif part == 'C':
    d = np.load(BD_SCR/'bd_lam_tD5_1.022500.npz')
    S = F23.setup_fd(1.0225, model='record')
    eng, Y0, ker = S['eng'], S['Y0'], S['ker']
    ndir = TV.SCR/'tv_nodes'/'smoke_record_1.022500'
    ndir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(ndir/'node_00.npz', lam=S['lam0'], Y=S['Y0'], g=S['g0'], M=F23.PU, t=np.array(0.0))
    U = F23.PU.copy()
    t_s = float(d['t'])
    np.savez_compressed(ndir/'tstar.npz', lam=d['lam'], Y=d['Y'], g=d['g'], M=U, t=np.array(t_s))
    nodes = [dict(t=0.0, R_D5=None, file=str(ndir/'node_00.npz')), dict(t=t_s, R_D5=0.0, file=str(ndir/'tstar.npz'))]
    st = (d['lam'], d['Y'], d['g'], U, t_s, BC.R80(BC.XD5, BC.Lmat(d['lam'])), 0)
    del S
    out = TV.analyse_C('Honly', 1.0225, eng, Y0, ker, nodes, st, ms=True)
    for k_ in ('label', 'own_scale', 'ratio_tree_own', 'ratio_tree_one_scale', 'ratio_loop_own', 'd_eff_tstar',
               'D5_with_tuned_masses', 'm_u2_mu0'):
        v = out.get(k_)
        if k_ == 'own_scale' and v is not None:
            v = {kk: vv for kk, vv in v.items() if kk != 'history'} | dict(n_history=len(v.get('history', [])))
        print(k_, v)
    ms = out.get('multistart_mustar') or {}
    print('multistart', {k_: ms.get('arena', {}).get(k_) for k_ in ('n', 'n_orbit', 'n_bad', 'GLOBAL')},
          ms.get('competitor', {}) and {k_: v for k_, v in ms['competitor'].items() if k_ != 'cls'})
print(f'done [{time.time() - T0:.0f} s]')
