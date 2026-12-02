"""Referee (GL-S), item 3: the (ii) THEOREM (R4). Own code.
Column swap S: Phi[al,a] -> Phi[al,1-a], Sigma[i,j,al,a] -> Sigma[i,j,al,1-a] (a unitary map on the 64 complex Phi+Sigma
coordinates; it maps the up-type colour-singlet sector onto the down-type one). For a coefficient vector c, the
column asymmetry of the colour-singlet doublet block at D5 is A(c) = Q_up^dag (M_h(c) - S^dag M_h(c) S) Q_up
(M_h the complex Hermitian form of V_4''(n_D5)); the THEOREM's premise is A >= 0 (then lambda_min(up) >= lambda_min(dn)).
Checks:
 1. first-order structure of every part of the beta functional at a test point (couplings at m_R, an F fit,
    c = lambda N): gauge box, anomalous dimensions on N, scalar loop linear in a perturbation (expected 24 lambda x
    asymmetry, no other asymmetric source), fermion box (expected: zero on the down block, NSD on the up block);
 2. second-order sources: the asymmetry of 1/2 Gm(dc, dc') for the generated gauge and fermion parts;
 3. along own RG trajectories: A(c(mu)) at mu*, its minimum eigenvalue, against runs with f = 0 (no box).
Usage: python ref_theorem.py"""
import sys, json, math, time, pathlib
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_lib as rl

t0 = time.time()
M = rl.Model(with_sigma=True, beta_cache=HERE / 'ref_beta_sigma.pkl', verbose=False)
M.setup_sectors()
C = M.C
nP = C.nc['P']
# column swap on complex coordinates
def zvec_to_tensors(z):
    return np.tensordot(z[:nP], C.B['P'], axes=1), np.tensordot(z[nP:], C.B['S'], axes=1)
S = np.zeros((64, 64), complex)
for k in range(64):
    z = np.zeros(64, complex); z[k] = 1.0
    P_, S_ = zvec_to_tensors(z)
    P2 = P_[:, ::-1]; S2 = S_[:, :, :, ::-1]
    zP = C.B['P'].reshape(nP, -1).conj() @ P2.reshape(-1)
    zS = C.B['S'].reshape(60, -1).conj() @ S2.reshape(-1)
    S[:, k] = np.concatenate([zP, zS])
assert np.allclose(S.conj().T @ S, np.eye(64), atol=1e-12)
kup = [k for k in M.secs if abs(k[1]) < 1e-6 and abs(k[0] - M.Yup) < 1e-6][0]
kdn = [k for k in M.secs if abs(k[1]) < 1e-6 and abs(k[0] + M.Yup) < 1e-6][0]
Qup, Qdn = M.secs[kup], M.secs[kdn]
# S maps the up sector into the down sector
print(f'S maps up -> down sector: |P_dn S Q_up| / |S Q_up| = {np.linalg.norm(Qdn @ Qdn.conj().T @ S @ Qup) / np.linalg.norm(S @ Qup):.12f}')
Pphi = np.zeros((64, 64)); Pphi[:nP, :nP] = np.eye(nP)

def asym(c):
    Mh, Mhol, _ = M.herm_block(c)
    A = Qup.conj().T @ (Mh - S.conj().T @ Mh @ S) @ Qup
    A = 0.5 * (A + A.conj().T)
    return np.linalg.eigvalsh(A), A

def red(c):
    """phase-independent reduced (phi, sigma) entries of the up and down blocks: m_pp, m_ss, |m_ps|."""
    Mh, _, _ = M.herm_block(c)
    out = {}
    for nm, Q in (('up', Qup), ('dn', Qdn)):
        P = Q @ Q.conj().T
        Pp = Pphi @ P; Ps = P - Pp
        mpp = np.real(np.trace(Pp @ Mh)) / 2; mss = np.real(np.trace(Ps @ Mh)) / 2
        mps = math.sqrt(max(np.real(np.trace(Pp @ Mh @ Ps @ Mh)) / 2, 0.0))
        out[nm] = (mpp, mss, mps)
    return out

def fmt(ev):
    return '[' + ', '.join(f'{x:+.3e}' for x in ev) + ']'

# ---------------- 1. first-order structure at a test point
fit = rl.fit_general(0.5, 0.5)
fam = [{'f': 0.5681, 'y': 0.0, 's': 0.0}, {'f': 0.5681, 'y': 0.0, 's': 0.0}, {'f': 0.5681, 'y': fit['y'], 's': fit['s']}]
g = dict(rl.G0)
lam = 0.8
c0 = lam * M.cN
sc, ga, fe, an = M.beta.parts(c0, g, fam)
print('\n1. first-order structure (couplings at m_R, F(0.5), D 0.5681, c = 0.8 N); eigenvalues of the column asymmetry A:')
for nm, v in (('boundary lambda N', c0), ('gauge box 3/2 g^4 T', ga), ('anomalous dims (deg.gamma) c0', an),
              ('scalar loop 1/2 Gm(c0,c0)', sc), ('fermion box -y^4 F', fe)):
    ev, A = asym(v)
    print(f'   {nm:32s}: A eigenvalues {fmt(ev)}  (block scale {np.abs(M.herm_block(v)[0]).max():.2e})')
evf, Af = asym(fe)
# the fermion part on the down block alone
Mh_f = M.herm_block(fe)[0]
print(f'   fermion box on the down block: max |entry| {np.abs(Qdn.conj().T @ Mh_f @ Qdn).max():.2e}; on the up block eigenvalues '
      f'{fmt(np.linalg.eigvalsh(Qup.conj().T @ Mh_f @ Qup))}')
# linear scalar-loop response to the fermion-box asymmetry: Gm(c0, dc) asymmetry vs 24 lambda x asym(dc)
lin = np.einsum('mkl,k,l->m', M.beta.Gm, c0, fe)          # = linear term of 1/2 Gm(c,c) at c = c0 + fe (Gm symmetric)
evl, Al = asym(lin)
print(f'   scalar loop linear in the fermion part: |A(Gm(c0, dc)) - 24 lambda A(dc)| / |A(dc)| = '
      f'{np.abs(Al - 24 * lam * Af).max() / np.abs(Af).max():.2e}')
for nm, v in (('gauge', ga), ('anomalous', an)):
    lin = np.einsum('mkl,k,l->m', M.beta.Gm, c0, v)
    print(f'   scalar loop linear in the {nm} part: A eigenvalues {fmt(asym(lin)[0])}')
# ---------------- 2. second-order sources
print('\n2. second-order scalar-loop sources 1/2 Gm(dc, dc\'): eigenvalues of A')
for nm1, v1 in (('gauge', ga), ('fermion', fe), ('anomalous', an)):
    for nm2, v2 in (('gauge', ga), ('fermion', fe)):
        v = 0.5 * np.einsum('mkl,k,l->m', M.beta.Gm, v1, v2)
        print(f'   {nm1:9s} x {nm2:8s}: {fmt(asym(v)[0])}')
# ---------------- 3. along trajectories
print('\n3. along own RG trajectories (Lambda_b = 1e16): A(c(mu)) eigenvalues and reduced blocks')
cases = [(0.6219327719, 0.5681, 'D', rl.fit_general(0.5, 0.5), 'F(0.5)'),
         (0.6219327719, 0.5681, 'D', rl.fit_general(0.0, 0.5), "F'(0.5)"),
         (0.6219327719, 0.0, 'D', rl.fit_general(0.5, 0.5), 'F(0.5), f = 0'),
         (1.0, 1e-3, 'H', rl.fit_general(0.3, 0.3), 'F(0.3), (1e-3, H)'),
         (1.0, 0.0, 'H', rl.fit_general(0.3, 0.3), 'F(0.3), f = 0'),
         (0.6219327719, 0.0, 'D', dict(y=rl.YT, s=0.0), 'y = W1, s = 0, f = 0')]
res = []
for lN, fm, pat, ft, lab in cases:
    fam0 = [{'f': fm * rl.PATS[pat][i], 'y': (ft['y'] if i == 2 else 0.0), 's': (ft['s'] if i == 2 else 0.0)} for i in range(3)]
    su = M.run_up(fam0, 1e16)
    sd = M.run_down(su, lN * M.cN, 1e16)
    G = M.gw(sd, su, 1e16)
    for nm, mu in (('mustar', G['mustar']), ('mR', rl.MR)):
        c = sd.sol(math.log(mu))
        ev, A = asym(c)
        an_ = M.analyze(c)
        rd = red(c)
        print(f"   {lab:22s} {nm:6s}: A eig {fmt(ev)}; Delta_ii {an_['Delta_ii']:+.3e}; up (pp, ss, |ps|) "
              f"({rd['up'][0]:.6f}, {rd['up'][1]:.6f}, {rd['up'][2]:.2e}) dn ({rd['dn'][0]:.6f}, {rd['dn'][1]:.6f}, {rd['dn'][2]:.2e})")
        res.append(dict(case=lab, scale=nm, A_eig=ev.tolist(), Delta_ii=an_['Delta_ii'], red=rd))
json.dump(res, open(HERE / 'ref_theorem.json', 'w'), indent=1, default=float)
print(f'done in {time.time() - t0:.0f} s')
