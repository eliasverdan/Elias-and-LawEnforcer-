"""psg3_scalar_trace.py -- Test PSG, PSG-3 optional item (31 Oct 2026): the Majorana field's own fluctuation trace.

M_S^2(H) = Hess_x V_F(H) / f(0): the Hessian of the fermion-induced potential V_F = sum_k F(sigma_k^2) in the 72 real
coordinates of H (orthonormal in Re tr X^dag Y), divided by the kinetic coefficient (Gamma_F's a4 kinetic term is
(f0/2)||dH||^2 in the units where V_F = sum F, i.e. f(0)/2 per real coordinate pair -> canonical mass^2 = Hess/f(0)).
Claim: V_F is U(8)-invariant, so Hess V_F(W H W^T) = O_W Hess V_F(H) O_W^T with O_W orthogonal: every spectral
functional of M_S^2 is U(8)-invariant and Fact 1 closes its eta part.  Checked numerically (spectra at H and W H W^T).
Li direction: the scalar trace S_S = -(1/2) sum_i F(lambda_i) (statistics weight per real mode) at D5 against S8, E.
Run:  python psg3_scalar_trace.py  (writes psg3_scalar_output.txt)
"""
import numpy as np, io, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import psg_common as pc

buf = io.StringIO()
def say(s=''):
    print(s); buf.write(s + '\n')
rng = np.random.default_rng(31801)

def gradVF(x, cut):
    H = pc.H_of_x(x); F, dF = pc.CUTOFFS[cut]['F'], pc.CUTOFFS[cut]['dF']
    G = H @ pc.dag(H); lam, U = np.linalg.eigh(G); lam = np.clip(lam, 0, None)
    return pc.grad_x((U * dF(lam)) @ pc.dag(U) @ H)

def hess(H, cut, h=1e-5):
    x = pc.x_of_H(H); Hm = np.zeros((72, 72))
    for k in range(72):
        e = np.zeros(72); e[k] = h
        Hm[:, k] = (gradVF(x + e, cut) - gradVF(x - e, cut)) / (2 * h)
    return 0.5 * (Hm + Hm.T)

def rand_U(n):
    Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); Q, R = np.linalg.qr(Z)
    return Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))

refs = pc.ref_points()
for cut in ('exp', 'cubic'):
    f0 = float(pc.CUTOFFS[cut]['f'](0.0)); F = pc.CUTOFFS[cut]['F']
    for M in (1e-2, 0.3):
        H = pc.rand_H(rng) * np.sqrt(M); W = rand_U(8)
        s1 = np.sort(np.linalg.eigvalsh(hess(H, cut))); s2 = np.sort(np.linalg.eigvalsh(hess(W @ H @ W.T, cut)))
        say(f'{cut:5s} M = {M:g}: Hessian spectrum of V_F at H vs W H W^T (random W in U(8)): max dev {np.max(np.abs(s1 - s2)):.1e}'
            f' (spectral range [{s1[0]:+.4f}, {s1[-1]:+.4f}])')
        vals = {}
        for nm in ('D5', 'E', 'S8', 'sextet Pf!=0'):
            lam = np.linalg.eigvalsh(hess(refs[nm] * np.sqrt(M), cut)) / f0
            vals[nm] = float(-0.5 * np.sum(F(lam)))
        say(f'      S_S = -(1/2) sum F(lambda): D5 {vals["D5"]:+.8f}, E {vals["E"]:+.8f} (E - D5 = {vals["E"] - vals["D5"]:+.1e}), '
            f'S8 {vals["S8"]:+.8f} (S8 - D5 = {vals["S8"] - vals["D5"]:+.3e}: {"D5 lower (Li-directed)" if vals["S8"] > vals["D5"] else "S8 lower (anti-Li)"}), '
            f'sextet - D5 = {vals["sextet Pf!=0"] - vals["D5"]:+.1e}')
say('Reading: the scalar trace is U(8)-invariant (spectra agree to the finite-difference error), so it cannot carry eta;')
say('at fixed norm its Hessian contains the uniform 2F\'(0) partner slope (PSL sec. 0), so its eigenvalues sit near')
say('2F\'(0)/f(0) < 0 (tachyonic at the cutoff scale) and the trace is evaluated off any controlled regime.')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'psg3_scalar_output.txt'), 'w').write(buf.getvalue())
