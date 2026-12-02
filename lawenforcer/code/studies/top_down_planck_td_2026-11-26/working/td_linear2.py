"""TD C3d: corrected version of td_linear.py. td_linear.py projected with the Monte-Carlo sphere metric G, in which the
linearised flow is self-adjoint only to 3e-3; the singlet then leaks ~3e-3 lamN into the other eigenspaces and swamps
sigma <= 1e-2 (its eigen-space ratios of 1.000 are that artefact). Here c is decomposed EXACTLY in the eigenbasis of
J = 2 A3(cN, .) (c = sum_i a_i v_i, a = V^-1 c), which needs no metric. Runs UP from lamN0 = 0.2 at m_R, 128 content.
Usage: py -3.11 td_linear2.py > td_linear2_output.txt"""
import os, sys, math
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
RG = os.path.abspath(os.path.join(HERE, '..', '..', 'vacuum_selection_audit_2026-11-24', 'working', 'rg'))
os.chdir(RG); sys.path.insert(0, RG)
import numpy as np
from scipy.integrate import solve_ivp
import rge as R

rng = np.random.default_rng(778)
A3 = R.A3; cN = R.cN.copy(); K = R.K; f0 = R.pattern('D', 0.5681)
J = np.einsum('kmn,n->km', A3, cN) + np.einsum('knm,n->km', A3, cN)
w, V = np.linalg.eig(J); w = w.real; V = V.real
Vinv = np.linalg.inv(V)
groups = {544: np.where(np.abs(w - 544) < 1e-3)[0], 288: np.where(np.abs(w - 288) < 1e-3)[0],
          24: np.where(np.abs(w - 24) < 1e-3)[0]}
print({k_: len(v_) for k_, v_ in groups.items()}, "cond(V) =", f"{np.linalg.cond(V):.2e}")
i544 = groups[544][0]
scale544 = (Vinv @ cN)[i544]          # coefficient of cN on its own eigenvector


# eig's eigenvector matrix is numerically singular on the degenerate spaces (cond ~1e17): use the exact spectral
# projectors from the minimal polynomial (J has the three eigenvalues 544, 288, 24), as the audit's taskC3 did.
I37 = np.eye(37)
P = {544: (J - 288 * I37) @ (J - 24 * I37) / ((544 - 288) * (544 - 24)),
     288: (J - 544 * I37) @ (J - 24 * I37) / ((288 - 544) * (288 - 24)),
     24: (J - 544 * I37) @ (J - 288 * I37) / ((24 - 544) * (24 - 288))}
print("projector checks: |P544 cN - cN| =", float(np.abs(P[544] @ cN - cN).max()),
      " |sum P - 1| =", float(np.abs(P[544] + P[288] + P[24] - I37).max()),
      " |P24^2 - P24| =", float(np.abs(P[24] @ P[24] - P[24]).max()))
ncN = np.linalg.norm(cN)


def coeffs(c):
    lam = (cN @ (P[544] @ c)) / (cN @ cN)
    return lam, {k_: np.linalg.norm(P[k_] @ c) / ncN for k_ in (288, 24)}


def rhs(t, z, gauge):
    u = z[:6]; c = z[6:]
    if gauge:
        g4, g2, f, y = u[0], u[1], u[2:5], u[5]
        bf, by = R.yuk_rhs(g4, g2, f, y)
        return np.concatenate([np.array([-R.BG['4'] * g4 ** 3, -R.BG['R'] * g2 ** 3, *bf, by]) / K,
                               R.beta_c(c, g4, g2, g2, f, y) / K])
    return np.concatenate([np.zeros(6), np.einsum('kmn,m,n->k', A3, c, c) / K])


lam0 = 0.2
print(f"start lamN0 = {lam0}: c0 = lam0 (cN + sigma e), e random in one eigenspace (coefficient norm 1 in units of cN);")
print("printed: (component/lamN) at lamN = 3 and 30 divided by its start value; linear predictions (30/0.2)^((e-272)/272):"
      f" rank-4 {(150) ** (-248 / 272):.4f}, rank-2 {(150) ** (16 / 272):.4f}")
for gauge in (False, True):
    print("=" * 100)
    print("GAUGE + YUKAWA" if gauge else "SCALAR ONLY")
    for ev_ in (24, 288):
        for sig in (1e-3, 1e-2, 0.1, 0.3):
            rows = []
            for rep in range(4):
                e = P[ev_] @ rng.normal(size=37)
                e *= ncN / np.linalg.norm(e)
                c0 = lam0 * (cN + sig * e)
                z0 = np.concatenate([[R.G4_0, R.G2_0, *f0, R.Y_0], c0])
                stop = lambda t, z: 200 - np.max(np.abs(z[6:])); stop.terminal = True
                sol = solve_ivp(lambda t, z: rhs(t, z, gauge), (0, 40), z0, method='DOP853', rtol=1e-11, atol=1e-15,
                                events=stop, dense_output=True)
                ts = np.linspace(0, sol.t[-1], 4000)
                cs = [coeffs(sol.sol(t)[6:]) for t in ts]
                lam = np.array([q[0] for q in cs])
                rel4 = np.array([q[1][24] / q[0] for q in cs]); rel2 = np.array([q[1][288] / q[0] for q in cs])
                rel = rel4 if ev_ == 24 else rel2
                other = rel2 if ev_ == 24 else rel4
                out = []
                for tgt in (3.0, 30.0):
                    j = np.searchsorted(lam, tgt)
                    out.append(rel[j] / rel[0] if j < len(lam) else float('nan'))
                j = np.searchsorted(lam, 30.0)
                out.append(other[j] if j < len(lam) else float('nan'))
                rows.append(out)
            rows = np.array(rows)
            print(f"  eigenspace {ev_:3d} sigma {sig:5.3f}: ratio at lamN 3: {np.round(rows[:, 0], 4).tolist()}; at 30: "
                  f"{np.round(rows[:, 1], 4).tolist()}; other-space rel. comp. at 30: {np.round(rows[:, 2], 5).tolist()}")
print("done")
