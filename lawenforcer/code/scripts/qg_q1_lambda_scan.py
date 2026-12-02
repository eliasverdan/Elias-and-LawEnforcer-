"""Q1 addendum: is the physical Euclideanisation a polarisation only at the DeWitt value lambda = -1/2?
Analytic claim: on the (h00, s) block in the orthonormal basis {diag(1,0,0,0), diag(0,1,1,1)/sqrt3},
G_eta = [[1+l, -sqrt3 l], [-sqrt3 l, 1+3l]], G_delta = same with +sqrt3 l; trace 2+4l, det 1+4l;
at l = -1/2 both have eigenvalues +-1, so Q_E = |G_delta| = 1 and R_phys = G_eta (an involution). All prints prefixed '##'."""
import json, numpy as np
np.set_printoptions(precision=4, suppress=True, linewidth=170)
def P(*a): print("##", *a, flush=True)
eta = np.diag([1.0, -1.0, -1.0, -1.0]); delta = np.eye(4)
pairs = [(m, n) for m in range(4) for n in range(m, 4)]
Bv = []
for (m, n) in pairs:
    E = np.zeros((4, 4))
    if m == n: E[m, m] = 1.0
    else: E[m, n] = E[n, m] = 1 / np.sqrt(2)
    Bv.append(E)
def gram(g, lam): return np.array([[np.trace(g @ a @ g @ b) + lam * np.trace(g @ a) * np.trace(g @ b) for b in Bv] for a in Bv])
out = {}
for lam in (-1.0, -0.75, -0.6, -0.5, -0.4, -0.3, -0.2, 0.0):
    Ge, Gd = gram(eta, lam), gram(delta, lam)
    w, U = np.linalg.eigh(Gd); QE = U @ np.diag(np.abs(w)) @ U.T
    R = np.linalg.solve(Ge, QE); dev = np.linalg.norm(R @ R - np.eye(10))
    ev = np.sort(np.linalg.eigvals(R).real)
    b = np.array([[1,0,0,0],[0,1,1,1]]) / np.array([[1],[np.sqrt(3)]]); 
    lap = np.zeros(10); lap[pairs.index((0,0))] = 1
    tr3 = np.zeros(10); tr3[[pairs.index((i,i)) for i in (1,2,3)]] = 1/np.sqrt(3)
    B = np.array([lap, tr3]).T; Gb = B.T @ Ge @ B
    P(f"lambda = {lam:5.2f}: ||R_phys^2 - 1|| = {dev:.2e}; eigenvalues of R_phys {np.round(ev, 3)}; (h00,s)-block G_eta = {np.round(Gb, 3).tolist()} (analytic [[1+l,-sqrt3 l],[-sqrt3 l,1+3l]] = {np.round([[1+lam, -np.sqrt(3)*lam],[-np.sqrt(3)*lam, 1+3*lam]], 3).tolist()}), trace {np.trace(Gb):.3f}, det {np.linalg.det(Gb):.3f}")
    out[str(lam)] = dict(dev=float(dev), ev=ev.tolist())
json.dump(out, open("../results/qg_q1_lambda_scan.json", "w"), indent=1)
P("saved ../results/qg_q1_lambda_scan.json")
