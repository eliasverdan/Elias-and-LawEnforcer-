# Precompute the one-loop beta-function coefficient tensors on the 37-invariant basis by
# evaluating the functional beta at random field points and projecting by least squares.
import numpy as np, pickle, time, sys
import model as m
from generic import beta_Y
t0 = time.time()
basis = [m.Inv(*a) for a in pickle.load(open('basis37.pkl', 'rb'))]
NB = len(basis); NP = 110
rng = np.random.default_rng(11)
xs = rng.normal(size=(NP, m.NX))
E = np.eye(m.NX)
gE = [I.valgrad(E)[1] for I in basis]            # g_k(e_i): (128,128)
Imat = np.zeros((NP, NB)); T = np.zeros((NP, NB, NB))
grp = np.array(m.GROUPS)
pairs = ['44', 'LL', 'RR', '4L', '4R', 'LR']
Gt = {p: np.zeros(NP) for p in pairs}
T40 = np.zeros(NP); T22 = np.zeros(NP); T04 = np.zeros(NP)
# anomalous-dimension matrices
Ys_f = m.Ys_of([1, 0, 0], 0.0); Ys_y = m.Ys_of([0, 0, 0], 1.0)
Gam = {'f': np.real(np.einsum('iab,jab->ij', Ys_f.conj(), Ys_f)), 'y': np.real(np.einsum('iab,jab->ij', Ys_y.conj(), Ys_y))}
for g in '4LR':
    Gam[g] = 3*sum(th @ th for th, gg in zip(m.THETAS, m.GROUPS) if gg == g)
for k, v in Gam.items():
    d = np.diag(v); print("Gamma[%s]: diag R %.6f  L %.6f  Phi %.6f ; offdiag max %.1e" % (k, d[0], d[60], d[120], np.max(np.abs(v-np.diag(d)))))
W = {c: np.zeros((NP, NB)) for c in Gam}
def trF(M):
    MM = M @ M.conj().T; return np.real(np.trace(MM @ MM))
maxsymerr = 0
for p in range(NP):
    x = xs[p]
    Hs = np.zeros((NB, m.NX, m.NX))
    xp = np.vstack([x+E, x-E])
    for k, I in enumerate(basis):
        v, g = I.valgrad(xp)
        Hs[k] = ((g[:m.NX]-g[m.NX:])/2 - gE[k]).T
        maxsymerr = max(maxsymerr, np.max(np.abs(Hs[k]-Hs[k].T)))
        v0, g0 = I.valgrad(x)
        Imat[p, k] = v0[0]
        for c in Gam: W[c][p, k] = x @ Gam[c] @ g0[0]
    T[p] = 0.5*np.einsum('mij,nij->mn', Hs, Hs)
    V = np.array([th @ x for th in m.THETAS]); M2 = V @ V.T
    for pr in pairs:
        a, b = pr
        blk = M2[np.ix_(grp == a, grp == b)]
        Gt[pr][p] = np.sum(blk**2)*(1 if a == b else 2)
    A, B = m.MF_blocks(x)
    T40[p] = trF(A); T04[p] = trF(B); T22[p] = trF(A+B)-T40[p]-T04[p]
    assert abs(trF(A-B)-trF(A+B)) < 1e-8*trF(A+B)
    assert abs(trF(2*A+B)-(16*T40[p]+4*T22[p]+T04[p])) < 1e-8*trF(2*A+B)
    if p % 10 == 0: print("point", p, "%.0fs" % (time.time()-t0), flush=True)
print("Hessian symmetry error:", maxsymerr)
def proj(target, name):
    co, *_ = np.linalg.lstsq(Imat, target, rcond=None)
    res = np.max(np.abs(Imat @ co-target))/max(np.max(np.abs(target)), 1e-300)
    return co, res
out = {}
A3 = np.zeros((NB, NB, NB)); worst = 0
co, *_ = np.linalg.lstsq(Imat, T.reshape(NP, -1), rcond=None)
res = np.max(np.abs(Imat @ co-T.reshape(NP, -1)))/np.max(np.abs(T))
A3 = co.reshape(NB, NB, NB)     # A3[k,m,n]
print("scalar part 1/2 tr(V''_m V''_n): max rel residual off the 37-basis: %.2e" % res)
out['A3'] = A3
for pr in pairs:
    out['G'+pr], r = proj(Gt[pr], pr); print("vector piece %s residual %.2e" % (pr, r))
for nm, arr in [('Y40', T40), ('Y22', T22), ('Y04', T04)]:
    out[nm], r = proj(arr, nm); print("fermion piece %s residual %.2e" % (nm, r))
for c in Gam:
    co, *_ = np.linalg.lstsq(Imat, W[c], rcond=None)
    r = np.max(np.abs(Imat @ co-W[c]))/np.max(np.abs(W[c]))
    out['D'+c] = co      # (x Gam grad I_m) = sum_k co[k,m] I_k
    print("anomalous-dim piece %s residual %.2e" % (c, r))
# norm-only vector
N2 = (0.5*np.sum(xs**2, axis=1))**2
out['cN'], r = proj(N2, 'N2'); print("norm^2 in basis residual %.2e" % r)
out['Imat'] = Imat; out['xs'] = xs
np.savez('engine_data.npz', **out)
print("saved engine_data.npz  %.0fs" % (time.time()-t0), flush=True)

# ---------------- Yukawa betas: fit and closure ----------------
rows = []; rhs = []
tests = []
rng2 = np.random.default_rng(5)
Df = [m.Ys_of(np.eye(3)[i], 0.0) for i in range(3)]; Dy = m.Ys_of([0, 0, 0], 1.0)
Dall = np.array(Df+[Dy]).reshape(4, -1)
for trial in range(5):
    f = rng2.uniform(0.2, 1.0, 3); y = rng2.uniform(0.2, 1.0); g4 = rng2.uniform(0.3, 1.0); g2 = rng2.uniform(0.3, 1.0)
    gs = [g4]*15+[g2]*6
    bY = beta_Y(m.Ys_of(f, y), m.THETAS, gs, m.TF).reshape(-1)
    co, *_ = np.linalg.lstsq(Dall.T, bY, rcond=None)
    res = np.linalg.norm(Dall.T @ co-bY)/np.linalg.norm(bY)
    print("trial %d: beta_f = %s beta_y = %.6f ; off-ansatz residual %.1e ; imag %.1e" % (trial, np.round(co[:3].real, 6), co[3].real, res, np.max(np.abs(co.imag))), flush=True)
    tests.append((f, y, g4, g2, co.real))
# fit monomial coefficients
Af = []; bf = []; Ay = []; by = []
for f, y, g4, g2, co in tests:
    for i in range(3):
        Af.append([f[i]**2, np.sum(f**2), y**2*(i == 2), g4**2, g2**2]); bf.append(co[i]/f[i])
    Ay.append([y**2, f[2]**2, np.sum(f**2), g4**2, g2**2]); by.append(co[3]/y)
cf, *_ = np.linalg.lstsq(np.array(Af), np.array(bf), rcond=None)
print("beta_f_i/f_i = a.[f_i^2, sum f^2, y^2 delta_i3, g4^2, g2^2], a =", cf, " fit resid %.1e" % np.max(np.abs(np.array(Af) @ cf-bf)))
cy, res_y, rk, _ = np.linalg.lstsq(np.array(Ay), np.array(by), rcond=None)
print("beta_y/y = b.[y^2, f3^2, sum f^2, g4^2, g2^2], b =", cy, " rank", rk, " fit resid %.1e" % np.max(np.abs(np.array(Ay) @ cy-by)))
np.savez('yukawa_beta.npz', cf=cf, cy=cy)
