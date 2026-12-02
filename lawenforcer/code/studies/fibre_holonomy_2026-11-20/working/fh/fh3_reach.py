# fh3_reach.py : H3, what the fibre connection and curvature pull back to on spacetime.  Output: out_fh3.txt
# lam = -1/2 throughout; flat background derivative d_mu (the background connection of a background-field split).
# EXPECTED (written before the first run; hand derivations):
#  B1 (b) canonical member pulled back with the background lift: D_mu W = d_mu W + Gamma_F(d_mu g, W),
#     Gamma_F(h,W) = -(h g^-1 W + W g^-1 h)/2.  D = nabla^LC(g) + rho(Omega_mu), Omega_mu^c_a =
#     (1/2) g^cd (d_a g_{d mu} - d_d g_{mu a}), g-antisymmetric (Lorentz-valued TENSOR in d g): NOT equal to the
#     Levi-Civita connection of g; it is the connection induced by the g-metric connection d + (1/2) g^-1 dg, which
#     has torsion.  For the other so(6,4)-members the extra term t (d_mu g ^ g) lies in the component 9 = m0 ^ 1,
#     outside the Lorentz image.
#  B2 symmetric gauge: with E = (eta^-1 g)^(1/2), the frame form of d + (1/2) g^-1 dg is exactly
#     (1/2)(E^-1 dE - dE E^-1), Lorentz-valued, = -(1/8)[a, d_mu a] + O(a^3) = (1/2) R_F(h, d_mu h) in the vector
#     representation (R_F = canonical fibre curvature -(1/4) ad[A,B]); the Levi-Civita frame form is this + E Omega E^-1.
#  C1 (c) observer u = d_t at eta: for the canonical member the transport generator relative to Levi-Civita
#     transport is rho(antisymmetric part of nabla u): vorticity (in k, the rotations) + u ^ acceleration (boost,
#     in p).  The extra generator of the torsion / densitised members, t (Lie_u g ^ g): shear and expansion parts
#     in p; acceleration part (shift ^ g) in k (so(V-)); for a geodesic observer it is p-valued.
#  D1 (d) TT pair of a wave along z, h+ = xx - yy, hx = xy + yx (both in V+ of u = d_t):
#     R_F(h+,hx) = -(1/4) ad[A+,Ax] + kappa (h+ ^ hx): in k for u (rotation about z + the so(2) of the polarisation
#     plane inside so(6)).  For a boosted observer u' (boost along x) it has a nonzero p'-part.  It is NOT invariant
#     under the gauge shift h+ -> h+ + k(.)xi.  With the TT representatives of u' it lies in k' again.
#  D2 the Gamma-Gamma (first-order) Einstein-Hilbert Lagrangian is an exact quadratic form in p = dg:
#     sqrt|g| ( c1 I1 + c2 I2 + c3 I3 + c4 I4 + c5 I5 ), I1 = p_mab p^mab, I2 = p_m p^m, I3 = p_mab p^amb,
#     I4 = q^m p_m, I5 = q_m q^m (p_m = trace, q_b = p^a_ab), with (c1..c5) = (-1/4, 1/4, 1/2, -1/2, 0) up to an
#     overall sign: the part diagonal in the derivative index is sqrt|g| g^{mu nu} G_{-1}; adding the de Donder term
#     (1/2) F^2, F_m = q_m - p_m/2 (same overall sign convention), makes it G_{-1/2} and leaves (1/2)(I3 - I5),
#     which is not of sigma-model form.
import itertools
import numpy as np
from fhcommon import *

out = open('out_fh3.txt', 'w')


def P(*a):
    print(*a)
    print(*a, file=out)
    out.flush()


rng = np.random.default_rng(8)
eta = np.diag([1.0, -1.0, -1.0, -1.0])


def rsym():
    a = rng.normal(size=(4, 4))
    return a + a.T


# ---------------- B1 ----------------
g = eta + 0.15 * rsym()
gi = np.linalg.inv(g)
p = np.array([rsym() for _ in range(4)])  # p[mu,a,b] = d_mu g_ab
W = rsym()
dW = np.array([rsym() for _ in range(4)])
C = 0.5 * (np.einsum('cd,mda->cma', gi, p) + np.einsum('cd,adm->cma', gi, p) - np.einsum('cd,dma->cma', gi, p))  # C^c_{mu a}
Om = 0.5 * (np.einsum('cd,adm->cma', gi, p) - np.einsum('cd,dma->cma', gi, p))  # Omega_mu^c_a
errs = []
anti = []
for mu in range(4):
    D = dW[mu] - 0.5 * (p[mu] @ gi @ W + W @ gi @ p[mu])
    LC = dW[mu] - np.einsum('ca,cb->ab', C[:, mu, :], W) - np.einsum('cb,ac->ab', C[:, mu, :], W)
    rho = np.einsum('ca,cb->ab', Om[:, mu, :], W) + np.einsum('cb,ac->ab', Om[:, mu, :], W)
    errs.append(np.abs(D - LC - rho).max())
    low = g @ Om[:, mu, :]
    anti.append(np.abs(low + low.T).max())
P('B1 |D - nabla^LC - rho(Omega)| = %.1e ; Omega g-antisymmetric: %.1e ; |Omega| = %.2f ; |D - nabla^LC| = %.2f'
  % (max(errs), max(anti), np.abs(Om).max(), max(np.abs(np.einsum('ca,cb->ab', Om[:, m, :], W)).max() for m in range(4))))
# g-metric with torsion
S_ = 0.5 * np.einsum('cd,mda->cma', gi, p)
met = max(np.abs(p[mu] - S_[:, mu, :].T @ g - g @ S_[:, mu, :]).max() for mu in range(4))
tor = np.abs(S_ - np.einsum('cam->cma', S_)).max()
P('B1 d + (1/2) g^-1 dg: metric for g %.1e ; torsion %.2f (nonzero)' % (met, tor))
F = Fibre(g, -0.5)
LGg = [gi @ a for a in [np.array([[1.0 if (r, c) == (i, j) else (-1.0 if (r, c) == (j, i) else 0.0) for c in range(4)] for r in range(4)]) for i in range(4) for j in range(i + 1, 4)]]
rhoLg = [F.ad(X) for X in LGg]
ext = [F.wedge(F.vec(p[mu]), F.unit) for mu in range(4)]
P('B1 extra term (d_mu g ^ g): in so(V,G): %.1e ; dim span with Lorentz image: %d (6 + 4 means outside) ; equals (traceless part) ^ g: %.1e'
  % (max(np.abs(x.T @ F.GM + F.GM @ x).max() for x in ext), dim_span(rhoLg + ext),
     max(np.abs(ext[mu] - F.wedge(F.traceless(F.vec(p[mu])), F.unit)).max() for mu in range(4))))

# ---------------- B2 symmetric gauge ----------------
def sqrtm_sym(M):
    w, v = np.linalg.eig(M)
    return np.real(v @ np.diag(np.sqrt(w)) @ np.linalg.inv(v))


h0 = rsym()
ph = np.array([rsym() for _ in range(4)])
for eps_ in (0.05, 0.025):
    gE = eta + eps_ * h0
    giE = np.linalg.inv(gE)
    Em = sqrtm_sym(eta @ gE)
    Ei = np.linalg.inv(Em)
    worst = wl = lead = lz = 0
    for mu in range(4):
        d = 1e-5
        dE = (sqrtm_sym(eta @ (gE + d * eps_ * ph[mu])) - sqrtm_sym(eta @ (gE - d * eps_ * ph[mu]))) / (2 * d)
        dEi = -Ei @ dE @ Ei
        Sm = 0.5 * giE @ (eps_ * ph[mu])
        frame_form = Em @ dEi + Em @ Sm @ Ei
        claim = 0.5 * (Ei @ dE - dE @ Ei)
        worst = max(worst, np.abs(frame_form - claim).max())
        lz = max(lz, np.abs(eta @ claim + (eta @ claim).T).max())
        a, da = eta @ (eps_ * h0), eta @ (eps_ * ph[mu])
        lead = max(lead, np.abs(claim + 0.125 * (a @ da - da @ a)).max())
        wl = max(wl, np.abs(claim).max())
    P('B2 eps=%.3f : |frame form - (E^-1 dE - dE E^-1)/2| = %.1e ; Lorentz-valued %.1e ; |form| = %.2e ; |form + [a,da]/8| = %.2e'
      % (eps_, worst, lz, wl, lead))

# ---------------- polarisation ----------------
F = Fibre(eta, -0.5)
E10 = np.eye(10)


def hm(entries):
    h = np.zeros((4, 4))
    for (i, j), val in entries.items():
        h[i, j] = val
        h[j, i] = val
    return F.vec(h)


def polarisation(Lmat):
    Vp = [hm({(1, 2): 1}), hm({(1, 3): 1}), hm({(2, 3): 1}), hm({(1, 1): 1, (2, 2): -1}),
          hm({(1, 1): 1, (2, 2): 1, (3, 3): -2}), hm({(0, 0): 1, (1, 1): 1 / 3, (2, 2): 1 / 3, (3, 3): 1 / 3})]
    Vm = [hm({(0, 1): 1}), hm({(0, 2): 1}), hm({(0, 3): 1}), F.vec(eta)]
    Li = np.linalg.inv(Lmat)
    tf = lambda v: F.vec(Li.T @ F.mat(v) @ Li)
    B = np.array([tf(v) for v in Vp + Vm]).T
    return B @ np.diag([1] * 6 + [-1] * 4) @ np.linalg.inv(B)


Rpol = polarisation(np.eye(4))
kpart = lambda X, Rp=Rpol: 0.5 * (X + Rp @ X @ Rp)
ppart = lambda X, Rp=Rpol: 0.5 * (X - Rp @ X @ Rp)
nrm = lambda X: np.abs(X).max()

# ---------------- C1 ----------------
sig = np.zeros((4, 4))
sig[1:, 1:] = np.array([[0.3, 0.5, -0.2], [0.5, 0.1, 0.4], [-0.2, 0.4, -0.4]])  # traceless spatial shear (lower indices)
expn = np.diag([0.0, 1.0, 1.0, 1.0])
acc = np.zeros((4, 4))
acc[0, 1:] = acc[1:, 0] = [0.3, -0.7, 0.2]
for name, piece in [('shear', sig), ('expansion', expn), ('acceleration (u (.) a)', acc)]:
    X = F.wedge(F.vec(piece), F.unit)
    P('C1 (Lie_u g ^ g), %-24s: |k-part| = %.3f  |p-part| = %.3f' % (name, nrm(kpart(X)), nrm(ppart(X))))
rotgen = F.ad(eta @ np.array([[0, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0], [0, 0, 0, 0.0]]))
boostgen = F.ad(eta @ np.array([[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0.0]]))
P('C1 canonical member: rho(vorticity)  |k| = %.3f |p| = %.3f ; rho(u ^ acceleration)  |k| = %.3f |p| = %.3f'
  % (nrm(kpart(rotgen)), nrm(ppart(rotgen)), nrm(kpart(boostgen)), nrm(ppart(boostgen))))
# hand identity: Lie transport + Gamma_can(Lie_u g) = LC transport + rho(antisym nabla u): check with random nabla u
Bm = rng.normal(size=(4, 4))  # B[a,c] = nabla_a u_c (lower)
Wt = rsym()
Bup = eta @ Bm.T  # (B^c_a) = eta^{cd} nabla_a u_d -> matrix [c,a]
lieW = Wt @ Bup + Bup.T @ Wt  # W_cb B^c_a + W_ac B^c_b
pl = Bm + Bm.T
lhs = lieW - 0.5 * (pl @ eta @ Wt + Wt @ eta @ pl)
An = 0.5 * (Bup - eta @ Bup.T @ eta)  # antisymmetric part as (1,1) tensor
rhs = Wt @ An + An.T @ Wt
P('C1 Lie_u W + Gamma_can(Lie_u g, W) - nabla_u W = rho(antisym nabla u) W : %.1e' % np.abs(lhs - rhs).max())

# ---------------- D1 ----------------
sval = 0.5
hp = hm({(1, 1): 1, (2, 2): -1})
hx = hm({(1, 2): 1})
R0 = F.R(hp, hx, sval)
Jz = F.ad(eta @ np.array([[0, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0], [0, 0, 0, 0.0]]))
coef = np.linalg.lstsq(np.array([Jz.ravel(), F.wedge(hp, hx).ravel()]).T, R0.ravel(), rcond=None)
P('D1 R_F(h+,hx) = a rho(J_z) + b (h+ ^ hx): a = %.4f, b = %.4f (kappa = %.4f), residual %.1e'
  % (coef[0][0], coef[0][1], F.kappa(sval), np.abs(coef[0][0] * Jz + coef[0][1] * F.wedge(hp, hx) - R0).max()))
P('D1 observer u = d_t : |k-part| = %.3f |p-part| = %.1e' % (nrm(kpart(R0)), nrm(ppart(R0))))


def boost(rap, axis):
    X = np.zeros((4, 4))
    X[0, axis] = X[axis, 0] = rap
    w_, v_ = np.linalg.eigh(X)
    return v_ @ np.diag(np.exp(w_)) @ v_.T


Lb = boost(0.7, 1)
Rpol2 = polarisation(Lb)
P('D1 observer boosted along x (rapidity 0.7): |k\'-part| = %.3f |p\'-part| = %.3f' % (nrm(kpart(R0, Rpol2)), nrm(ppart(R0, Rpol2))))
kcov = np.array([1.0, 0, 0, -1.0])  # null covector of a wave along +z (k_mu = (w, 0, 0, -w) with eta = diag(+,-,-,-))
assert abs(kcov @ eta @ kcov) < 1e-14


def gauge(xi):
    return F.vec(np.outer(kcov, xi) + np.outer(xi, kcov))


xi = rng.normal(size=4)
R1 = F.R(hp + gauge(xi), hx, sval)
P('D1 gauge shift h+ -> h+ + k (.) xi (random xi): |R_F change| = %.3f ; |k-part of change| = %.3f |p-part of change| = %.3f'
  % (nrm(R1 - R0), nrm(kpart(R1 - R0)), nrm(ppart(R1 - R0))))
# TT representatives for the boosted observer u' : h' = h + k(.)xi with h'(u', .) = 0
uprime = np.linalg.inv(Lb) @ np.array([1.0, 0, 0, 0])
uprime = uprime if abs(uprime @ eta @ uprime - 1) < 1e-9 else Lb @ np.array([1.0, 0, 0, 0])


def tt_rep(hv):
    Mx = np.array([F.mat(gauge(e)) @ uprime for e in np.eye(4)]).T
    sol = np.linalg.lstsq(Mx, -F.mat(hv) @ uprime, rcond=None)[0]
    hn = hv + gauge(sol)
    return hn, np.abs(F.mat(hn) @ uprime).max(), abs(F.tr(hn))


hp2, r1, t1 = tt_rep(hp)
hx2, r2, t2 = tt_rep(hx)
R2 = F.R(hp2, hx2, sval)
# which polarisation convention matches u' : test both
cands = [polarisation(Lb), polarisation(np.linalg.inv(Lb))]
P('D1 TT representatives for u\': residual h\'(u\',.) %.1e, %.1e ; traces %.1e, %.1e' % (r1, r2, t1, t2))
for nm, Rp in zip(('L', 'L^-1'), cands):
    hpk = np.abs(Rp @ hp2 - hp2).max()
    P('   polarisation built with %-4s: h\'+ in V\'+ : %.1e ; R_F(h\'+,h\'x): |k\'| = %.3f |p\'| = %.1e ; R_F(h+,hx): |k\'| = %.3f |p\'| = %.3f'
      % (nm, hpk, nrm(kpart(R2, Rp)), nrm(ppart(R2, Rp)), nrm(kpart(R0, Rp)), nrm(ppart(R0, Rp))))
P('D1 |R_F(h\'+,h\'x) - R_F(h+,hx)| = %.3f (the so(6,4) element depends on the gauge representative)' % nrm(R2 - R0))
quart = lambda a, b: a @ F.GM @ F.R(a, b, sval) @ b
P('D1 scalar G(h+, R_F(h+,hx) hx): %.4f ; with TT\' representatives: %.4f ; with a random gauge shift of h+: %.4f'
  % (quart(hp, hx), quart(hp2, hx2), quart(hp + gauge(xi), hx)))
xi_t = xi - (xi @ eta @ kcov) * 0  # general xi
xi_tr = np.array([0.0, 0.4, -0.9, 0.0])  # transverse xi: keeps h traceless and k-transverse
P('   with a transverse-xi gauge shift (xi.k = 0, residual gauge of de Donder + traceless): %.4f ; |R_F change| = %.3f'
  % (quart(hp + gauge(xi_tr), hx), nrm(F.R(hp + gauge(xi_tr), hx, sval) - R0)))

# ---------------- D2 Gamma-Gamma Lagrangian ----------------
def invariants(g, p):
    gi = np.linalg.inv(g)
    pu = np.einsum('mn,nab->mab', gi, p)  # p^m_ab
    I1 = np.einsum('mab,mcd,ac,bd->', pu, p, gi, gi)
    pm = np.einsum('mab,ab->m', p, gi)
    I2 = pm @ gi @ pm
    I3 = np.einsum('mab,cnd,mn,ac,bd->', p, p, gi, gi, gi)  # RUN 2 FIX (run 1 had 'mc,na,bd' = I1): p_{m a b} p_{c n d} g^mn g^ac g^bd
    q = np.einsum('mab,ma->b', p, gi)
    I4 = q @ gi @ pm
    I5 = q @ gi @ q
    return np.array([I1, I2, I3, I4, I5])


def gg_lagrangian(g, p):
    gi = np.linalg.inv(g)
    Gam = 0.5 * (np.einsum('cd,mda->cma', gi, p) + np.einsum('cd,adm->cma', gi, p) - np.einsum('cd,dma->cma', gi, p))
    t1 = np.einsum('mn,amb,bna->', gi, Gam, Gam)
    t2 = np.einsum('mn,amn,bab->', gi, Gam, Gam)
    return t1 - t2


rows, rhs = [], []
for _ in range(40):
    gg = eta + 0.2 * rsym()
    pp = np.array([rsym() for _ in range(4)])
    rows.append(invariants(gg, pp))
    rhs.append(gg_lagrangian(gg, pp))
cf, res, rk, _ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)
P('D2 Gamma-Gamma Lagrangian / sqrt|g| = sum c_i I_i : c =', np.round(cf, 6), ' fit residual %.1e ; rank %d' % (np.abs(np.array(rows) @ cf - np.array(rhs)).max(), rk))
P('D2 derivative-diagonal part: c1 (I1 + (c2/c1) I2): lam_eff = c2/c1 = %.4f' % (cf[1] / cf[0]))
sgn = np.sign(cf[0])
gf = sgn * (-0.5) * np.array([0, 0.25, 0, -1.0, 1.0]) * (-1)  # placeholder, recomputed below
# de Donder term: F_m = q_m - p_m/2 ; F^2 = I5 - I4 + I2/4.  Add  -(c5' ) so that I4 cancels:
alpha = -cf[3]  # coefficient of F^2 needed to cancel I4 (F^2 contains -I4)
tot = cf + (-alpha) * np.array([0, 0.25, 0, -1.0, 1.0])
P('D2 adding (%.3f) F^2 with F = q - p/2 (the multiple that cancels I4): c =' % (-alpha), np.round(tot, 6),
  ' ; lam_eff = %.4f ; left over: %.3f I3 + %.3f I5' % (tot[1] / tot[0], tot[2], tot[4]))
out.close()
