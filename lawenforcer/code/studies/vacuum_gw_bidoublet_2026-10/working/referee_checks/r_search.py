"""Referee's own search tools (no bd_common code): group rotations, named points, start sets, the 80-sphere search of
R80 = V4/|x|^4 (batched projected descent, then scipy L-BFGS-B polish), per-start scipy L-BFGS-B arena searches of V_eff
with r_own.Own, orbit invariants, the radial scan along a direction and the analytic GW radius from the own spectrum."""
import numpy as np
from scipy.optimize import minimize, minimize_scalar
import r_own as RO

OPT = dict(maxiter=6000, ftol=1e-16, gtol=1e-13, maxls=60)


def expm_h(Hm):
    w, U = np.linalg.eigh(Hm)
    return (U*np.exp(-1j*w)) @ U.conj().T


def rand_unitary(n, rng, scale=3.0):
    X = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
    X = (X + X.conj().T)/2
    U = expm_h(scale*X)
    return U/np.linalg.det(U)**(1/n)


def rotate(x, rng):
    """A random element of SU(4) x SU(2)_L x SU(2)_R acting on x (H -> U H U^T, Phi -> U_L Phi U_R^dag)."""
    U4, UL, UR = rand_unitary(4, rng), rand_unitary(2, rng), rand_unitary(2, rng)
    U = np.kron(U4, UR)
    H = RO.H_of(x[:72])
    P = RO.Phi_of(x[72:])
    return np.concatenate([RO.q_of(U @ H @ U.T), RO.p_of(UL @ P @ UR.conj().T)])


def e8(i):
    v = np.zeros(8, complex)
    v[i] = 1
    return v


def unitH(H):
    return H/np.linalg.norm(H)


NAMED_H = {
    'D5': np.outer(e8(6), e8(6)),
    'E': np.outer((e8(6) + e8(7))/np.sqrt(2), (e8(6) + e8(7))/np.sqrt(2)),
    'C4': sum(np.outer(e8(2*c), e8(2*c)) for c in range(4)),
    'C3': sum(np.outer(e8(2*c), e8(2*c)) for c in range(3)),
    'C2': sum(np.outer(e8(2*c), e8(2*c)) for c in range(2)),
    'S_dec': np.outer(e8(6), e8(6)) + np.outer(e8(7), e8(7)),
    'spread': np.eye(8, dtype=complex),
}
Sx = np.zeros((8, 8), complex)
Sx[0, 3] = Sx[3, 0] = 1.0
Sx[1, 2] = Sx[2, 1] = -1.0
NAMED_H['sextet'] = Sx
Sx2 = Sx.copy()
Sx2[4, 7] = Sx2[7, 4] = 1.0
Sx2[5, 6] = Sx2[6, 5] = -1.0
NAMED_H['sextet2'] = Sx2


def q_named(nm):
    """Unit-|x| coordinates of a named H (phi = 0)."""
    q = RO.q_of(unitH(NAMED_H[nm]))
    return q/np.linalg.norm(q)


def light_phi(H, rng, heavy=False):
    """A unit phi in the light-R (or heavy-R) doublet of H: Phi = v_L u_R^dag with u_R the colour-traced empty slot."""
    U, w = RO.light_R_dir(H)
    u = U[:, 1 if heavy else 0]
    v = rng.normal(size=2) + 1j*rng.normal(size=2)
    v /= np.linalg.norm(v)
    P = np.outer(v, u.conj())
    p = RO.p_of(P)
    return p/np.linalg.norm(p)


def mixed(nm, share, rng, heavy=False, rot=True):
    q = q_named(nm)
    p = light_phi(RO.H_of(q), rng, heavy)
    x = np.concatenate([np.sqrt(1 - share)*q, np.sqrt(share)*p])
    return rotate(x, rng) if rot else x


def sphere_starts(rng, n_gauss=600, n_mixed_each=40):
    out = []
    for i in range(n_gauss):
        z = rng.normal(size=80)
        out.append((f'g{i}', z/np.linalg.norm(z)))
    for nm in NAMED_H:
        for i in range(n_mixed_each):
            sh = rng.uniform(0.02, 0.95)
            out.append((f'{nm}+light{i}', mixed(nm, sh, rng)))
        for i in range(n_mixed_each//4):
            sh = rng.uniform(0.02, 0.95)
            out.append((f'{nm}+heavy{i}', mixed(nm, sh, rng, heavy=True)))
            z = rng.normal(size=8)
            x = np.concatenate([np.sqrt(1 - sh)*q_named(nm), np.sqrt(sh)*z/np.linalg.norm(z)])
            out.append((f'{nm}+randphi{i}', rotate(x, rng)))
    for i in range(60):
        z = np.concatenate([np.zeros(72), rng.normal(size=8)])
        out.append((f'purephi{i}', z/np.linalg.norm(z)))
    for i in range(100):     # random H of random rank with random phi
        r = rng.integers(1, 9)
        V = rng.normal(size=(8, r)) + 1j*rng.normal(size=(8, r))
        Hm = V @ np.diag(rng.uniform(0.2, 1, size=r)) @ V.T
        q = RO.q_of(unitH(Hm))
        sh = rng.uniform(0, 0.9)
        z = rng.normal(size=8)
        x = np.concatenate([np.sqrt(1 - sh)*q/np.linalg.norm(q), np.sqrt(sh)*z/np.linalg.norm(z)])
        out.append((f'rank{r}_{i}', x))
    return out


def quartic_batch(L, X):
    n = X.shape[1]
    XX = np.einsum('an,bn->abn', X, X).reshape(6400, n)
    LQ = np.asarray(L @ XX)
    V = np.einsum('kn,kn->n', XX, LQ)/24
    G = np.einsum('abn,bn->an', LQ.reshape(80, 80, n), X)/6
    return V, G


def sphere_descend(L, X, iters=500):
    """Own batched projected descent on the unit sphere with per-column step control (BB step, monotone)."""
    X = X/np.linalg.norm(X, axis=0)
    V, G = quartic_batch(L, X)
    RG = G - np.sum(G*X, axis=0)*X
    eta = 0.5/np.maximum(np.linalg.norm(RG, axis=0), 1e-300)*0.1
    for _ in range(iters):
        Xn = X - eta*RG
        Xn /= np.linalg.norm(Xn, axis=0)
        Vn, Gn = quartic_batch(L, Xn)
        RGn = Gn - np.sum(Gn*Xn, axis=0)*Xn
        acc = Vn <= V
        s = Xn - X
        y = RGn - RG
        sy = np.sum(s*y, axis=0)
        bb = np.where(sy > 0, np.sum(s*s, axis=0)/np.maximum(sy, 1e-300), eta*2)
        eta = np.where(acc, np.clip(bb, eta*0.5, eta*4), eta*0.3)
        X[:, acc] = Xn[:, acc]
        V[acc] = Vn[acc]
        RG[:, acc] = RGn[:, acc]
    return X, V


def R80_and_grad(x, L):
    V, G = quartic_batch(L, x[:, None])
    n2 = float(x @ x)
    return V[0]/n2**2, G[:, 0]/n2**2 - 4*V[0]*x/n2**3


def polish_sphere(L, x0, scale):
    def fun(x):
        R, g = R80_and_grad(x, L)
        return R/scale, g/scale
    r = minimize(fun, x0/np.linalg.norm(x0), jac=True, method='L-BFGS-B', options=OPT)
    x = r.x/np.linalg.norm(r.x)
    return R80_and_grad(x, L)[0], x


def polish(own, x0, scale, ref0=0.0):
    r = minimize(lambda x: ((lambda v, g: ((v - ref0)/scale, g/scale))(*own(x))), x0, jac=True, method='L-BFGS-B',
                 options=OPT)
    v, g = own(r.x)
    return v, r.x, int(r.nit), float(np.max(np.abs(g)))


def invariants(x):
    n = float(np.linalg.norm(x))
    H = RO.H_of(x[:72])
    P = RO.Phi_of(x[72:])
    sH = np.sort(np.linalg.svd(H, compute_uv=False))[::-1]
    sP = np.sort(np.linalg.svd(P, compute_uv=False))[::-1]
    G = H @ H.conj().T
    Bc = sum(G[2*c:2*c + 2, 2*c:2*c + 2] for c in range(4))
    al = float(np.real(np.trace(Bc @ P.conj().T @ P)))
    return np.concatenate([sH/n, sP/n, [al/n**4]]), n


def same_orbit(x, y, tol=1e-4):
    a, na = invariants(x)
    b, nb = invariants(y)
    return bool(np.max(np.abs(a - b)) < tol and abs(na - nb) < tol*max(na, nb))


def radial(own, nhat, mu, s_lo_rel=1e-3, s_hi=None, n=240):
    """V along s nhat on a log grid from sqrt2 1e-3 mu to s_hi (default: the wall at 0.98, matching-scale Yukawas), then
    a bounded refinement around the best grid point. Returns (s, V, interior, d2V/ds2, s_wall)."""
    nhat = nhat/np.linalg.norm(nhat)
    s_wall = 0.98/np.linalg.svd(np.einsum('a,aij->ij', nhat, own.Y0), compute_uv=False)[0]
    hi = s_wall if s_hi is None else s_hi
    xs = np.linspace(np.log(np.sqrt(2)*s_lo_rel*mu), np.log(hi), n)
    vals = own.batch(np.exp(xs)[None, :]*nhat[:, None])[0]
    i = int(np.argmin(vals))
    from scipy.optimize import brentq

    def dVds(z):
        return float(own(np.exp(z)*nhat)[1] @ nhat)
    # bracket the best grid point with its neighbour(s); interior iff dV/ds changes sign inside (also in the last
    # interval, the parent's N2 rule); the root by brentq in ln s
    ia, ib = max(i - 1, 0), min(i + 1, n - 1)
    s, interior = float(np.exp(xs[i])), False
    for lo_, hi_ in ((xs[ia], xs[i]), (xs[i], xs[ib])):
        if hi_ > lo_ and dVds(lo_) < 0 < dVds(hi_):
            z = brentq(dVds, lo_, hi_, xtol=1e-14, rtol=1e-15, maxiter=500)
            if not interior or own(np.exp(z)*nhat)[0] < own(s*nhat)[0]:
                s, interior = float(np.exp(z)), True
    if not interior and 0 < i < n - 1:
        r = minimize_scalar(lambda z: own(np.exp(z)*nhat)[0], bounds=(xs[i - 1], xs[i + 1]), method='bounded',
                            options=dict(xatol=1e-12))
        s = float(np.exp(r.x))
        interior = True
    h = 1e-4*s
    d2 = (own((s + h)*nhat)[1] @ nhat - own((s - h)*nhat)[1] @ nhat)/(2*h)
    return dict(s=s, V=own(s*nhat)[0], interior=interior, d2=float(d2), s_wall=float(s_wall), grid_index=i)


def gw_analytic(own, lam_L, nhat, mu, g):
    """V = s^4 [Q + B ln(s^2/mu^2) + D] along x = s nhat for M2 = 0, from the own mass spectrum (scalars from lam,
    vectors from own generators, fermions from the own Yukawa form)."""
    nhat = nhat/np.linalg.norm(nhat)
    Vq, _ = quartic_batch(lam_L, nhat[:, None])
    Q = float(Vq[0])
    S = (np.asarray(lam_L @ np.kron(nhat, nhat))).reshape(80, 80)/2
    ks = [(e, 1.0, 1.5) for e in np.linalg.eigvalsh(S)]
    A = np.einsum('xab,b->xa', own.wTH, nhat)
    ks += [(e, 3.0, 5/6) for e in np.linalg.eigvalsh(A @ A.T)]
    M = np.einsum('a,aij->ij', nhat, own.Y)
    ks += [(e, -2.0, 1.5) for e in np.linalg.eigvalsh(M @ M.conj().T)]
    km = max(abs(k) for k, _, _ in ks)
    B = sum(n*k*k for k, n, _ in ks if abs(k) > 1e-13*km)/RO.P64
    D = sum(n*k*k*(np.log(abs(k)) - C) for k, n, C in ks if abs(k) > 1e-13*km)/RO.P64
    out = dict(Q=Q, B=B, D=D, n_neg_scalar=int(sum(1 for k, n, _ in ks if n == 1.0 and k < -1e-10*km)))
    if B > 0:
        lr2 = -(Q + D)/B - 0.5
        out.update(ln_s2_mu2=lr2, s=float(mu*np.exp(lr2/2)), V=float(-B*(mu*np.exp(lr2/2))**4/2))
    return out
