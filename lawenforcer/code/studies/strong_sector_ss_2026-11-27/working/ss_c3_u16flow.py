"""C3 - one-loop flow of V = u (tr SS^dag)^2 + v tr(SS^dag SS^dag) on Sym^2(C^16) (136 complex = 272 real),
scalar loops only, from 16 pi^2 dV/dt = (1/2) Tr[(V'')^2] (real coordinates, norm tr SS^dag = sum x^2).
Check: O(n) part reproduces 16pi^2 beta_u = 8(n+8)u^2 at n = 272.
Then: fixed rays, and trajectories started at a compositeness boundary (u/v small, couplings large) run down
to the scale where the U16 test's lambda (= u) or the total quartic on D5 is ~1; report r = v/u there.
Also the fermion (hyperquark) loop structure: -Tr log(k^2 + M M^dag) with M = S gives only tr (SS^dag)^2 (single trace).
"""
import numpy as np
rng = np.random.default_rng(1)
n = 16

# orthonormal real basis of complex symmetric matrices (inner product Re tr A B^dag)
basis = []
for i in range(n):
    for j in range(i, n):
        E = np.zeros((n, n), complex)
        if i == j:
            E[i, i] = 1.0
        else:
            E[i, j] = E[j, i] = 1 / np.sqrt(2)
        basis.append(E); basis.append(1j * E)
B = np.array(basis)  # (272,16,16)
D = B.shape[0]
assert D == 272
G = np.einsum('aij,bij->ab', B, B.conj()).real
assert np.allclose(G, np.eye(D))

def hessians(S):
    P = S @ S.conj().T
    N = np.trace(P).real
    x = np.einsum('aij,ij->a', B.conj(), S).real  # coordinates: Re tr(B_a^dag S)
    # N^2
    H1 = 8 * np.outer(x, x) + 4 * N * np.eye(D)
    # T2 = tr P^2 ; dP_a = B_a S^dag + S B_a^dag
    dP = np.einsum('aij,kj->aik', B, S.conj()) + np.einsum('ij,akj->aik', S, B.conj())
    t1 = np.einsum('aij,bji->ab', dP, dP).real
    # tr(P (B_a B_b^dag + B_b B_a^dag)) = 2 Re tr(P B_a B_b^dag)
    PB = np.einsum('ij,ajk->aik', P, B)
    t2 = 2 * np.einsum('aik,bik->ab', PB, B.conj()).real
    H2 = 2 * t1 + 2 * t2
    return H1, H2, N, np.trace(P @ P).real

# fit Tr(Hi Hj) = c_N N^2 + c_T T2 on random S
rows, ys = [], {k: [] for k in ('11', '12', '22')}
for s in range(12):
    S = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); S = S + S.T
    # vary rank structure for conditioning
    if s % 3 == 1:
        S[:, 8:] *= 0.1; S[8:, :] *= 0.1
    if s % 3 == 2:
        v = rng.normal(size=n) + 1j * rng.normal(size=n); S = S * 0.05 + np.outer(v, v)
    H1, H2, N, T2 = hessians(S)
    rows.append([N**2, T2])
    ys['11'].append(np.trace(H1 @ H1)); ys['12'].append(np.trace(H1 @ H2)); ys['22'].append(np.trace(H2 @ H2))
A = np.array(rows)
fit = {}
for k in ys:
    c, res, *_ = np.linalg.lstsq(A, np.array(ys[k]), rcond=None)
    pred = A @ c
    fit[k] = c
    print(f"Tr(H{k[0]}H{k[1]}) = {c[0]:.6f} N^2 + {c[1]:.6f} T2   max rel resid {np.max(np.abs(pred-np.array(ys[k]))/np.abs(np.array(ys[k]))):.2e}")
# 16 pi^2 beta_V = 1/2 [u^2 Tr H1H1 + 2uv Tr H1H2 + v^2 Tr H2H2]
c11, c12, c22 = fit['11'] / 2, fit['12'] / 2, fit['22'] / 2
print(f"\nControl: 16pi^2 beta_u from u^2 alone = {c11[0]:.4f} u^2 ; O(n) expectation 8(n+8) = {8*(272+8)}")
print("16pi^2 beta_u = %.4f u^2 + %.4f uv + %.4f v^2" % (c11[0], 2 * c12[0], c22[0]))
print("16pi^2 beta_v = %.4f u^2 + %.4f uv + %.4f v^2" % (c11[1], 2 * c12[1], c22[1]))
bu = np.array([c11[0], 2 * c12[0], c22[0]]); bv = np.array([c11[1], 2 * c12[1], c22[1]])
np.save('ss_c3_betas.npy', np.array([bu, bv]))

def beta(u, v):
    return (bu[0] * u * u + bu[1] * u * v + bu[2] * v * v) / (16 * np.pi**2), \
           (bv[0] * u * u + bv[1] * u * v + bv[2] * v * v) / (16 * np.pi**2)

# fixed rays: v = r u ;  ray condition beta_v/beta_u = r  (with u != 0), also u = 0 ray
print("\nFixed rays (r = v/u):")
# beta_v - r beta_u = 0 with v = r u: (bv0 + bv1 r + bv2 r^2) - r (bu0 + bu1 r + bu2 r^2) = 0
poly = [-bu[2], bv[2] - bu[1], bv[1] - bu[0], bv[0]]
roots = np.roots(poly)
for r in roots:
    if abs(r.imag) < 1e-9:
        r = r.real
        gu = (bu[0] + bu[1] * r + bu[2] * r * r)  # beta_u / u^2 * 16pi^2
        # stability of the ray running DOWN: perturb angle
        print(f"  r = {r:+.5f}  16pi^2 beta_u/u^2 = {gu:+.3f}  bounded: {r > -1}")
print("  u = 0 ray: beta_u(0,v) = %.4f v^2 (nonzero => pure single trace is NOT a fixed ray)" % bu[2])

# projective flow d r / dt
def drdt(r, u):
    v = r * u
    bu_, bv_ = beta(u, v)
    return (bv_ - r * bu_) / u

# trajectories: start at compositeness: u0 = eps * v0, v0 large (v0 = 30, 100, 1000), run down until u (U16 lambda)
# or D5's quartic (u + v on a rank-one direction: T2 = N^2 for rank one) reaches 1.
print("\nTrajectories from a compositeness boundary run DOWN (scalar loops only):")
print("  start (u0, v0) -> at the scale where lambda_D5 = u + v = 1 (rank-one quartic): r = v/u, u, e-folds below start")
for v0 in (10.0, 100.0, 1e4):
    for eps in (0.0, 0.05, 0.25, 1.0 / 6, 1.0 / 12):
        u, v = eps * v0, v0
        t = 0.0; dt = -1e-4 / max(1.0, v0) * 10
        hit = None
        while t > -40:
            k1 = beta(u, v)
            uh, vh = u + 0.5 * dt * k1[0], v + 0.5 * dt * k1[1]
            k2 = beta(uh, vh)
            u, v = u + dt * k2[0], v + dt * k2[1]
            t += dt
            dt = -min(0.01, 0.002 / max(abs(u), abs(v), 1e-9))
            if u + v <= 1.0:
                hit = (u, v, t); break
        if hit:
            u, v, t = hit
            r = v / u if abs(u) > 1e-12 else np.inf
            print(f"  v0={v0:8.0f} u0/v0={eps:6.3f} -> u={u:+.4f} v={v:+.4f} r={r:+.3f}  ({-t:.3f} e-folds)")
        else:
            print(f"  v0={v0:8.0f} u0/v0={eps:6.3f} -> not reached")

# Which direction goes flat first?  On a rank-k S with equal singular values, T2/N^2 = 1/k, quartic f_k = u + v/k.
# For v > 0 the smallest is k = 16 (maximal rank: S symmetric unitary, e.g. identity-type or Phi_diag).
print("\nFirst flat direction along the trajectory (tree, scalar loops): track f_1 = u+v (rank one, D5 orbit) and"
      " f_16 = u+v/16 (maximal rank)")
for v0 in (3.0, 10.0, 100.0):
    for eps in (0.0, 0.1, 0.25):
        u, v = eps * v0, v0
        t = 0.0
        while t > -60:
            dt = -min(0.01, 0.002 / max(abs(u), abs(v), 1e-9))
            k1 = beta(u, v)
            k2 = beta(u + 0.5 * dt * k1[0], v + 0.5 * dt * k1[1])
            u, v = u + dt * k2[0], v + dt * k2[1]
            t += dt
            if u + v / 16 <= 0 or u + v <= 0:
                break
        which = "max-rank (k=16)" if u + v / 16 <= 0 else "rank one"
        print(f"  v0={v0:6.1f} u0/v0={eps:4.2f}: first flat = {which} after {-t:.3f} e-folds; there u={u:+.4f}, v={v:+.4f},"
              f" rank-one quartic u+v={u+v:+.4f}")
print("  v = 0 is an invariant plane (beta_v has no u^2 term): the sign of the single trace is preserved by the scalar flow.")

# the hyperquark loop: one-loop fermion determinant of Majorana mass M = S (16 x 16 complex symmetric, N_hc copies)
# Coleman-Weinberg log term: -(N_hc/(16 pi^2)) * Tr (M M^dag)^2 log(...)  -> only T2. Verify numerically that
# sum_i m_i^4 (singular values of S) equals tr (SS^dag)^2 and is not a combination involving N^2.
S = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); S = S + S.T
sv = np.linalg.svd(S, compute_uv=False)
print(f"\nHyperquark loop check: sum m^4 = {np.sum(sv**4):.6f}, tr(SS^dag)^2 = {np.trace(S@S.conj().T@S@S.conj().T).real:.6f}"
      f", N^2 = {np.sum(sv**2)**2:.3f}  -> fermion loop gives the single trace only (u_BC = 0 at leading order)")
