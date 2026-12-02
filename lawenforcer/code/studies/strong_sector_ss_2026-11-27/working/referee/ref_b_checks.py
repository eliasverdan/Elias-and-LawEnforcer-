"""Referee A(i), A(ii), A(iv) re-run in the record normalisation, B (b0, Z3, G_SM singlets)."""
import numpy as np
rng = np.random.default_rng(11)
n = 16
print("=== A(ii) T2/N^2 on Sym^2(C^16) ===")
def ratio(S):
    P = S @ S.conj().T; return np.trace(P @ P).real / np.trace(P).real ** 2
rs = []
for _ in range(2000):
    S = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); S = S + S.T
    k = rng.integers(1, 17)
    U, s, Vh = np.linalg.svd(S); s[k:] = 0
    # Takagi-like symmetric with prescribed rank: S = W diag(s) W^T, W unitary
    W = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0]
    S2 = W @ np.diag(s) @ W.T
    rs.append(ratio(S2))
rs = np.array(rs)
e = np.zeros(n); e[15] = 1.0                      # nu^c nu^c type rank one
W = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0]
print(f" random (rank 1..16): min {rs.min():.5f} max {rs.max():.5f}; rank one {ratio(np.outer(e, e)):.5f};"
      f" symmetric unitary W W^T {ratio(W @ W.T):.5f}; identity {ratio(np.eye(n)):.5f}  (bounds 1/16 = 0.0625, 1)")

print("\n=== A(i) full one-loop fermion function, cutoff L = Lambda^2 (not truncated) ===")
# V_F(S) = c * sum_i f(h_i), f(h) = -int_0^L x dx/(16 pi^2) ln(1 + h/x), c > 0 (N_hc x Weyl multiplicity), h_i eig(SS^dag)
L = 1.0
def f(h):
    h = np.asarray(h, float)
    with np.errstate(divide='ignore', invalid='ignore'):
        val = 0.5 * (L**2 * np.log1p(h / L) + h * L - np.where(h > 0, h**2 * np.log((L + h) / np.where(h > 0, h, 1)), 0.0))
    return -val / (16 * np.pi**2)
hs = np.linspace(1e-4, 0.5, 400)
fpp = np.gradient(np.gradient(f(hs), hs), hs)
print(f" f''(h) > 0 on (0, 0.5 L]: {np.all(fpp[2:-2] > 0)} (min {fpp[2:-2].min():.3e}); quartic coefficient of the expansion "
      f"+(1/32pi^2)(ln(L/h)+1/2) > 0 for h < L")
for Nn in (1e-3, 1e-2, 0.1):
    r1 = f(Nn)                                   # rank one
    r16 = 16 * f(Nn / 16)                        # maximal rank, equal eigenvalues
    lin = -Nn * L / (16 * np.pi**2)              # the mass (norm) term, equal on both
    print(f" norm sum h = {Nn:6.3f}: V_F(rank one) - V_F(max rank) = {(r1 - r16):+.3e}  (> 0: max rank lower; "
          f"non-linear part {(r1-lin):+.3e} vs {(r16-lin):+.3e})")

print("\n=== A(iv) flow in the RECORD normalisation (U16 engine: 560, 136, 6 ; 0, 24, 74) ===")
bu = np.array([560., 136., 6.]); bv = np.array([0., 24., 74.])
K = 16 * np.pi**2
def beta(u, v): return (bu[0]*u*u + bu[1]*u*v + bu[2]*v*v) / K, (bv[0]*u*u + bv[1]*u*v + bv[2]*v*v) / K
for v0 in (3.0, 10.0, 100.0):
    for eps in (0.0, 0.1, 0.25):
        u, v = eps * v0, v0; t = 0.0; vmin = v
        while t > -200:
            dt = -min(0.01, 0.002 / max(abs(u), abs(v), 1e-9))
            k1 = beta(u, v); k2 = beta(u + 0.5*dt*k1[0], v + 0.5*dt*k1[1])
            u, v = u + dt*k2[0], v + dt*k2[1]; t += dt; vmin = min(vmin, v)
            if u + v/16 <= 0 or u + v <= 0: break
        which = "max rank" if u + v/16 <= 0 else "rank one"
        print(f"  v0={v0:6.1f} u0/v0={eps:4.2f}: first flat {which} after {-t:.3f} e-folds; u={u:+.4f} v={v:+.4f} "
              f"rank-one quartic {u+v:+.4f}; min v along path {vmin:+.4f}")

print("\n=== B: b0 of SO(N) with 16 Weyl vectors (T(vec)=1, C_A=N-2) and Z3 anomalies ===")
for N in range(4, 14):
    b0 = 11/3*(N-2) - 2/3*16*1
    print(f"  N={N:2d} b0={b0:7.3f}  AF={b0>0}  1/alpha(MPl) 1-loop for Lambda=1.375e15: {b0/(2*np.pi)*np.log(2.435e18/1.375e15):6.2f}")
# Z3: X = +1 on (4,2,1), -1 on (4bar,1,2); N_hc copies; count with Dynkin indices T(fund)=1/2 -> 2T = 1 per doublet
for N in (6, 7, 8, 9, 12):
    su2L = N * 4 * (+1)                 # sum q * 2T over SU(2)_L doublets (colour 4 of them per hypercolour index)
    su2R = N * 4 * (-1)
    su4 = N * (2 * (+1) + 2 * (-1))      # (4,2,1): 2 fundamentals q=+1 ; (4bar,1,2): 2 antifund q=-1
    soN = 16 * 0 + (8 * (+1) + 8 * (-1))
    grav = N * (8 - 8); cube = N * (8 - 8)
    print(f"  N_hc={N:2d}: Z3-SU(2)_L^2 {su2L % 3}, Z3-SU(2)_R^2 {su2R % 3} (need 0 mod 3); SU(4)^2 {su4}, SO(N)^2 {soN}, grav {grav}, cubic {cube}")

print("\n=== B: G_SM-singlet subspace of Sym^2(16) by weights ===")
s3 = np.sqrt(3)
c3 = [(0.5, 0.5/s3), (-0.5, 0.5/s3), (0.0, -1/s3)]
states = []   # (h1, h2, T3L, Y, name)
for c in c3:
    for t in (0.5, -0.5): states.append((c[0], c[1], t, 1/6, 'Q'))
for c in c3: states.append((-c[0], -c[1], 0, -2/3, 'uc'))
for c in c3: states.append((-c[0], -c[1], 0, 1/3, 'dc'))
for t in (0.5, -0.5): states.append((0, 0, t, -0.5, 'L'))
states.append((0, 0, 0, 1.0, 'ec')); states.append((0, 0, 0, 0.0, 'nuc'))
assert len(states) == 16
w = np.array([s[:4] for s in states])
zero = [(states[i][4], states[j][4]) for i in range(16) for j in range(i, 16) if np.allclose(w[i] + w[j], 0)]
print(f"  zero-weight states in Sym^2(16): {len(zero)} -> {zero}  (G_SM singlets <= this; nu^c nu^c is one => exactly 1)")
