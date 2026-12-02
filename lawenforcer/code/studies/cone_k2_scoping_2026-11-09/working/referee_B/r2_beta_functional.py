"""Referee B, check 2 (9 Nov 2026): the one-loop beta functions of the X_R-only quartic V = alpha t^2 + beta q,
t = tr X^+X, q = tr (X^+X)^2, rebuilt from the general functional and compared with the record (PQ l.272, l.303-305,
used by working/B/b2_taf_x_estimate.py).

Functional (Landau gauge / MS-bar, one loop): 16 pi^2 dV/dt = (1/2) tr V''^2 + (3/2) tr M_V^4 - 3 sum_a g_a^2 C2_a (phi.grad V),
with V'' the 16 x 16 real Hessian in canonical real fields (X = (phi_re + i phi_im)/sqrt 2). C2(4) = 15/8, C2(2) = 3/4.
The output at unit norm along the product (q = t^2) and the entangled (q = t^2/2) orientation gives two linear equations
for (16 pi^2 beta_alpha, 16 pi^2 beta_beta); a third, random orientation checks that nothing outside span{t^2, q} appears.
Also: the Yukawa pieces for a singlet completion y (psi^c_i . X) N_j (family-diagonal y), used only for the TAF remark
(fermion box via -tr(M_F M_F^+)^2 with symmetric Weyl mass matrix; anomalous dimension from Tr Y^+Y).
Run: py -3.11 -B r2_beta_functional.py > r2_beta_functional_output.txt
"""
import numpy as np
import sympy as sp

rng = np.random.default_rng(20261109)

# symbolic Hessian of V in the 16 real fields
ph = sp.symbols('p0:16', real=True)
Xs = sp.Matrix(4, 2, lambda i, a: (ph[2 * i + a] + sp.I * ph[8 + 2 * i + a]) / sp.sqrt(2))
XX = (Xs.H * Xs).applyfunc(sp.expand)
t_s = sp.expand(XX.trace())
q_s = sp.expand((XX * XX).trace())
al, be = sp.symbols('al be', real=True)
V = sp.expand(al * t_s**2 + be * q_s)
grad = [sp.diff(V, p) for p in ph]
Hs = sp.Matrix(16, 16, lambda i, j: sp.diff(grad[i], ph[j]))
H_f = sp.lambdify((ph, al, be), Hs, 'numpy')
V_f = sp.lambdify((ph, al, be), V, 'numpy')
g_f = sp.lambdify((ph, al, be), sp.Matrix(grad), 'numpy')
t_f = sp.lambdify((ph,), t_s, 'numpy')
q_f = sp.lambdify((ph,), q_s, 'numpy')


def gens(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; out.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; out.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        m[:k, :k] = np.eye(k); m[k, k] = -k
        out.append(m / np.sqrt(2 * k * (k + 1)))
    return out


def realify(L):
    return np.block([[L.real, -L.imag], [L.imag, L.real]])


# real generators in the SAME field ordering as ph: phi = (Re vec X, Im vec X) * sqrt 2, vec index 2I + a
th4 = [realify(np.kron(1j * T, np.eye(2))) for T in gens(4)]
th2 = [realify(np.kron(np.eye(4), -1j * t.T)) for t in gens(2)]


def flow(phi, a, b, g4, gR):
    Hm = np.array(H_f(phi, a, b), dtype=float)
    scal = 0.5 * np.sum(Hm * Hm)
    C = np.array([g4 * (th @ phi) for th in th4] + [gR * (th @ phi) for th in th2])
    M2 = C @ C.T
    gauge = 1.5 * np.sum(M2 * M2)
    gr = np.array(g_f(phi, a, b), dtype=float).ravel()
    anom = -3.0 * (g4**2 * 15 / 8 + gR**2 * 3 / 4) * (phi @ gr)
    return scal + gauge + anom


def phi_of(X):
    z = X.reshape(8)
    return np.sqrt(2.0) * np.concatenate([z.real, z.imag])


Xp = np.zeros((4, 2), complex); Xp[3, 0] = 1
Xe = np.zeros((4, 2), complex); Xe[0, 0] = Xe[1, 1] = 1 / np.sqrt(2)


def record(a, b, g4, gR):
    ba = 48 * a * a + 48 * a * b + 12 * b * b + (27 / 32 * g4**4 + 27 / 8 * g4**2 * gR**2 + 9 / 8 * gR**4) \
        - (22.5 * g4**2 + 9 * gR**2) * a
    bb = 24 * a * b + 24 * b * b + 2.25 * g4**2 * (g4**2 - gR**2) - (22.5 * g4**2 + 9 * gR**2) * b
    return ba, bb


print("(1) ONE-LOOP BETA FUNCTIONS OF (alpha, beta) FROM THE GENERAL FUNCTIONAL vs THE RECORD")
worst = 0.0
for k in range(6):
    a, b = rng.normal(scale=0.3, size=2)
    g4, gR = rng.uniform(0.3, 0.9, size=2)
    fp = flow(phi_of(Xp), a, b, g4, gR)       # = beta_a + beta_b      (t = 1, q = 1)
    fe = flow(phi_of(Xe), a, b, g4, gR)       # = beta_a + beta_b / 2  (t = 1, q = 1/2)
    bb = 2 * (fp - fe)
    ba = fp - bb
    ra, rb = record(a, b, g4, gR)
    # random orientation and random norm: must equal ba t^2 + bb q
    X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    phr = phi_of(X)
    fr = flow(phr, a, b, g4, gR)
    pr = ba * t_f(phr) ** 2 + bb * q_f(phr)
    worst = max(worst, abs(ba - ra), abs(bb - rb), abs(fr - pr) / max(1.0, abs(fr)))
    if k < 3:
        print(f"    a={a:+.4f} b={b:+.4f} g4={g4:.4f} gR={gR:.4f}: functional (ba, bb) = ({ba:+.12f}, {bb:+.12f});"
              f" record ({ra:+.12f}, {rb:+.12f}); random-X residual {abs(fr - pr):.1e}")
print(f"    max deviation over 6 random points (record formula and span check): {worst:.2e}")

# SM calibration of the same functional: V = lam (H^+H)^2, 16pi^2 beta_lam = 24 lam^2 - (9 g^2 + 3 g'^2) lam + box
print()
print("(2) SM CALIBRATION OF THE SAME FUNCTIONAL (scalar + anomalous terms)")
hs = sp.symbols('h0:4', real=True)
Hc = sp.Matrix([(hs[0] + sp.I * hs[2]) / sp.sqrt(2), (hs[1] + sp.I * hs[3]) / sp.sqrt(2)])
lam = sp.symbols('lam', real=True)
VH = sp.expand(lam * ((Hc.H * Hc)[0, 0]) ** 2)
HH = sp.Matrix(4, 4, lambda i, j: sp.diff(VH, hs[i], hs[j]))
scal = sp.simplify(sp.Rational(1, 2) * sum(HH[i, j] ** 2 for i in range(4) for j in range(4)))
norm = sp.expand((Hc.H * Hc)[0, 0])
print("    (1/2) tr V''^2 / (H^+H)^2 =", sp.simplify(scal / norm**2), " (expected 24 lam^2)")
print("    anomalous term: -3 (3/4 g^2 + 1/4 g'^2) * 4 lam = -(9 g^2 + 3 g'^2) lam  (by construction, phi.grad V = 4V)")

# Yukawa pieces of a singlet completion, family-diagonal y (3 families of psi^c in the 8, 3 singlets N)
print()
print("(3) SINGLET COMPLETION y (psi^c_i . X) N_i: fermion box and X anomalous dimension (numerical)")
yv = 0.7
for name, X in (("product", Xp), ("entangled", Xe)):
    z = X.reshape(8)
    D = np.kron(yv * np.eye(3), z.reshape(8, 1))          # (24 x 3)
    MF = np.zeros((27, 27), complex); MF[:24, 24:] = D; MF[24:, :24] = D.T   # M_N -> 0 for the quartic log
    MM = MF @ MF.conj().T
    print(f"    {name:9s}: tr(M_F M_F^+)^2 = {np.trace(MM @ MM).real:.10f}  (expected 6 y^4 t^2 = {6 * yv**4:.10f})")
print("    so 16 pi^2 beta_alpha gets -6 y^4 (shape-blind) and nothing reaches beta_beta: THEOREM for C2.")
print("    X anomalous dimension: 16 pi^2 gamma_X = (1/2) Tr Y_A^+ Y_A = 3 y^2  -> +12 y^2 in each quartic beta.")
