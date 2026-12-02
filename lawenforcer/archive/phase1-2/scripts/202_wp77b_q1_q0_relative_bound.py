"""
Script 202 -- WP-7.7B: extraction of Q1/Q0 and the correct off-vacuum
relative-form estimate after base Wick rotation and the GHP conformal rotation.

The calculation uses a single, consistently Euclidean Cl(14) representation.
It does not identify the spinor Clifford involution with the rank-one conformal
fundamental symmetry.

For an operator-affine path

    D_s = D_0 + s W,

with W a bounded multiplication endomorphism assembled from the continued
connection, Shiab, T-tensor, and mean-curvature terms,

    P_s = D_s^2 = P_0 + s Q_1 + s^2 Q_0,
    Q_1 = {D_0,W},              Q_0 = W^2.

Q_1 has differential order at most one and Q_0 has order zero.  The key form
estimate is

    |<u,Q_1 u>| <= delta ||D_0 u||^2 + delta^{-1} ||W||^2 ||u||^2.

For a nonlinear path in the underlying fields, W_s=s W_1+s^2 W_2+..., the
second coefficient is W_1^2+{D_0,W_2}; this is recorded as a distinct case.
"""

import numpy as np


PASS = []


def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}"
          + (f"  --  {detail}" if detail else ""))


TOL = 2e-10


def kron_all(*matrices):
    out = np.array([[1.0 + 0.0j]])
    for matrix in matrices:
        out = np.kron(out, matrix)
    return out


sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
i2 = np.eye(2, dtype=complex)


def euclidean_gammas(dimension):
    """Hermitian complex representation of Euclidean Cl(d), d even."""
    assert dimension % 2 == 0
    count = dimension // 2
    result = []
    for k in range(count):
        result.append(kron_all(*([sz] * k), sx, *([i2] * (count-k-1))))
        result.append(kron_all(*([sz] * k), sy, *([i2] * (count-k-1))))
    return result


g_x = euclidean_gammas(4)
g_f = euclidean_gammas(10)
i4 = np.eye(4, dtype=complex)
i32 = np.eye(32, dtype=complex)
i128 = np.eye(128, dtype=complex)

g5 = g_x[0] @ g_x[1] @ g_x[2] @ g_x[3]
g_f_chir = 1j * np.linalg.multi_dot(g_f)
gamma = [np.kron(g, i32) for g in g_x]
gamma += [np.kron(g5, g) for g in g_f]
gamma15 = np.kron(g5, g_f_chir)

print("=" * 78)
print("PART 1 -- ONE CONSISTENT POST-GHP CLIFFORD STAGE")
print("=" * 78)

clifford_ok = all(
    np.allclose(gamma[a] @ gamma[b] + gamma[b] @ gamma[a],
                2 * (a == b) * i128, atol=TOL)
    for a in range(14) for b in range(14)
)
check("post-GHP matrices form Euclidean Cl(14)", clifford_ok)
check("Gamma_15 is a Hermitian involution anticommuting with all Gamma^A",
      np.allclose(gamma15, gamma15.conj().T, atol=TOL)
      and np.allclose(gamma15 @ gamma15, i128, atol=TOL)
      and all(np.allclose(gamma15 @ g + g @ gamma15, 0, atol=TOL)
              for g in gamma))

# A genuine vacuum symbol/mode: 14 Euclidean momenta plus the Schur/MM shift c.
rng = np.random.default_rng(202)
xi = rng.normal(size=14)
c_schur = 0.37
d0 = sum(float(xi[a]) * gamma[a] for a in range(14)) + c_schur * gamma15
m2 = float(np.dot(xi, xi) + c_schur ** 2)
p0 = d0 @ d0
check("vacuum square has the v94 Schur form (|xi|^2+c_k^2) I",
      np.allclose(p0, m2 * i128, atol=2e-9), f"m^2 = {m2:.6f}")

print()
print("=" * 78)
print("PART 2 -- CONTINUED (a),(c),(d),(e) TERMS ARE ORDER-ZERO W")
print("=" * 78)

def bivector(gammas, a, b):
    return 0.25 * (gammas[a] @ gammas[b] - gammas[b] @ gammas[a])

# (a) variation of the gauge connection in D_mu^gauge.
sigma_f_01 = bivector(g_f, 0, 1)
w_a = 0.17j * np.kron(g_x[0], sigma_f_01)  # i times anti-Hermitian generator

# (c) Shiab curvature endomorphism.  gamma^{mu nu} gamma_5 is
# anti-Hermitian in the Euclidean continuation, so the Feynman/Wick phase i
# makes the displayed continued representative Hermitian.
w_c = 0.11j * np.kron(bivector(g_x, 0, 1) @ g5, g_f[2])

# (d) T-tensor: gamma_5 gamma^mu and Sigma_ab are both anti-Hermitian;
# their tensor product is Hermitian.
w_d = 0.13 * np.kron(g5 @ g_x[2], bivector(g_f, 3, 4))

# (e) standard mean-curvature Clifford multiplication.  The manuscript does
# not display its coefficient, so this representative tests only the robust
# order-zero/boundedness statement, not that missing normalisation.
w_e = 0.07 * np.kron(g5, g_f[5])
w = w_a + w_c + w_d + w_e

pieces = {"(a)-connection": w_a, "(c)-Shiab": w_c,
          "(d)-T": w_d, "(e)-mean-curvature": w_e}
hermitian_residuals = {
    name: np.linalg.norm(piece - piece.conj().T, ord='fro')
    for name, piece in pieces.items()
}
check("all continued representatives are bounded Hermitian endomorphisms",
      max(hermitian_residuals.values()) < TOL,
      ", ".join(f"{key}: {value:.1e}"
                for key, value in hermitian_residuals.items()))

w_norm = float(np.linalg.norm(w, 2))
check("combined W has a finite operator norm", np.isfinite(w_norm),
      f"||W|| = {w_norm:.6f}")

print()
print("=" * 78)
print("PART 3 -- EXACT Q1/Q0 EXTRACTION AND DIFFERENTIAL ORDER")
print("=" * 78)

q1 = d0 @ w + w @ d0
q0 = w @ w
s = 0.23
ps_direct = (d0 + s * w) @ (d0 + s * w)
ps_expanded = p0 + s * q1 + s ** 2 * q0
check("(D0+sW)^2 = P0+s{D0,W}+s^2 W^2 exactly",
      np.allclose(ps_direct, ps_expanded, atol=2e-10))

# {D0,W}=2 W D0+[D0,W].  For variable coefficients the commutator is
# multiplication by the covariant derivative of W plus a bounded algebraic
# commutator; this identity gives the graph-norm estimate.
graph_identity = q1 - (2 * w @ d0 + (d0 @ w - w @ d0))
check("Q1 = 2 W D0 + [D0,W] (graph-norm decomposition)",
      np.linalg.norm(graph_identity, ord='fro') < TOL)

# Scale the cotangent variable.  Q1 must grow as r (order one), whereas Q0 is
# independent of r (order zero); both are lower than the r^2 principal square.
direction = xi / np.linalg.norm(xi)
radii = np.array([8.0, 16.0, 32.0, 64.0])
q1_norms = []
q0_norms = []
for radius in radii:
    dr = sum(float(radius * direction[a]) * gamma[a] for a in range(14))
    q1_norms.append(np.linalg.norm(dr @ w + w @ dr, ord='fro'))
    q0_norms.append(np.linalg.norm(q0, ord='fro'))
slope_q1 = float(np.polyfit(np.log(radii), np.log(q1_norms), 1)[0])
slope_q0 = float(np.polyfit(np.log(radii), np.log(q0_norms), 1)[0])
check("Q1 is first order and Q0 is zeroth order",
      0.98 < slope_q1 < 1.02 and abs(slope_q0) < 1e-10,
      f"symbol slopes: Q1={slope_q1:.6f}, Q0={slope_q0:.6f}")

print()
print("=" * 78)
print("PART 4 -- INFINITESIMAL RELATIVE FORM BOUND")
print("=" * 78)

delta = 0.31
form_ok = True
worst_ratio = 0.0
for _ in range(80):
    u = rng.normal(size=128) + 1j * rng.normal(size=128)
    u /= np.linalg.norm(u)
    lhs = abs(np.vdot(u, q1 @ u))
    rhs = (delta * np.linalg.norm(d0 @ u) ** 2
           + (w_norm ** 2 / delta) * np.linalg.norm(u) ** 2)
    form_ok &= lhs <= rhs * (1 + 2e-12)
    worst_ratio = max(worst_ratio, float(lhs / rhs))
check("|<u,Q1u>| <= delta||D0u||^2+delta^-1||W||^2||u||^2",
      form_ok, f"worst sampled lhs/rhs = {worst_ratio:.6f}")

# As |xi| grows, the relative contribution of Q1+Q0 to the quadratic symbol
# goes to zero, which is the elementary core of parameter-elliptic stability.
relative = []
for radius in radii:
    dr = sum(float(radius * direction[a]) * gamma[a] for a in range(14))
    lower = dr @ w + w @ dr + q0
    relative.append(np.linalg.norm(lower, ord='fro')
                    / np.linalg.norm(dr @ dr, ord='fro'))
decay_slope = float(np.polyfit(np.log(radii), np.log(relative), 1)[0])
check("lower-order symbol/principal symbol -> 0 at high covector",
      decay_slope < -0.95 and relative[-1] < relative[0] / 7,
      f"decay slope = {decay_slope:.6f}")

print()
print("=" * 78)
print("PART 5 -- THE RANK-ONE J-CONTRIBUTION IS A SEPARATE CONDITION")
print("=" * 78)

# This J_conf is deliberately an abstract rank-one conformal symmetry, not the
# Cl(6,4) spinor fundamental symmetry.  First select an actual displayed
# channel for which the ORDINARY Clifford trace of Q1 vanishes.  (The combined
# W need not have this property: a mean-curvature component aligned with a
# vacuum Clifford direction can already give a bulk linear term.)
channel_q1 = {
    name: d0 @ piece + piece @ d0 for name, piece in pieces.items()
}
eligible = [(name, pieces[name], value) for name, value in channel_q1.items()
            if abs(np.trace(value)) < 1e-9
            and np.linalg.norm(value, ord='fro') > 1e-8]
probe_name, w_probe, q1_probe = eligible[0]

# Choose the negative conformal vector to expose the largest diagonal matrix
# element of that bulk-traceless Q1 channel.
q1_evals, q1_evecs = np.linalg.eigh(q1_probe)
v_minus = q1_evecs[:, np.argmax(np.abs(q1_evals))]
p_minus = np.outer(v_minus, v_minus.conj())
j_conf = i128 - 2 * p_minus
t = 0.08

def j_heat_trace(operator):
    eigenvalues, eigenvectors = np.linalg.eigh(operator)
    weights = np.einsum('ij,ji->i', eigenvectors.conj().T @ j_conf,
                        eigenvectors).real
    return float(np.sum(weights * np.exp(-t * eigenvalues)))

ds = 2e-5
derivative_numeric = (
    j_heat_trace((d0 + ds*w_probe) @ (d0 + ds*w_probe))
    - j_heat_trace((d0 - ds*w_probe) @ (d0 - ds*w_probe))
) / (2 * ds)
derivative_exact = float(
    (-t * np.exp(-t*m2) * np.trace(j_conf @ q1_probe)).real
)
check("rank-one J heat-trace derivative matches the exact Duhamel formula",
      abs(derivative_numeric - derivative_exact)
      < 2e-5 * max(1.0, abs(derivative_exact)),
      f"numeric={derivative_numeric:.6e}, exact={derivative_exact:.6e}")
check("bulk Clifford trace cancellation does not force the rank-one term to vanish",
      abs(np.trace(q1_probe)) < 1e-9 and abs(derivative_exact) > 1e-5,
      f"channel={probe_name}, Tr Q1={np.trace(q1_probe).real:.2e}, "
      f"d/ds Tr_J={derivative_exact:.3e}")

print()
print("=" * 78)
print("PART 6 -- HEAT-TRACE SUMMABILITY WITH 13-DIMENSIONAL WEYL GROWTH")
print("=" * 78)

# A Schur block D_k=diag(g_k,-g_k) perturbed by an anticommuting Hermitian
# endomorphism s sigma_x has square (g_k^2+s^2)I.  Use shell multiplicity
# ~k^12, the Weyl growth for the 13 compact spatial/internal directions left
# after taking density per unit Lorentzian time.
levels = np.arange(0, 240, dtype=float)
gaps = levels + 1.5
multiplicity = (levels + 1.0) ** 12

def tower_delta(amplitude, heat_time=0.04):
    return (2 * multiplicity
            * (np.exp(-heat_time * (gaps**2 + amplitude**2))
               - np.exp(-heat_time * gaps**2)))

delta_tower = tower_delta(0.07)
check("heat-trace difference is absolutely summable despite k^12 shell growth",
      np.isfinite(np.sum(np.abs(delta_tower)))
      and abs(delta_tower[-1]) < 1e-250,
      f"sum |Delta Tr_k| = {np.sum(np.abs(delta_tower)):.6e}")

amplitudes = np.array([0.08, 0.04, 0.02, 0.01])
totals = np.array([abs(np.sum(tower_delta(value))) for value in amplitudes])
tower_slope = float(np.polyfit(np.log(amplitudes), np.log(totals), 1)[0])
check("when the linear trace coefficient vanishes, the tower starts at O(||W||^2)",
      1.995 < tower_slope < 2.005,
      f"log-log slope = {tower_slope:.6f}")

print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 202):
  * After both rotations, the connection, Shiab, T-tensor and standard
    mean-curvature contributions are bounded order-zero endomorphisms W.
  * Along an operator-affine path, Q1={D0,W} is first order, Q0=W^2 is bounded,
    and Q1 is infinitesimally form-bounded with respect to P0=D0^2.  Therefore
    the principal symbol and parameter-ellipticity are stable locally.
  * Ordinary Clifford-trace cancellation is insufficient even in a rank-one
    conformal truncation.  Script 203 shows that the GLOBAL conformal projection
    is actually infinite-rank, so the final condition must be formulated in the
    full GHP/sectorial contour calculus rather than as P_- Q1 P_-=0.
  * Once that linear condition holds, heat smoothing beats the full k^12 Weyl
    shell growth and the off-vacuum trace difference begins quadratically.

Not proved here: the missing coefficient/formula for D_H in the manuscript;
the Wick/Feynman phases of every physical field channel; stability of the full
infinite-mode conformal contour; and a uniform common Agmon angle beyond the
bounded-sublevel atlas already asserted in
thm:actual-uniform-APS-Feynman-atlas.  See script 203 and
CONFORMAL_NEGATIVE_INDEX_PROBLEM_v94.md for the global-index correction.
""")

raise SystemExit(0 if n_pass == len(PASS) else 1)
