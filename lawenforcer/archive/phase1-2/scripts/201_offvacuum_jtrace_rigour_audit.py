"""
Script 201 -- Rigour audit of the proposed off-vacuum J-trace control.

This is a falsification-and-replacement test for script 200.  It separates

  (a) the spinor fundamental symmetry used for Cl(6,4), and
  (b) the rank-one conformal fundamental symmetry J = 1 - 2 P_- used in
      def:krein-structure and thm:krein-jtrace.

They are not the same object.  It also tests the claimed implication

    J-self-adjoint + ||W|| < gap  =>  real spectrum.

That implication is false when an eigenspace is of mixed Krein type.  An
arbitrarily small J-self-adjoint perturbation can split a degenerate real
eigenvalue into a complex-conjugate pair.  This is not fatal to the heat-trace
programme: the final part gives an explicit KK tower with non-real spectrum at
every level for which the heat-trace difference is absolutely summable and
quadratic in ||W||.

The correct off-vacuum target is therefore parameter-ellipticity/sectoriality
and trace-ideal control of the heat or resolvent difference, not real-spectrum
persistence.
"""

import numpy as np


PASS = []


def check(name, ok, detail=""):
    PASS.append(bool(ok))
    tag = "PASS" if ok else "FAIL"
    print(f"  [{tag}] {name}" + (f"  --  {detail}" if detail else ""))


TOL = 1e-11


def kron_all(*matrices):
    out = np.array([[1.0 + 0.0j]])
    for matrix in matrices:
        out = np.kron(out, matrix)
    return out


sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)

# The same finite-dimensional Clifford model as script 200.
gamma_e = []
for k in range(1, 6):
    gamma_e.append(kron_all(*([sz] * (k - 1)), sx, *([I2] * (5 - k))))
    gamma_e.append(kron_all(*([sz] * (k - 1)), sy, *([I2] * (5 - k))))

eta_f = [1] * 6 + [-1] * 4
gamma_f = [gamma_e[a] if eta_f[a] > 0 else 1j * gamma_e[a]
           for a in range(10)]

g0 = np.block([[I2, 0 * I2], [0 * I2, -I2]])
g1 = np.block([[0 * I2, sx], [-sx, 0 * I2]])
g2 = np.block([[0 * I2, sy], [-sy, 0 * I2]])
g3 = np.block([[0 * I2, sz], [-sz, 0 * I2]])
g5 = 1j * g0 @ g1 @ g2 @ g3
gamma_x = [g0, g1, g2, g3]

j_f = gamma_f[6] @ gamma_f[7] @ gamma_f[8] @ gamma_f[9]
if not np.allclose(j_f @ j_f, np.eye(32), atol=TOL):
    j_f = 1j * j_f
j_spin = np.kron(np.eye(4), j_f)

print("=" * 78)
print("PART 1 -- THE TWO FUNDAMENTAL SYMMETRIES MUST NOT BE IDENTIFIED")
print("=" * 78)

check("spinor J is a Hermitian involution",
      np.allclose(j_spin, j_spin.conj().T, atol=TOL)
      and np.allclose(j_spin @ j_spin, np.eye(128), atol=TOL))

j_eigs = np.linalg.eigvalsh(j_spin)
n_negative = int(np.sum(j_eigs < -0.5))
check("Cl(6,4) spinor J is NOT the manuscript's rank-one conformal J",
      n_negative == 64,
      f"negative index on the 128 block = {n_negative}, not 1")

def gamma_mn(mu, nu):
    return 0.25 * (gamma_x[mu] @ gamma_x[nu]
                   - gamma_x[nu] @ gamma_x[mu])


w_c = np.kron(gamma_mn(0, 1) @ g5, gamma_f[2])
sigma_12 = 0.25 * (gamma_f[0] @ gamma_f[1]
                   - gamma_f[1] @ gamma_f[0])
w_d = np.kron(g5, sigma_12)
w_e = np.kron(np.eye(4), gamma_f[7])
classes = {"(c)": w_c, "(d)": w_d, "(e)": w_e}
residuals = {
    name: np.linalg.norm(j_spin @ w @ j_spin - w.conj().T, 2)
    for name, w in classes.items()
}
check("script-200 representatives are not all J-spin-self-adjoint",
      any(value > TOL for value in residuals.values()),
      ", ".join(f"{name}: {value:.3g}" for name, value in residuals.items()))

print()
print("=" * 78)
print("PART 2 -- ARBITRARILY SMALL J-SELF-ADJOINT PERTURBATIONS CAN COMPLEXIFY")
print("=" * 78)

lam, c_shift = 1.5, 0.9
gap = float(np.sqrt(lam ** 2 + c_shift ** 2))
d_level = np.kron(g5, lam * gamma_f[0] + c_shift * gamma_f[1])
check("vacuum level is Hilbert-self-adjoint and commutes with J-spin",
      np.allclose(d_level, d_level.conj().T, atol=TOL)
      and np.allclose(d_level @ j_spin, j_spin @ d_level, atol=TOL))

# The +gap eigenspace is of mixed Krein type.  Select one J-positive and one
# J-negative unit vector in it and couple them by the canonical 2x2
# J-self-adjoint off-diagonal block [[0,e],[-e,0]].
evals, evecs = np.linalg.eigh(d_level)
q_plus_gap = evecs[:, np.abs(evals - gap) < 1e-8]
j_restricted = q_plus_gap.conj().T @ j_spin @ q_plus_gap
jvals, jvecs = np.linalg.eigh(j_restricted)
u_plus = q_plus_gap @ jvecs[:, np.argmax(jvals)]
u_minus = q_plus_gap @ jvecs[:, np.argmin(jvals)]
u_plus /= np.linalg.norm(u_plus)
u_minus /= np.linalg.norm(u_minus)

eps = gap * 1e-3
w_small = eps * (np.outer(u_plus, u_minus.conj())
                 - np.outer(u_minus, u_plus.conj()))
small_norm = float(np.linalg.norm(w_small, 2))
check("constructed W is J-self-adjoint and arbitrarily smaller than the gap",
      np.allclose(j_spin @ w_small @ j_spin, w_small.conj().T, atol=TOL)
      and small_norm < gap / 100,
      f"||W||/gap = {small_norm / gap:.3e}")

perturbed_eigs = np.linalg.eigvals(d_level + w_small)
max_imag = float(np.max(np.abs(perturbed_eigs.imag)))
check("the below-gap perturbation creates a complex-conjugate pair",
      max_imag > 0.9 * eps,
      f"max |Im eigenvalue| = {max_imag:.6g}, expected {eps:.6g}")

print()
print("=" * 78)
print("PART 3 -- THE TRACE FORMULA IN SCRIPT 200 IS NOT THE COMPLEX HEAT TRACE")
print("=" * 78)

t = 0.15
# On the two-dimensional mixed-type subspace the exact eigenvalues are
# gap +/- i eps.  Script 200 retained only Re[(gap+i eps)^2] in the exponential.
exact_pair = (np.exp(-t * (gap + 1j * eps) ** 2)
              + np.exp(-t * (gap - 1j * eps) ** 2))
surrogate_pair = 2 * np.exp(-t * (gap ** 2 - eps ** 2))
check("discarding the heat-kernel phase changes the trace",
      abs(exact_pair - surrogate_pair) > 1e-12,
      f"|exact - surrogate| = {abs(exact_pair - surrogate_pair):.3e}")

# The proposed Weyl-shift envelope is O(||W||), so even a valid instance of
# that bound could not establish the claimed O(||W||^2) result.
def proposed_envelope(w_norm):
    return abs(np.exp(-t * (gap - w_norm) ** 2)
               - np.exp(-t * gap ** 2))

e1, e2 = gap * 1e-5, gap * 5e-6
linear_ratio = proposed_envelope(e1) / proposed_envelope(e2)
check("the proposed envelope is linear, not quadratic, at small ||W||",
      1.9 < linear_ratio < 2.1,
      f"B(e)/B(e/2) = {linear_ratio:.6f} (quadratic would give 4)")

print()
print("=" * 78)
print("PART 4 -- REPLACEMENT ROUTE: COMPLEX SPECTRUM WITH A CONVERGENT KK TRACE")
print("=" * 78)

# Direct sum of 2x2 mixed-type levels.  The same bounded perturbation acts at
# every level, so non-real pairs proliferate across the whole tower.  Yet the
# heat-trace difference is an absolutely convergent Gaussian sum.
levels = np.arange(0, 300, dtype=float)
gaps = levels + 1.5

def tower_difference(epsilon):
    exact = (2 * np.exp(-t * (gaps ** 2 - epsilon ** 2))
             * np.cos(2 * t * gaps * epsilon))
    vacuum = 2 * np.exp(-t * gaps ** 2)
    return exact - vacuum

diff = tower_difference(0.05)
check("non-real pairs may occur at every KK level",
      np.all(gaps > 0.05),
      "the construction gives g_k +/- i*0.05 for all 300 tested levels")
check("the corresponding heat-trace difference is absolutely summable",
      np.isfinite(np.sum(np.abs(diff))) and abs(diff[-1]) < 1e-250,
      f"sum |Delta Tr_k| = {np.sum(np.abs(diff)):.6e}")

norms = np.array([0.04, 0.02, 0.01, 0.005])
sums = np.array([abs(np.sum(tower_difference(value))) for value in norms])
slope = float(np.polyfit(np.log(norms), np.log(sums), 1)[0])
check("the convergent tower difference starts quadratically",
      1.98 < slope < 2.02,
      f"log-log slope = {slope:.6f}")

print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 201):
  * Script 200's spinor J has negative index 64 per displayed block and cannot
    be used as the rank-one conformal J of thm:krein-jtrace.
  * A gap and J-self-adjointness do not protect reality on mixed-type
    eigenspaces; complex pairs can occur for arbitrarily small bounded W and
    at every KK level.
  * This does not obstruct the useful target.  The explicit tower has an
    absolutely convergent heat-trace difference with O(||W||^2) onset despite
    complex spectrum at every level.
  * The next proof obligation is stability of parameter-ellipticity (or an
    appropriate sectorial Feynman resolvent estimate) for the ACTUAL rotated
    off-vacuum operator, followed by a Duhamel/Schatten bound for the J-trace
    difference.  No real-spectrum theorem is needed.
""")

raise SystemExit(0 if n_pass == len(PASS) else 1)
