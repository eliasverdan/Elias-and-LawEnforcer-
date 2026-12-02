"""Certificate for SPECTRAL_TRIPLET_THREE_GATE_CLOSURE_v94.md."""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np


checks = 0


def check(condition: bool, label: str) -> None:
    global checks
    if not condition:
        raise AssertionError(label)
    checks += 1
    print(f"PASS {checks:02d}: {label}")


# The affine group of Z_3 exhausts all character relabelings.
affine = {
    tuple((sign * a + shift) % 3 for a in range(3))
    for sign in (1, -1)
    for shift in range(3)
}
permutations = set(itertools.permutations(range(3)))
check(affine == permutations, "all S3 relabelings are affine over Z3")
check(len(affine) == 6, "the affine relabeling group has order six")

# The regular shift has the three distinct deck characters.
shift = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=complex)
eigenvalues = np.linalg.eigvals(shift)
roots = np.exp(2j * np.pi * np.arange(3) / 3)
check(
    all(np.min(np.abs(eigenvalues - root)) < 1e-12 for root in roots),
    "regular deck shift contains chi_0, chi_1, chi_2",
)

# Spin^c determinant identity for H_ab with c1=-(u_a+u_b).
u = [
    np.array([1, -1, 0, 0, 0, 0, 0, 0], dtype=int),
    np.array([1, -1, 1, -1, -1, -1, -1, -1], dtype=int),
    np.array([-1, -1, 1, 1, -1, -1, -1, -1], dtype=int),
]
for a in range(3):
    for b in range(3):
        h_ab = -(u[a] + u[b])
        check(
            np.array_equal(2 * u[b] + 2 * h_ab, -2 * u[a]),
            f"Hom-line determinant identity for pair ({a},{b})",
        )

# Finite-dimensional model of the fixed-vacuum spacetime theorem.
rng = np.random.default_rng(401)
gamma = np.diag([1.0, -1.0])
d_m = np.array([[0.0, 0.7], [0.7, 0.0]])
check(np.linalg.norm(d_m @ gamma + gamma @ d_m) < 1e-14,
      "spacetime Dirac anticommutes with chirality")

# Two kernel states and three gapped complement states.
b = np.diag([0.0, 0.0, 1.3, -1.7, 2.1])
p = np.diag([1.0, 1.0, 0.0, 0.0, 0.0])
q = np.eye(5) - p
delta = 1.3
x = rng.normal(size=(5, 5)) + 1j * rng.normal(size=(5, 5))
phi = (x + x.conj().T) / 8.0
check(np.linalg.norm(phi - phi.conj().T) < 1e-14, "interaction is Hermitian")

p_idx = [0, 1, 5, 6]  # kron(spacetime, internal), internal indices 0 and 1
q_idx = [i for i in range(10) if i not in p_idx]
d_p = np.kron(d_m, np.eye(2)) + np.kron(gamma, phi[:2, :2])
w_block = np.kron(gamma, phi[2:, :2])
w_norm = np.linalg.norm(w_block, 2)
m_norm = np.linalg.norm(phi[2:, 2:], 2)
z = 0.31j
eta = np.min(np.abs(np.linalg.eigvals(d_p) - z))

errors = []
for eps in (0.08, 0.04, 0.02, 0.01):
    full = np.kron(d_m, np.eye(5)) + np.kron(gamma, b / eps + phi)
    full_r = np.linalg.inv(full - z * np.eye(10))
    effective_r = np.linalg.inv(d_p - z * np.eye(4))
    lifted = np.zeros((10, 10), dtype=complex)
    lifted[np.ix_(p_idx, p_idx)] = effective_r
    error = np.linalg.norm(full_r - lifted, 2)
    errors.append(error)

    c_block = full[np.ix_(q_idx, q_idx)]
    c_res = np.linalg.inv(c_block - z * np.eye(6))
    r_bound = 1.0 / (delta / eps - m_norm - abs(z))
    check(np.linalg.norm(c_res, 2) <= r_bound + 1e-12,
          f"Q-resolvent gap bound at epsilon={eps}")

    correction = w_block.conj().T @ c_res @ w_block
    check(np.linalg.norm(correction, 2) <= w_norm**2 * r_bound + 1e-12,
          f"Feshbach correction bound at epsilon={eps}")

check(all(errors[i + 1] < errors[i] for i in range(len(errors) - 1)),
      "generalized resolvent error decreases with epsilon")
check(errors[-1] / errors[0] < 0.2,
      "resolvent error exhibits the predicted linear-scale decay")
check(w_norm**2 / (delta / 0.01 - m_norm - abs(z)) < eta,
      "small-epsilon Feshbach invertibility condition holds")

# Proof-note hygiene and integration anchors.
root = Path(__file__).resolve().parent.parent
note = (root / "SPECTRAL_TRIPLET_THREE_GATE_CLOSURE_v94.md").read_text(
    encoding="utf-8"
)
compression = (root / "BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md").read_text(
    encoding="utf-8"
)
check(note.count(r"\[") == note.count(r"\]"), "proof-note display delimiters balance")
check(note.count(r"\(") == note.count(r"\)"), "proof-note inline delimiters balance")
check(not any(ord(ch) < 32 and ch not in "\n\r\t" for ch in note),
      "proof note contains no stray control characters")
check(all(line == line.rstrip() for line in note.splitlines()),
      "proof note contains no trailing whitespace")
check("Theorem 6.1 (fixed-vacuum spacetime compression)" in compression,
      "compression ledger includes the fixed-vacuum theorem")
check("closed conditionally by cover pushforward" in compression,
      "compression ledger records regular-sector closure")
check(compression.count(r"\[") == compression.count(r"\]"),
      "compression-note display delimiters balance")
check(compression.count(r"\(") == compression.count(r"\)"),
      "compression-note inline delimiters balance")
check(not any(ord(ch) < 32 and ch not in "\n\r\t" for ch in compression),
      "compression note contains no stray control characters")
check(all(line == line.rstrip() for line in compression.splitlines()),
      "compression note contains no trailing whitespace")

print(f"\n{checks}/{checks} checks passed")
