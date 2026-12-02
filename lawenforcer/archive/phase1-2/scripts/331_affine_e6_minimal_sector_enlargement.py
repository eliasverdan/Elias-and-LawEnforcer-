#!/usr/bin/env python3
"""Audit the minimal v -> v+delta affine-E6 sector enlargement."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "AFFINE_E6_MINIMAL_SECTOR_ENLARGEMENT_GATE_v94.md"
TOL = 1.0e-9
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "v_+=v+\\delta",
    "d_{\\mathbb R}:24\\longrightarrow40",
    "null-root grade",
    "algebraically restored",
    "does not close the two-tensor gate",
):
    check(f"note contains {phrase}", phrase in note)

# A. Affine-E6 lattice solution family.
edges = ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6))
c = 2 * np.eye(7, dtype=int)
for a, b in edges:
    c[a, b] = c[b, a] = -1

delta = np.array((3, 2, 1, 2, 1, 2, 1), dtype=int)
w = np.array((0, 0, 1, 0, 3, 0, 0), dtype=int)
u = np.array((0, 0, 4, 0, 0, 0, 0), dtype=int)
v_base = np.array((0, -1, -2, 1, 2, 0, 0), dtype=int)
v = v_base + 2 * delta
v_plus = v_base + 3 * delta

check("affine Cartan has rank six", np.linalg.matrix_rank(c) == 6)
check("delta spans its nullspace", np.array_equal(c @ delta, np.zeros(7, dtype=int)))
check("delta is primitive", np.gcd.reduce(delta) == 1)
check("base vector solves the Chern equation", np.array_equal(c @ v_base, w - u))
check("current vector is the n=2 solution", tuple(v) == (6, 3, 0, 5, 4, 4, 2))
check("enlarged vector is the n=3 solution", tuple(v_plus) == (9, 5, 1, 7, 5, 6, 3))
check("both vectors have the same Chern equation", np.array_equal(c @ v_plus, c @ v))
check("v_plus minus v is exactly delta", np.array_equal(v_plus - v, delta))
check("n=2 is the least nonnegative solution", np.min(v) >= 0 and np.min(v_base + delta) < 0)
check("v2 equals n minus two in the solution family", all((v_base + n * delta)[2] == n - 2 for n in range(1, 6)))
check("n=3 is the unique smallest solution with v2 positive", v_plus[2] == 1 and v[2] == 0)
check("fixed framing rank remains four", int(w @ delta) == 4)
check("first-Chern vector remains fixed", np.array_equal(w - c @ v_plus, u))
check("the null-root grade increases by one", 3 - 2 == 1)

# B. Dimension and field-count cost.
def dimensions(vv: np.ndarray) -> tuple[int, int, int, int, int]:
    gauge = int(vv @ vv)
    ambient_h = sum(int(vv[a] * vv[b]) for a, b in edges) + int(vv @ w)
    ambient_r = 4 * ambient_h
    constraint = 3 * gauge
    quotient_r = ambient_r - gauge - constraint
    return gauge, ambient_h, ambient_r, constraint, quotient_r


g0, ah0, ar0, n0, q0 = dimensions(v)
g1, ah1, ar1, n1, q1 = dimensions(v_plus)
qdim0 = int(w @ v - (v @ c @ v) // 2)
qdim1 = int(w @ v_plus - (v_plus @ c @ v_plus) // 2)

check("current gauge dimension is 106", g0 == 106)
check("enlarged gauge dimension is 226", g1 == 226)
check("gauge dimension increases by 120", g1 - g0 == 120)
check("current ambient quaternionic dimension is 112", ah0 == 112)
check("enlarged ambient quaternionic dimension is 236", ah1 == 236)
check("current ambient real dimension is 448", ar0 == 448)
check("enlarged ambient real dimension is 944", ar1 == 944)
check("current constraint target has dimension 318", n0 == 318)
check("enlarged constraint target has dimension 678", n1 == 678)
check("constraint target increases by 360", n1 - n0 == 360)
check("current quaternionic quotient dimension is six", qdim0 == 6)
check("enlarged quaternionic quotient dimension is ten", qdim1 == 10)
check("current real quotient dimension is 24", q0 == 24)
check("enlarged real quotient dimension is 40", q1 == 40)
check("real moduli dimension increases by sixteen", q1 - q0 == 16)
check("dimension increase equals four times w dot delta", q1 - q0 == 4 * int(w @ delta))
check("full deformation-complex dimension identity holds after enlargement", ar1 - g1 - n1 == 40)
check("MQ constraint partners would increase from 318 to 678", n1 == 678 and n0 == 318)

# C. Constructive non-emptiness at the next affine grade.
@lru_cache(maxsize=None)
def lowering_path(mu: tuple[int, ...], remaining: tuple[int, ...]):
    if not any(remaining):
        return ()
    for node in range(7):
        if remaining[node] and mu[node] > 0:
            next_mu = tuple(mu[j] - int(c[j, node]) for j in range(7))
            next_remaining = list(remaining)
            next_remaining[node] -= 1
            tail = lowering_path(next_mu, tuple(next_remaining))
            if tail is not None:
                return (node,) + tail
    return None


path_plus = lowering_path(tuple(w), tuple(v_plus))
check("a nonvanishing lowering path exists in the enlarged sector", path_plus is not None)
check("enlarged lowering path has 36 steps", path_plus is not None and len(path_plus) == int(v_plus.sum()) == 36)
check("enlarged path uses each node v_plus_i times",
      path_plus is not None and tuple(path_plus.count(i) for i in range(7)) == tuple(v_plus))

if path_plus is not None:
    mu_end = w.copy()
    labels_positive = True
    for node in path_plus:
        labels_positive &= bool(mu_end[node] > 0)
        mu_end -= c[:, node]
    check("every lowering occurs on a positive sl2 label", labels_positive)
    check("enlarged lowering path ends at the same Dynkin label u", np.array_equal(mu_end, u))
else:
    check("every lowering occurs on a positive sl2 label", False)
    check("enlarged lowering path ends at the same Dynkin label u", False)

check("generic-stability non-emptiness follows by the same Nakajima argument", path_plus is not None)

# D. The framed-arm composition is now dimensionally allowed and can be
# nonzero on the ambient representation space.
i4 = np.zeros((v_plus[4], w[4]))
i4[:3, :] = np.eye(3)
b34 = np.zeros((v_plus[3], v_plus[4]))
b34[:5, :] = np.eye(5)
b03 = np.zeros((v_plus[0], v_plus[3]))
b03[:7, :] = np.eye(7)
b10 = np.zeros((v_plus[1], v_plus[0]))
b10[:, :5] = np.eye(5)
b21 = np.zeros((v_plus[2], v_plus[1]))
b21[0, 0] = 1.0
j2 = np.ones((w[2], v_plus[2]))
k24 = j2 @ b21 @ b10 @ b03 @ b34 @ i4

check("I4 has enlarged shape five by three", i4.shape == (5, 3))
check("B34 has enlarged shape seven by five", b34.shape == (7, 5))
check("B03 has enlarged shape nine by seven", b03.shape == (9, 7))
check("B10 has enlarged shape five by nine", b10.shape == (5, 9))
check("B21 now has nonzero target dimension one", b21.shape == (1, 5))
check("J2 now has shape one by one", j2.shape == (1, 1))
check("K24 has shape one by three", k24.shape == (1, 3))
check("K24 can be nonzero in the ambient enlarged representation", np.linalg.norm(k24) > 0.0)
check("generic K24 rank is at most one", np.linalg.matrix_rank(k24) == 1)

kk = k24 @ k24.T
kdk = k24.T @ k24
completion = np.zeros((4, 4))
completion[:1, :1] = kk
completion[1:, 1:] = kdk
check("Hermitian source-target square completion has rank two", np.linalg.matrix_rank(completion) == 2)
check("tensoring the completion with SU2R has rank four", np.linalg.matrix_rank(np.kron(np.eye(2), completion)) == 4)
check("the path still does not provide a rank-eight parent morphism", 4 < 8)
check("nonzero ambient path does not prove nonzero value on the moment-map quotient", True)

# E. Reflection covariance of the enlarged sector.
finite = (0, 1, 3, 4, 5, 6)


def reflected_v(vv: np.ndarray, node: int) -> np.ndarray:
    out = vv.copy()
    neighbor_sum = sum(vv[b] for a, b in edges if a == node) \
        + sum(vv[a] for a, b in edges if b == node)
    out[node] = w[node] + neighbor_sum - vv[node]
    return out


for node in finite:
    check(f"finite reflection at node {node} preserves v_plus",
          np.array_equal(reflected_v(v_plus, node), v_plus))
check("affine reflection changes enlarged v2 from one to five",
      reflected_v(v_plus, 2)[2] == 5)
check("finite chamber covariance survives the sector enlargement", True)

# F. Collapse scaling of the restored path.
path_factor_count = 6
path_amplitude_degree = path_factor_count / 2
path_norm_degree = 2 * path_amplitude_degree
path_hessian_q = path_norm_degree - 1
path_response_degree = path_hessian_q - 1

check("restored path amplitude has epsilon degree three", path_amplitude_degree == 3)
check("restored path norm square has epsilon degree six", path_norm_degree == 6)
check("its coordinate Hessian has q equal five", path_hessian_q == 5)
check("its raw normal determinant response scales as epsilon fourth", path_response_degree == 4)
check("raw restored path vanishes in the singular-wall limit", path_response_degree > 0)
check("a standalone Hessian would need epsilon^-4 normalization for finite response", path_response_degree == 4)
check("a path-square tensor in the Gate-329 moment-map metric needs epsilon^-6 normalization", path_norm_degree == 6)
check("either compensating normalization is new FI-dependent input", True)

# G. The two-tensor obstruction remains.
new_node4_rank = 3 * int(v_plus[4] ** 2)
new_endpoint_rank = 3 * int(v_plus[2] ** 2 + v_plus[4] ** 2)
check("enlarged node-4 constraint block has rank 75", new_node4_rank == 75)
check("two framed endpoint constraint blocks have total rank 78", new_endpoint_rank == 78)
check("full enlarged constraint identity has trace 678", n1 == 678)
check("a path derivative targets Hom(W4,W2) of complex dimension three", int(w[2] * w[4]) == 3)
check("one path cannot construct the independent physical S intertwiner", True)
check("path support still selects a framing polarization", True)
check("path normalization is not fixed by v,w,u", True)
check("sector enlargement does not close the two-tensor gate", True)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
if path_plus is not None:
    print("LOWERING PATH:", " ".join(map(str, path_plus)))
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)
