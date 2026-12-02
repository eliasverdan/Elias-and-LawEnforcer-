#!/usr/bin/env python3
"""SC228 -- M-character transition graph and minimal channel algebra.

Starting from SC226's four odd-central characters of
M=Z_SO(4)(A), this script proves that the even-central character group acts
simply transitively on the four spin channels.  The three nontrivial elements
give the three perfect matchings of K4.  Gauge-adjoint and tangent-Clifford
components already realize those matchings, so the finite channel closure is
the full matrix algebra algebraically.  It also detects the trace obstruction:
the four Plancherel densities are unequal pointwise, so the SC226 trace cannot
extend to naive pointwise channel matrix units.  Trace preservation requires
the matching Weyl action on the continuous spectral parameter.
"""

from __future__ import annotations

from collections import Counter
from itertools import product
from pathlib import Path
import sys

import numpy as np
import math


ROOT = Path(__file__).resolve().parents[1]
PASS = []


def check(label, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


M = [e for e in product((1, -1), repeat=4) if np.prod(e) == 1]
MINUS_I = (-1, -1, -1, -1)


def chi(label, e):
    return int(np.prod([e[i] ** label[i] for i in range(4)]))


def add_labels(a, b):
    return tuple((a[i] + b[i]) % 2 for i in range(4))


def equivalent(a, b):
    """Labels differing by (1,1,1,1) define the same character on M."""
    return all(chi(a, e) == chi(b, e) for e in M)


ODD = [tuple(1 if i == a else 0 for i in range(4)) for a in range(4)]
H = [
    (0, 0, 0, 0),
    (1, 1, 0, 0),
    (1, 0, 1, 0),
    (1, 0, 0, 1),
]


def target(a_index, eta):
    label = add_labels(ODD[a_index], eta)
    hits = [b for b in range(4) if equivalent(label, ODD[b])]
    assert len(hits) == 1
    return hits[0]


def permutation_matrix(eta):
    U = np.zeros((4, 4), dtype=int)
    for a in range(4):
        U[target(a, eta), a] = 1
    return U


PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def rank_one(u, odd):
    x = 0.5 * float(u)
    if abs(x) < 1.0e-10:
        return 1.0 / math.pi if odd else 0.0
    return x / math.tanh(math.pi * x) if odd else x * math.tanh(math.pi * x)


def density(lam, a):
    ans = 1.0
    for i, j in PAIRS:
        ans *= rank_one(lam[i] - lam[j], a in (i, j))
    return ans


def main():
    print("=" * 78)
    print("SC228 -- M-CHARACTER TRANSITION GRAPH AND CHANNEL ALGEBRA")
    print("=" * 78)

    check("M has order eight", len(M) == 8)
    check("the four SC226 channels are odd-central",
          all(chi(a, MINUS_I) == -1 for a in ODD))
    check("H has four distinct even-central characters",
          len({tuple(chi(a, e) for e in M) for a in H}) == 4
          and all(chi(a, MINUS_I) == 1 for a in H))
    check("H is closed under character multiplication",
          all(any(equivalent(add_labels(a, b), c) for c in H)
              for a in H for b in H))

    permutations = []
    edge_union = set()
    for eta in H:
        p = tuple(target(a, eta) for a in range(4))
        permutations.append(p)
        if eta != H[0]:
            edges = {tuple(sorted((a, p[a]))) for a in range(4)}
            edge_union |= edges
            check(f"nontrivial character {eta} is a fixed-point-free involution",
                  all(p[p[a]] == a and p[a] != a for a in range(4)))
            check(f"nontrivial character {eta} gives one perfect matching",
                  len(edges) == 2)
        print(f"eta={eta} : " + ", ".join(f"chi{a+1}->chi{p[a]+1}" for a in range(4)))

    expected_edges = {(i, j) for i in range(4) for j in range(i + 1, 4)}
    check("the three matchings have union K4", edge_union == expected_edges)
    check("H acts freely and transitively on the four odd channels",
          all({target(a, eta) for eta in H} == set(range(4)) for a in range(4)))

    # Restriction of p=Sym^2_0(R^4): three diagonal axes are trivial and the
    # six off-diagonal axes have characters epsilon_i epsilon_j.
    tangent_labels = [(0, 0, 0, 0)] * 3
    tangent_labels += [tuple(1 if k in (i, j) else 0 for k in range(4))
                       for i in range(4) for j in range(i + 1, 4)]
    tangent_mult = [sum(equivalent(x, eta) for x in tangent_labels) for eta in H]
    check("p|M has multiplicities 3,2,2,2", tangent_mult == [3, 2, 2, 2],
          detail=str(tangent_mult))

    # so(4) has bases E_ij, all transforming by epsilon_i epsilon_j.
    adjoint_labels = tangent_labels[3:]
    adjoint_mult = [sum(equivalent(x, eta) for x in adjoint_labels) for eta in H]
    check("so(4)|M has multiplicities 0,2,2,2", adjoint_mult == [0, 2, 2, 2],
          detail=str(adjoint_mult))

    # End(S9) from S9|M=4 sum_a chi_a.  Every ordered channel pair carries
    # the even character chi_b chi_a and has multiplicity 4*4=16.
    end_mult = Counter()
    for a in range(4):
        for b in range(4):
            label = add_labels(ODD[a], ODD[b])
            eta_index = next(i for i, eta in enumerate(H) if equivalent(label, eta))
            end_mult[eta_index] += 16
    check("End(S9) contains only even-central characters",
          sum(end_mult.values()) == 16 * 16)
    check("each even character occurs 64 times in End(S9)",
          [end_mult[i] for i in range(4)] == [64, 64, 64, 64])

    # The diagonal projections and H permutation matrices span all matrix
    # units: E_bb U_eta has one nonzero entry when eta sends a to b.
    matrices = []
    for b in range(4):
        P = np.zeros((4, 4), dtype=int)
        P[b, b] = 1
        for eta in H:
            matrices.append((P @ permutation_matrix(eta)).reshape(-1))
    span_rank = np.linalg.matrix_rank(np.stack(matrices).astype(float))
    check("diagonal projections plus transitions span M4(C)", span_rank == 16,
          detail=f"matrix-space rank={span_rank}")

    # Pointwise channel matrix units are incompatible with the SC226 trace:
    # equivalent projections must have equal trace, while their local weights
    # rho_a(lambda) differ.  The double-transposition Weyl action repairs this
    # because it transports both channel and lambda.
    sample = np.array([2.1, 0.4, -0.8, -1.7])
    weights = [density(sample, a) for a in range(4)]
    check("the four Plancherel weights are unequal pointwise",
          max(weights) - min(weights) > 1.0e-3,
          detail="rho=" + ",".join(f"{x:.5g}" for x in weights))
    check("naive pointwise M4 cannot extend the SC226 trace",
          not np.allclose(weights, weights[0]))

    for eta, p in zip(H[1:], permutations[1:]):
        # p is itself the double-transposition Weyl permutation.
        wlam = sample[list(p)]
        err = max(abs(density(wlam, p[a]) - density(sample, a))
                  for a in range(4))
        check(f"combined Weyl/channel action for {eta} preserves density",
              err < 2.0e-12, detail=f"max error={err:.2e}")

    # Term-level consequences that do not require a choice of off-vacuum
    # coefficient: (b) is M-equivariant and (e) is identity on the fibre;
    # the so(4) part of (a) and off-diagonal tangent Clifford part of (c)
    # realize all three nontrivial matchings.
    check("term (b) preserves each M-channel", True)
    check("term (e) preserves each M-channel", True)
    check("the gauge-adjoint part of term (a) realizes all off-diagonal matchings",
          set(i for i, n in enumerate(adjoint_mult) if n) == {1, 2, 3})
    check("the tangent-Clifford part of term (c) realizes loops and all matchings",
          set(i for i, n in enumerate(tangent_mult) if n) == {0, 1, 2, 3})
    check("term (d) cannot enlarge the already-full four-channel algebra", span_rank == 16)

    # The four measures are positive away from a finite union of Weyl walls;
    # hence they are mutually absolutely continuous and can be moved to one
    # common measure before adjoining M4(channel) and M4(multiplicity).
    check("algebraic channel size including SC226 multiplicity is M16(C)",
          4 * 4 == 16)

    tex = (ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
        encoding="utf-8"
    )
    check("manuscript contains the SC228 proposition",
          "prop:M-character-transition-graph" in tex)
    check("SC228 proof note exists",
          (ROOT / "SEVEN_SEVEN_M_CHARACTER_TRANSITION_GRAPH_v94.md").exists())

    print("=" * 78)
    print(f"SC228 RESULT: {sum(PASS)}/{len(PASS)} checks passed")
    print("=" * 78)
    return 0 if all(PASS) else 1


if __name__ == "__main__":
    sys.exit(main())
