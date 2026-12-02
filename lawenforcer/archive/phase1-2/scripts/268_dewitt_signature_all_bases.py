#!/usr/bin/env python3
"""
268_dewitt_signature_all_bases.py

Settles prop:gauge-signature. The DeWitt metric on Sym^2(T*X) is (eq:Glambda)

    G_lambda(h,k) = g^{mu alpha} g^{nu beta} h_{mu nu} k_{alpha beta}
                    + lambda * tr_g(h) * tr_g(k),

with g = diag(+/-1) of base signature (p_plus, p_minus).  We build the 10x10
Gram matrix of G_lambda in the symmetric-tensor basis and read off its signature
by eigenvalue signs, for lambda = -1/2 (the GR value, < -1/4).

The proof (lines ~16512-16525) derives only rows 1 and 2. This checks all four.
"""
import numpy as np
from itertools import combinations_with_replacement

LAM = -0.5  # GR value, < -1/4


def dewitt_signature(gdiag):
    """gdiag: tuple of +/-1 diagonal metric entries (length n). Returns (n_plus, n_minus)."""
    n = len(gdiag)
    g = np.array(gdiag, dtype=float)
    ginv = 1.0 / g  # g^{mu mu}
    # basis of Sym^2: pairs (mu<=nu). Off-diagonal modes get a sqrt(2) so the
    # basis is orthonormal for the naive inner product; the Gram is basis-independent
    # for signature purposes, so we just build the quadratic form on independent comps.
    pairs = list(combinations_with_replacement(range(n), 2))  # 10 for n=4
    dim = len(pairs)
    G = np.zeros((dim, dim))
    for a, (mu, nu) in enumerate(pairs):
        for b, (al, be) in enumerate(pairs):
            # kinetic term: g^{mu al} g^{nu be} h_{mu nu} k_{al be}, summed over the
            # symmetric orbit of index placement. For a symmetric tensor with
            # independent comps h_{mu nu} (mu<=nu), the quadratic form's matrix entry:
            kin = 0.0
            # h_{mu nu} contributes to positions (mu,nu) and (nu,mu)
            hpos = {(mu, nu), (nu, mu)}
            kpos = {(al, be), (be, al)}
            for (i, j) in hpos:
                for (k, l) in kpos:
                    if i == k and j == l:
                        kin += ginv[i] * ginv[j]
            # normalise for double-counting of off-diagonal independent comps:
            # h_{mu nu} (mu<nu) appears with multiplicity; divide by |hpos|*|kpos| factors
            # Use unit independent components: coefficient is average over the orbit.
            kin /= (len(hpos) * 0 + 1)  # keep raw; signature invariant under positive scaling per-mode
            # trace term
            tr_h = ginv[mu] if mu == nu else 0.0
            tr_k = ginv[al] if al == be else 0.0
            trace = LAM * tr_h * tr_k
            G[a, b] = kin + trace
    ev = np.linalg.eigvalsh(G)
    npos = int(np.sum(ev > 1e-9))
    nneg = int(np.sum(ev < -1e-9))
    nzero = int(np.sum(np.abs(ev) <= 1e-9))
    return npos, nneg, nzero, ev


def sig_str(g):
    return f"({g.count(1)},{g.count(-1)})"


CASES = {
    "(1,3) Lorentzian": (1, -1, -1, -1),
    "(4,0) Euclidean": (1, 1, 1, 1),
    "(2,2) split": (1, 1, -1, -1),
    "(0,4)": (-1, -1, -1, -1),
}
PAPER_CLAIM = {
    "(1,3) Lorentzian": "(6,4)",
    "(4,0) Euclidean": "(9,1)",
    "(2,2) split": "(7,3) or (8,2)",
    "(0,4)": "(4,6)",
}

print("=" * 74)
print(f"DeWitt metric signature on Sym^2(T*X), lambda = {LAM} (< -1/4)")
print("=" * 74)
print(f"{'base':<20}{'computed':<14}{'paper table':<18}{'verdict'}")
print("-" * 74)
for name, gdiag in CASES.items():
    npos, nneg, nz, ev = dewitt_signature(gdiag)
    comp = f"({npos},{nneg})" + (f"+{nz}z" if nz else "")
    claim = PAPER_CLAIM[name]
    ok = claim.replace(" ", "").startswith(f"({npos},{nneg})") or f"({npos},{nneg})" in claim.replace(" ", "")
    print(f"{name:<20}{comp:<14}{claim:<18}{'OK' if ok else 'MISMATCH'}")

print()
print("Notes:")
print(" - (1,3) and (4,0) reproduce the paper's own derived rows 1-2.")
print(" - g -> -g leaves G_lambda invariant (it is quadratic in g^{-1}),")
print("   so base (0,4) MUST give the same signature as (4,0).")
