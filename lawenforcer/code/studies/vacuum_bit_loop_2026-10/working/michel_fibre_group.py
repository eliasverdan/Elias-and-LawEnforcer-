"""Isotropy of 126-type orbits under the fibre group SO(6,4) and under its compact part PS (vacuum-bit loop, iter. 2).

Claim to check (I2-03). Under PS (the compact part, so(6)+so(4), dim 21), the record's Michel comparison on the linear
arena gives the colour-breaking real sextet the larger stabiliser: 16 against 12 for D5 (RS rem:principles; X119).
Under the whole fibre group SO(6,4) (dim 45), the D5 element, the (5,0)-form of a compatible complex structure of
type (3,2), should have stabiliser su(3,2) (dim 24), and the real-sextet element should have so(5)+so(1,4) (dim 20).
That would reverse the comparison.

Method (exact rank over the rationals, Gaussian integers handled by splitting real and imaginary parts): so(6,4)
generators X_ab = E_ab eta_bb - E_ba eta_aa with eta = diag(1^6, -1^4); X acts on 5-forms as a derivation; the
stabiliser of a 5-form w is the real kernel of X -> X.w.
"""
import itertools
import sympy as sp

N = 10
eta = [1] * 6 + [-1] * 4
I = sp.I
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))


def generators(compact_only=False):
    gens = []
    for a in range(N):
        for b in range(a + 1, N):
            compact = (a < 6) == (b < 6)
            if compact_only and not compact:
                continue
            X = sp.zeros(N, N)
            X[a, b] = eta[b]
            X[b, a] = -eta[a]
            gens.append(X)
    return gens


def wedge_basis_vector(indices):
    """Sort indices and return (sign, tuple) or (0, None) if repeated."""
    idx = list(indices)
    if len(set(idx)) < len(idx):
        return 0, None
    sign = 1
    arr = idx[:]
    for i in range(len(arr)):
        for j in range(len(arr) - 1 - i):
            if arr[j] > arr[j + 1]:
                arr[j], arr[j + 1] = arr[j + 1], arr[j]
                sign = -sign
    return sign, tuple(arr)


def act(X, form):
    """X acts on e_i as sum_j X[j, i] e_j; derivation on decomposable wedges."""
    out = {}
    for idx, coeff in form.items():
        for pos, i in enumerate(idx):
            for j in range(N):
                if X[j, i] == 0:
                    continue
                new = list(idx)
                new[pos] = j
                s, key = wedge_basis_vector(new)
                if s == 0:
                    continue
                out[key] = out.get(key, 0) + s * X[j, i] * coeff
    return {k: sp.nsimplify(v) for k, v in out.items() if sp.simplify(v) != 0}


def wedge_of_vectors(vectors):
    """vectors: list of 5 dicts {index: coeff}; return the 5-form as a dict."""
    form = {}
    for choice in itertools.product(*[list(v.items()) for v in vectors]):
        idx = [c[0] for c in choice]
        coeff = sp.prod([c[1] for c in choice])
        s, key = wedge_basis_vector(idx)
        if s == 0:
            continue
        form[key] = form.get(key, 0) + s * coeff
    return {k: sp.nsimplify(v) for k, v in form.items() if sp.simplify(v) != 0}


def stabiliser_dim(form, compact_only=False):
    gens = generators(compact_only)
    keys = sorted({k for X in gens for k in act(X, form)})
    rows = []
    for k in keys:
        re_row, im_row = [], []
        for X in gens:
            v = act(X, form).get(k, 0)
            re_row.append(sp.re(v))
            im_row.append(sp.im(v))
        rows.append(re_row)
        rows.append(im_row)
    M = sp.Matrix(rows) if rows else sp.zeros(1, len(gens))
    return len(gens) - M.rank()


# basis: e0..e5 = V+ (positive), e6..e9 = V- (negative)
# D5: (5,0)-form of a type-(3,2) complex structure: z_k = e_{2k} + i e_{2k+1} on V+, w_l = e_{6+2l} + i e_{7+2l} on V-
dz = [{0: 1, 1: I}, {2: 1, 3: I}, {4: 1, 5: I}]
dw = [{6: 1, 7: I}, {8: 1, 9: I}]
omega_D5 = wedge_of_vectors(dz + dw)
# real sextet along v = e0: the 5-plane of V+ orthogonal to v, and v wedge vol(V-)
plane = {(1, 2, 3, 4, 5): 1}
v_volm = {(0, 6, 7, 8, 9): 1}
results = {}
for label, form in [("D5 (5,0)-form", omega_D5),
                    ("sextet: 5-plane of V+", plane),
                    ("sextet: 5-plane + i v^vol(V-)", {**plane, **{k: I * c for k, c in v_volm.items()}}),
                    ("sextet: 5-plane - i v^vol(V-)", {**plane, **{k: -I * c for k, c in v_volm.items()}})]:
    full = stabiliser_dim(form)
    ps = stabiliser_dim(form, compact_only=True)
    results[label] = (full, ps)
    print(f"{label:35s}  stabiliser in so(6,4): {full:2d}   in so(6)+so(4): {ps:2d}")

check("M1 D5: PS stabiliser 12 (the Standard Model), SO(6,4) stabiliser 24 (su(3,2))",
      results["D5 (5,0)-form"] == (24, 12))
check("M2 real sextet: PS stabiliser 16 (record: 16 against 12)",
      all(results[k][1] == 16 for k in results if k.startswith("sextet")))
check("M3 real sextet: SO(6,4) stabiliser 20 (so(5)+so(1,4))",
      all(results[k][0] == 20 for k in results if k.startswith("sextet")))
check("M4 the comparison reverses: D5 smaller under PS, larger under SO(6,4)",
      results["D5 (5,0)-form"][1] < results["sextet: 5-plane + i v^vol(V-)"][1]
      and results["D5 (5,0)-form"][0] > results["sextet: 5-plane + i v^vol(V-)"][0])

# Run 2 adds the decuplet competitor H = c c^T (x) S with S invertible (hypercharge broken; RS thm:commutant):
# the colour part is the (3,0)-form dz1^dz2^dz3, the weak part the real, non-null self-dual 2-form e6^e7 + e8^e9
# of V- (the D5 weak part is the null (2,0)-form dw1^dw2). [I] the dictionary is the standard one between rank-one
# colour spinors and (3,0)-forms, and between SU(2)_R triplets and self-dual 2-forms on V-.
kahler_m = [({6: 1}, {7: 1}), ({8: 1}, {9: 1})]
omega_Sinv = {}
for (a, b) in kahler_m:
    part = wedge_of_vectors(dz + [a, b])
    for k, c in part.items():
        omega_Sinv[k] = omega_Sinv.get(k, 0) + c
omega_Sinv = {k: v for k, v in omega_Sinv.items() if v != 0}
full, ps = stabiliser_dim(omega_Sinv), stabiliser_dim(omega_Sinv, compact_only=True)
results["decuplet, S invertible"] = (full, ps)
print(f"{'decuplet, S invertible':35s}  stabiliser in so(6,4): {full:2d}   in so(6)+so(4): {ps:2d}")
check("M5 the S-invertible decuplet competitor has PS stabiliser 12 (SU(3) x SU(2)_L x U(1)_T3R), as D5 does",
      ps == 12)
check("M6 under SO(6,4) D5 has the strictly largest stabiliser of the orbits compared",
      all(results["D5 (5,0)-form"][0] > r[0] for k, r in results.items() if k != "D5 (5,0)-form"),
      str({k: r[0] for k, r in results.items()}))
print(f"\n{sum(checks)}/{len(checks)} checks passed")
