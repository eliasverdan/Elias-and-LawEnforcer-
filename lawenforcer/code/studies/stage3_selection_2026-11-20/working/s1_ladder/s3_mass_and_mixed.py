# s3_mass_and_mixed.py - Test SEL, S3 support. Written 20 Nov 2026 after s1_L0_L3.py and s2_L2.py had run
# (their outputs were seen; this script tests two things they raised).
# PART A (mixed z-classes at L2). s2 found, for total dimension <= 304, "chiral under K <=> all summands in one
#   z-class". From the K-content printed there I expect this to FAIL above 304:
#   EXPECTED A1: 16 (00001) + 672 (00003) [different z-classes] is chiral under K (dimension 688); more such pairs exist.
# PART B (the criterion "every fermion gets a mass from scalars in at most N K-types"), on the 108 L0 sets of total
#   dimension <= 48 (all built from (4,m,n) and (4b,m,n)). CHOICES: colour-singlet scalars (1,t1,t2) only (colour
#   unbroken), so only Dirac-type terms 4 x 4b; generic vev and generic Yukawa matrices; N = 1; t1, t2 <= 12.
#   EXPECTED B1: the 16 has full rank with (1,2,2) and with no other single type.
#   EXPECTED B2: (4,4,1) + (4b,1,4) has full rank with (1,4,4): N = 1 does not select the 16.
#   EXPECTED B3: at least one non-family set has full rank with the bidoublet (1,2,2) itself
#                (candidate: (4,2,3) + (4b,3,2) at dimension 48).
# Numerical ranks (numpy SVD, tolerance 1e-9 relative, two random seeds must agree). Output: out_mass_mixed.txt
import itertools, numpy as np
from collections import Counter
from sel_lib import *
from s1_L0_L3 import enumerate_sets, irreps, is_family, show

out = open(__file__.replace('s3_mass_and_mixed.py', 'out_mass_mixed.txt'), 'w')
def P(*a):
    print(*a, file=out); out.flush()

# ---------------- PART A
P("== PART A: sums of two c = -1 irreducibles of so(10) (each of dimension <= 1500), chirality under K ==")
irr = sorted((D5.dim(l), l) for l in itertools.product(range(4), repeat=5) if (l[3] + l[4]) % 2 == 1 and D5.dim(l) <= 1500)
cont = {l: branch_d5_ps(l) for d, l in irr}
def tag(l):
    return frozenset((su4_quadrality(r[0]), r[1] % 2) for r in cont[l])
mixed_chiral, mixed_non, same_non = [], [], []
for (d1, l1), (d2, l2) in itertools.combinations_with_replacement(irr, 2):
    tot = set(cont[l1]) | set(cont[l2])
    ch = all(ps_conj(r) not in tot for r in tot)
    if tag(l1) != tag(l2):
        (mixed_chiral if ch else mixed_non).append((d1 + d2, d1, l1, d2, l2))
    elif not ch:
        same_non.append((d1, l1, d2, l2))
P("same z-class and NOT chiral (should be none):", same_non)
P("mixed z-class, not chiral:", len(mixed_non), "; mixed z-class and chiral:", len(mixed_chiral))
for x in sorted(mixed_chiral)[:12]:
    P("    chiral, mixed classes: dim", x[0], ":", x[1], x[2], "+", x[3], x[4])

# ---------------- PART B
P("\n== PART B: one colour-singlet scalar K-type (1,t1,t2), generic vev, generic Yukawas; L0 sets of dim <= 48 ==")
def spin_mats(m):
    j = (m - 1)/2
    ms = [j - k for k in range(m)]
    Jz = np.diag(ms).astype(complex)
    Jp = np.zeros((m, m), complex)
    for k in range(1, m):
        mm = ms[k]
        Jp[k-1, k] = np.sqrt(j*(j+1) - mm*(mm+1))
    return Jz, Jp, Jp.conj().T
_inv = {}
def inv3(a, b, t):
    """invariant tensor in a (x) b (x) t of SU(2) (dimensions), or None"""
    key = (a, b, t)
    if key in _inv:
        return _inv[key]
    res = None
    if (a + b + t) % 2 == 1 and abs(a - b) < t < a + b:
        mats = [spin_mats(x) for x in (a, b, t)]
        I = [np.eye(x) for x in (a, b, t)]
        rows = []
        for c in range(3):
            T = (np.kron(np.kron(mats[0][c], I[1]), I[2]) + np.kron(np.kron(I[0], mats[1][c]), I[2])
                 + np.kron(np.kron(I[0], I[1]), mats[2][c]))
            rows.append(T)
        A = np.vstack(rows)
        u, s, vh = np.linalg.svd(A)
        null = vh[np.sum(s > 1e-9):]
        assert null.shape[0] == 1, (key, null.shape)
        res = null[0].reshape(a, b, t)
    _inv[key] = res
    return res

irrs, res = enumerate_sets(irreps(48, 12), 48)
types = [(t1, t2) for t1 in range(1, 13) for t2 in range(1, 13) if (t1 + t2) % 2 == 0]
def rank_for(s, T, seed):
    rng = np.random.default_rng(seed)
    t1, t2 = T
    phi = rng.normal(size=(t1, t2)) + 1j*rng.normal(size=(t1, t2))
    left, right = [], []
    for i, k in s:
        l, m, n = irrs[i]
        for c in range(k):
            (left if l == (1, 0, 0) else right).append((m, n))
    dl = sum(m*n for m, n in left); dr = sum(m*n for m, n in right)
    M = np.zeros((dl, dr), complex)
    r0 = 0
    for (m1, n1) in left:
        c0 = 0
        for (m2, n2) in right:
            IL, IR = inv3(m1, m2, t1), inv3(n1, n2, t2)
            if IL is not None and IR is not None:
                y = rng.normal() + 1j*rng.normal()
                blk = np.einsum('ija,klb,ab->ikjl', IL, IR, phi).reshape(m1*n1, m2*n2)
                M[r0:r0+m1*n1, c0:c0+m2*n2] = y*blk
            c0 += m2*n2
        r0 += m1*n1
    sv = np.linalg.svd(M, compute_uv=False)
    return int(np.sum(sv > 1e-9*max(sv.max(), 1e-300))), dl, dr

summary = Counter()
bidoublet_pass = []
for d in sorted(res):
    for s in res[d]:
        good = []
        for T in types:
            r1, dl, dr = rank_for(s, T, 1)
            r2, _, _ = rank_for(s, T, 2)
            assert r1 == r2, (show(irrs, s), T, r1, r2)
            assert dl == dr
            if r1 == dl:
                good.append(T)
        fam = is_family(irrs, s)
        summary[(d, fam, bool(good))] += 1
        if (2, 2) in good and not fam:
            bidoublet_pass.append((d, show(irrs, s)))
        if fam or d == 32:
            P(f"   dim {d} {'FAMILY ' if fam else ''}{show(irrs, s)}: full rank with (1,t1,t2) for (t1,t2) in {good}")
P("\nsummary (dimension, is a multiple of the 16, some single scalar type gives every fermion a mass): count")
for k in sorted(summary):
    P("   ", k, summary[k])
P("non-family sets with full rank from the bidoublet (1,2,2) alone:", len(bidoublet_pass))
for x in bidoublet_pass:
    P("    ", x)
out.close()
