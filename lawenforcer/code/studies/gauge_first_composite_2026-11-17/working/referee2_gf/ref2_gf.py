"""Second referee, Scoping GF (18 Nov 2026). Independent checks of F1-F5 as worded in NOTE.md.
Run: py -3.11 ref2_gf.py > ref2_gf_output.txt
"""
import itertools
import numpy as np

rng = np.random.default_rng(7)


def sign(p):
    p = list(p); s = 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s


E4 = np.zeros((4,) * 4)
for p in itertools.permutations(range(4)):
    E4[p] = sign(p)
E3 = np.zeros((3,) * 3)
for p in itertools.permutations(range(3)):
    E3[p] = sign(p)

# ---------------------------------------------------------------- A. F1 with several invariant forms
pairs = [(m, n) for m in range(4) for n in range(m + 1, 4)]
W = np.zeros((6, 6))
for a, (m, n) in enumerate(pairs):
    for b, (r, s) in enumerate(pairs):
        W[a, b] = 4 * E4[m, n, r, s]      # eps^{abcd} B_ab C_cd on antisymmetric B, C
ev = np.linalg.eigvalsh(W)
print("A. wedge pairing on Lambda^2 R^4: signature (%d,%d)" % ((ev > 0).sum(), (ev < 0).sum()))
for name, kap in (("su(2), kappa=(3,0)", np.eye(3)), ("kappa=(2,1)", np.diag([1., 1, -1])),
                  ("kappa=(21,0)", np.eye(21)), ("kappa=(30,15)", np.diag([1.] * 30 + [-1.] * 15)),
                  ("degenerate kappa=(2,0,1 zero)", np.diag([1., 1, 0]))):
    ev = np.linalg.eigvalsh(np.kron(kap, W))
    print("   %-30s n=%2d  signature (%d,%d), zero %d" % (name, len(kap), (ev > 1e-9).sum(), (ev < -1e-9).sum(),
                                                         (abs(ev) <= 1e-9).sum()))
print("   -> (3n,3n) for every NONDEGENERATE real kappa on real two-forms; a degenerate kappa gives a radical.")


# ---------------------------------------------------------------- B. F2, own implementation
def sigma(lor):
    S = np.zeros((3, 4, 4), dtype=complex)
    f = 1j if lor else 1.0
    for i in range(3):
        S[i, 0, i + 1] = f; S[i, i + 1, 0] = -f
        S[i, 1:, 1:] += E3[i]
    return S


def Q(B, C):
    return np.einsum('abcd,iab,icd->', E4, B, C)


for lor in (False, True):
    eta = np.diag([-1., 1, 1, 1]) if lor else np.eye(4)
    S = sigma(lor)

    def dS(h):
        hm = h @ eta
        return 0.5 * (np.einsum('mc,icn->imn', hm, S) + np.einsum('nc,imc->imn', hm, S))

    A, v, At = [], [], []
    for _ in range(60):
        h = rng.normal(size=(4, 4)); h = h + h.T
        hm = h @ eta
        A.append([np.trace(hm @ hm), np.trace(hm) ** 2])
        v.append(Q(dS(h), dS(h)))
        # densitised variable ht = h + (1/2) tr(h) g  (delta of sqrt|g| g_{mu nu})
        ht = h + 0.5 * np.trace(hm) * eta
        htm = ht @ eta
        At.append([np.trace(htm @ htm), np.trace(htm) ** 2])
    A = np.array(A, dtype=complex); At = np.array(At, dtype=complex); v = np.array(v)
    c, *_ = np.linalg.lstsq(A, v, rcond=None)
    ct, *_ = np.linalg.lstsq(At, v, rcond=None)
    print("\nB. %s: Q(h) = a tr h^2 + b (tr h)^2: a=%s b=%s lambda=%s resid %.1e" % (
        "Lorentzian" if lor else "Euclidean", np.round(c[0], 8), np.round(c[1], 8), np.round(c[1] / c[0], 8),
        np.linalg.norm(A @ c - v) / np.linalg.norm(v)))
    print("   densitised variable: lambda~ = %s  resid %.1e" % (np.round(ct[1] / ct[0], 8),
                                                              np.linalg.norm(At @ ct - v) / np.linalg.norm(v)))
    # F3
    w = 0
    for _ in range(20):
        h = rng.normal(size=(4, 4)); h = h + h.T
        th = rng.normal(size=3)
        w = max(w, abs(Q(dS(h), np.einsum('ijk,j,kmn->imn', E3, th, S))))
    print("   F3 max |Q(metric variation, internal rotation)| = %.1e" % w)
    # the two-form theory's own gauge symbol k ^ iota_xi Sigma
    w = 0
    for _ in range(20):
        k = rng.normal(size=4); xi = rng.normal(size=4)
        a = np.einsum('m,imn->in', xi, S)            # (iota_xi Sigma)^i_n
        B = np.einsum('m,in->imn', k, a) - np.einsum('n,im->imn', k, a)
        w = max(w, abs(Q(B, B)))
    print("   max |Q(k^iota_xi Sigma, same)| over 20 random k (not null): %.1e" % w)
    # signature of the real form G_lambda on Sym^2 at lambda=-1, -1/2 and of Q itself
    basis = []
    for m in range(4):
        for n in range(m, 4):
            h = np.zeros((4, 4)); h[m, n] = h[n, m] = 1; basis.append(h)
    for lam in (-1.0, -0.5):
        G = np.array([[np.trace(x @ eta @ y @ eta) + lam * np.trace(x @ eta) * np.trace(y @ eta) for y in basis]
                      for x in basis])
        e = np.linalg.eigvalsh(G)
        print("   G_lambda, lambda=%+.1f: signature (%d,%d)" % (lam, (e > 1e-9).sum(), (e < -1e-9).sum()))
    Gq = np.array([[Q(dS(x), dS(y)) for y in basis] for x in basis])
    print("   Q on Sym^2: max |Re| = %.2f, max |Im| = %.2f" % (abs(Gq.real).max(), abs(Gq.imag).max()))
    if not lor:
        e = np.linalg.eigvalsh(Gq.real)
        print("   Q itself (Euclidean): signature (%d,%d)  [= -2 G_{-1}: opposite overall sign]" % (
            (e > 1e-9).sum(), (e < -1e-9).sum()))
    else:
        print("   Q itself (Lorentzian) is purely imaginary on real h: no signature without dividing by -2i.")

# ---------------------------------------------------------------- C. F4 by weights with Casimir bookkeeping
print("\nC. so(13) spinor, 64 weights (+-1/2)^6:")
cnt = {}
for w in itertools.product((1, -1), repeat=6):
    ch = sum(1 for x in w[:5] if x < 0) % 2
    cnt[(ch, w[5])] = cnt.get((ch, w[5]), 0) + 1
print("   ", cnt, " -> (16;2)+(16bar;2)")
print("   so(14) half-spinor (even number of minus signs), so(4) on coordinates 6,7:")
cnt = {}
for w in itertools.product((1, -1), repeat=7):
    if sum(1 for x in w if x < 0) % 2:
        continue
    ch = sum(1 for x in w[:5] if x < 0) % 2
    a = (w[5] + w[6]) // 2; b = (w[5] - w[6]) // 2
    cnt[(ch, abs(a), abs(b))] = cnt.get((ch, abs(a), abs(b)), 0) + 1
print("   (chirality10, |2 j3_a|, |2 j3_b|): count ", cnt, " -> (16;2,1)+(16bar;1,2)")

# ---------------------------------------------------------------- D. F5 parity table and dimensions
print("\nD. free-limit signature (p,q) = (6+3b+c, 4+b); complex half-spin module iff p-q = 2 mod 4 (p,q even)")
for name, b in (("Pati-Salam", 21), ("so(10)", 45), ("su(5)", 24), ("SM", 12)):
    ok = []
    for c in range(0, 16):
        p, q = 6 + 3 * b + c, 4 + b
        if p % 2 == 0 and q % 2 == 0 and (p - q) % 4 == 2:
            ok.append((c, "2^%d" % ((p + q) // 2 - 1)))
    print("   %-10s b=%2d q=%2d : %s" % (name, b, 4 + b, ok if ok else "none"))
print("   NOTE: the half-spin dimension depends on c: 2^52 and 2^28 are the c = 0 values only.")
print("   so(13) model with the charged (2,0) multiplet, 10 x 5 components: an invariant real form on an irreducible")
print("   real-type (5,10) is definite, so q shifts by 0 or 50: q = 49 or 99, odd either way [hand, conditional on a")
print("   real slice on which that multiplet is a real irreducible representation].")

# ---------------------------------------------------------------- E. 1212.3452 eq. (72)
print("\nE. 1212.3452 eq. (72): m^2 = (2b-3a)(2b+a)/(6b) [as read by two page-to-text passes]")
for a, b in ((0.0, 1.0), (1.0, 1.5), (1.0, -0.5), (1.0, 1e-6)):
    print("   alpha=%g beta=%g : m^2 = %g" % (a, b, (2 * b - 3 * a) * (2 * b + a) / (6 * b)))
print("   m^2 = 0 at 2 beta = 3 alpha (C1 = 1) and at 2 beta = -alpha (C2 = 0). The formula does not exclude m = 0.")
