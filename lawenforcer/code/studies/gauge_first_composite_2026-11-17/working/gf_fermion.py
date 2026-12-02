"""Gauge-first composite, the fermion question (18 Nov 2026, exploratory, NOT registered).
Can fermions be spinors of the two-form multiplet's own quadratic space?
 F1  the metric-free wedge form  Q(B) = delta_ij eps^{abcd} B^i_{ab} B^j_{cd}  on Lambda^2 (x) su(2): signature.
 F2  Q restricted to the variations of Sigma^i induced by a metric variation h (symmetric tetrad gauge):
     Q(h) = a tr(h^2) + b (tr h)^2 ; which member lambda = b/a of the DeWitt family?  Euclidean and Lorentzian.
 F3  cross term between metric variations and the internal rotations of Sigma (is the symmetric gauge orthogonal?).
 F4  branching of the spinor of so(13) under so(10) + so(3), and of a half-spinor of so(14) under so(10)+so(3)+so(3).
 F5  signature of the free-limit field space for the so(13) model: one graviton, 45 vectors, c scalars.
Run: py -3.11 gf_fermion.py > gf_fermion_output.txt
"""
import itertools
import numpy as np
rng = np.random.default_rng(20261124)

def perm_sign(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s

eps4 = np.zeros((4, 4, 4, 4)); eps3 = np.zeros((3, 3, 3))
for p in itertools.permutations(range(4)):
    eps4[p] = perm_sign(p)
for p in itertools.permutations(range(3)):
    eps3[p] = perm_sign(p)

def sigma(lorentzian):
    """self-dual two-forms Sigma^i_{mu nu} (lower indices), index 0 = time / fourth direction"""
    S = np.zeros((3, 4, 4), dtype=complex)
    f = 1j if lorentzian else 1.0
    for i in range(3):
        S[i, 0, i + 1] = f; S[i, i + 1, 0] = -f
        for j in range(3):
            for k in range(3):
                S[i, j + 1, k + 1] += eps3[i, j, k]
    return S

def Q(B1, B2):
    return np.einsum('abcd,iab,icd->', eps4, B1, B2)

# ---------------------------------------------------------------- F1
basis = []
for i in range(3):
    for m in range(4):
        for n in range(m + 1, 4):
            B = np.zeros((3, 4, 4)); B[i, m, n] = 1; B[i, n, m] = -1
            basis.append(B)
G = np.array([[Q(x, y) for y in basis] for x in basis]).real
ev = np.linalg.eigvalsh(G)
print("F1  wedge form on Lambda^2 (x) su(2), 18 components: signature (%d, %d), zero %d"
      % ((ev > 1e-9).sum(), (ev < -1e-9).sum(), (abs(ev) <= 1e-9).sum()))
print("    [hand: the wedge pairing on Lambda^2 R^4 is (3,3) for any metric or none; with a definite form on an")
print("     n-dimensional algebra the two-form multiplet is (3n, 3n); with a Killing form (r,s) still (3n, 3n).]")
print("    complex half-spin module needs p, q even and exactly one = 2 mod 4: impossible for p = q.")

# ---------------------------------------------------------------- F2, F3
for lor in (False, True):
    S = sigma(lor)
    eta = np.diag([-1.0, 1, 1, 1]) if lor else np.eye(4)
    def dS(h):
        # delta e^a = (1/2) h^a_b e^b ;  delta Sigma_{mu nu} = (1/2)(h_mu^c Sigma_{c nu} + h_nu^c Sigma_{mu c})
        hm = h @ eta          # h_mu^c  (h given with lower indices)
        return 0.5 * (np.einsum('mc,icn->imn', hm, S) + np.einsum('nc,imc->imn', hm, S))
    rows, vals = [], []
    for _ in range(40):
        h = rng.normal(size=(4, 4)); h = h + h.T
        hm = h @ eta
        rows.append([np.trace(hm @ hm), np.trace(hm) ** 2])
        d = dS(h)
        vals.append(Q(d, d))
    rows = np.array(rows); vals = np.array(vals)
    coef, *_ = np.linalg.lstsq(rows.astype(complex), vals, rcond=None)
    res = np.linalg.norm(rows @ coef - vals) / np.linalg.norm(vals)
    lam = coef[1] / coef[0]
    print("\nF2  %s: Q(h) = a tr(h^2) + b (tr h)^2 with a = %s, b = %s, residual %.1e"
          % ("Lorentzian" if lor else "Euclidean", np.round(coef[0], 6), np.round(coef[1], 6), res))
    print("    lambda = b/a = %s   (S8's fibre identity (P) needs -1/2)" % np.round(lam, 6))
    # F3
    worst = 0.0
    for _ in range(20):
        h = rng.normal(size=(4, 4)); h = h + h.T
        th = rng.normal(size=3)
        rot = np.einsum('ijk,j,kmn->imn', eps3, th, S)
        worst = max(worst, abs(Q(dS(h), rot)))
    print("F3  largest |Q(metric variation, internal rotation)| over 20 trials: %.1e" % worst)
    # the gauge-null property at this lambda
    k = np.array([1.0, 1.0, 0, 0]) if lor else None
    if lor:
        worst = 0.0
        for _ in range(10):
            xi = rng.normal(size=4)
            h = np.outer(k, xi) + np.outer(xi, k)
            hm = h @ eta
            for lam_, name in ((-1.0, "-1"), (-0.5, "-1/2")):
                val = np.trace(hm @ hm) + lam_ * np.trace(hm) ** 2
                if name == "-1":
                    worst = max(worst, abs(val))
        print("    null k, pure-gauge symbol k.xi: largest |G_lambda(k.xi, k.xi)| at lambda = -1 over 10 trials: %.2f (nonzero: (P) fails)" % worst)

# ---------------------------------------------------------------- F4
print("\nF4  spinor of so(13), weights (+-1/2)^6, under so(10) [first five] + so(3) [last]:")
cnt = {}
for w in itertools.product((1, -1), repeat=6):
    chir = "16" if sum(1 for x in w[:5] if x < 0) % 2 == 0 else "16bar"
    cnt[(chir, w[5])] = cnt.get((chir, w[5]), 0) + 1
for key in sorted(cnt):
    print("    so(10) %-5s  so(3) weight %+d/2 : %d" % (key[0], key[1], cnt[key]))
print("    = (2,16) + (2,16bar): both with the same doublet of the one gravitational sl(2): a family and a mirror family.")
print("    half-spinor of so(14), weights (+-1/2)^7 with an even number of minus signs, under so(10)+so(3)_a+so(3)_b")
print("    [so(4) = last two coordinates; so(3)_a weight (w6+w7)/2, so(3)_b weight (w6-w7)/2]:")
cnt = {}
for w in itertools.product((1, -1), repeat=7):
    if sum(1 for x in w if x < 0) % 2:
        continue
    chir = "16" if sum(1 for x in w[:5] if x < 0) % 2 == 0 else "16bar"
    key = (chir, "a-doublet" if w[5] == w[6] else "b-doublet")
    cnt[key] = cnt.get(key, 0) + 1
for key in sorted(cnt):
    print("    so(10) %-5s  %s : %d" % (key[0], key[1], cnt[key]))
print("    = (16; 2,1) + (16bar; 1,2): chiral only if BOTH sl(2) factors are spacetime (the two halves of Lorentz).")

# ---------------------------------------------------------------- F5
print("\nF5  free limit of the so(13) model: one graviton, 45 vectors, c scalars: signature (6+135+c, 4+45) = (141+c, 49)")
print("    q = 49 is odd for every c: no complex half-spin module (closure check, gauge-sector note section 5).")
for name, b in (("Pati-Salam, 21 vectors", 21), ("so(10), 45 vectors", 45), ("su(5), 24 vectors", 24), ("su(3)+su(2)+u(1), 12", 12)):
    q = 4 + b
    ok = [c for c in range(0, 16) if q % 2 == 0 and (6 + 3 * b + c) % 2 == 0 and ((6 + 3 * b + c) % 4 == 2) != (q % 4 == 2)]
    print("    %-26s q = %2d, scalar numbers c < 16 giving a complex module: %s" % (name, q, ok if ok else "none"))
