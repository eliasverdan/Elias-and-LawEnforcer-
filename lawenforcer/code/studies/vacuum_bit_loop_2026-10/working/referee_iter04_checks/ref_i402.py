"""Referee (iteration 4), I4-02: the index-character weight T_I over the 16 sectors, two independent ways.

(a) From H8's signed list of the 20 K-types of I(16) (h8_dirac_run1_output.txt S2), with twist counts by the Weyl
    character formula (as ref_i404.py): T_I(s) = sum_k sign_k T_k(s).
(b) Directly: T_I(s) = -(2/3) Re[chi_16(g_s) (chi_S+ - chi_S-)(g_s)], with chi_S+ - chi_S- = prod over a fixed choice of
    12 positive noncompact weights beta of p = (6,2,2) of (e^{i pi beta(H)} - e^{-i pi beta(H)}), g_s = exp(2 pi i H).
    K = SU(4) x SU(2) x SU(2) is simply connected, so S(p) is a genuine K-module and the product is a class function;
    the only convention is the overall sign (which half is S+). Checked: independence of the representative H.
"""
import cmath
import math
import itertools

W = cmath.exp(2j * math.pi / 3)
SU4 = {'A': (0, 0, 0, 0), 'B': (1, 1, 1, 0), 'C': (0, 0, 1, 2), 'D': (1, 1, 2, 2)}
SU2 = {'I': (0, 0), 'w': (1, 2)}
SECTORS = [(a, b, c) for a in 'ABCD' for b in 'Iw' for c in 'Iw']

# H8's list: (Dynkin label up to conjugation, 2 jL, 2 jR, sign)
H8 = [((2, 0, 1), 5, 2, +1), ((1, 0, 2), 2, 5, +1), ((1, 0, 0), 7, 0, +1), ((0, 0, 1), 0, 7, +1), ((1, 2, 0), 5, 0, +1),
      ((0, 2, 1), 0, 5, +1), ((0, 0, 5), 0, 1, +1), ((0, 1, 3), 2, 3, +1), ((2, 0, 3), 0, 3, +1), ((3, 0, 2), 3, 0, +1),
      ((3, 1, 0), 3, 2, +1), ((5, 0, 0), 1, 0, +1),
      ((3, 0, 0), 4, 3, -1), ((0, 0, 3), 3, 4, -1), ((1, 1, 0), 6, 1, -1), ((0, 1, 1), 1, 6, -1), ((1, 0, 4), 1, 2, -1),
      ((1, 1, 2), 1, 4, -1), ((2, 1, 1), 4, 1, -1), ((4, 0, 1), 2, 1, -1)]


def dim4(lab):
    a1, a2, a3 = lab
    return (a1 + 1) * (a2 + 1) * (a3 + 1) * (a1 + a2 + 2) * (a2 + a3 + 2) * (a1 + a2 + a3 + 3) // 12


def chi4(lab, xs):
    """Weyl character formula in mpmath (160 digits), perturbed by 1e-15 and Richardson-extrapolated (run 1 used double
    precision, which loses the fully degenerate sector A)."""
    import os, sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', 'scripts', '_deps'))
    import mpmath as mp
    mp.mp.dps = 160
    a1, a2, a3 = lab
    lam = [a1 + a2 + a3, a2 + a3, a3, 0]
    pert = [mp.mpf('0.31'), mp.mpf('1.17'), mp.mpf('2.53'), mp.mpf('3.91')]
    xm = [mp.mpc(x.real, x.imag) for x in xs]
    w = mp.exp(2j * mp.pi / 3)
    xm = [w ** int(round((cmath.phase(x) / (2 * math.pi / 3)))) if abs(x - 1) > 1e-9 else mp.mpc(1) for x in xs]

    def at(e):
        ys = [xm[i] * mp.exp(1j * e * pert[i]) for i in range(4)]
        num = mp.matrix(4, 4)
        den = mp.matrix(4, 4)
        for i in range(4):
            for j in range(4):
                num[i, j] = ys[i] ** (lam[j] + 3 - j)
                den[i, j] = ys[i] ** (3 - j)
        return mp.det(num) / mp.det(den)
    e = mp.mpf('1e-15')
    v = 2 * at(e) - at(2 * e)
    return complex(v)


def chi2(twoj, hol):
    if hol == 'I':
        return twoj + 1
    th2 = 2 * math.pi / 3
    return math.sin((twoj + 1) * th2) / math.sin(th2)


def T(lab, tl, tr, s):
    d = dim4(lab) * (tl + 1) * (tr + 1)
    c = chi4(lab, [W ** e for e in SU4[s[0]]]) * chi2(tl, s[1]) * chi2(tr, s[2])
    v = 2 * (d - c.real) / 3
    r = round(v)
    assert abs(v - r) < 1e-3, (lab, tl, tr, s, v)
    return r


plus = sum(dim4(l) * (a + 1) * (b + 1) for l, a, b, sg in H8 if sg > 0)
minus = sum(dim4(l) * (a + 1) * (b + 1) for l, a, b, sg in H8 if sg < 0)
print(f"H8's list: dimensions of the + and - halves {plus}, {minus} (so dim I(16) = 0)")
TIa = {s: sum(sg * T(l, a, b, s) for l, a, b, sg in H8) for s in SECTORS}

# (b) the product formula
# H for each holonomy: SU(4) exponents e -> H4 = e/3 shifted to trace zero; SU(2) w -> diag(1/3, -1/3)
def H_of(s, shift=(0, 0, 0, 0), sl=0, sr=0):
    e = SU4[s[0]]
    h = [x / 3 for x in e]
    tr = sum(h)
    # make it traceless by an integer shift on the last entry (exp(2 pi i H) unchanged)
    h[3] -= tr                      # tr is an integer for these sectors
    h = [h[i] + shift[i] for i in range(4)]
    hl = (1 / 3 + sl) if s[1] == 'w' else (0 + sl)
    hr = (1 / 3 + sr) if s[2] == 'w' else (0 + sr)
    return h, hl, hr


POS = [(k, s1, s2) for k in (1, 2, 3) for s1 in (+1, -1) for s2 in (+1, -1)]   # (e_0 + e_k) + s1 fL + s2 fR


def spin_diff(s, **kw):
    h, hl, hr = H_of(s, **kw)
    prod = 1
    for k, s1, s2 in POS:
        b = h[0] + h[k] + s1 * hl + s2 * hr          # doublet weights of SU(2) are +-x for H = diag(x, -x)
        prod *= 2j * math.sin(math.pi * b)
    return prod


def chi16(s):
    x4 = [W ** e for e in SU4[s[0]]]
    c4 = sum(x4)
    c4b = sum(x.conjugate() for x in x4)
    return c4 * chi2(1, s[1]) + c4b * chi2(1, s[2])


TIb = {s: -(2 / 3) * (chi16(s) * spin_diff(s)).real for s in SECTORS}
# representative independence: shift H by coroot-lattice vectors
dev = 0
for s in SECTORS:
    for sh in ((1, -1, 0, 0), (0, 2, -1, -1), (1, 1, 1, -3)):
        for sl, sr in ((1, 0), (0, 1), (1, -1)):
            v = -(2 / 3) * (chi16(s) * spin_diff(s, shift=sh, sl=sl, sr=sr)).real
            dev = max(dev, abs(v - TIb[s]))
print(f"product formula independent of the representative H (coroot shifts): max deviation {dev:.1e}")
sgn = 1 if abs(TIb[('B', 'I', 'I')] - TIa[('B', 'I', 'I')]) < 1e-6 else -1
print("sector   T_I (H8 list, Weyl characters)   T_I (product formula, convention matched to H8 at B-I-I)")
ok = True
for s in SECTORS:
    print(f"   {'-'.join(s):6s}   {TIa[s]:+6d}   {sgn * TIb[s]:+9.3f}")
    ok &= abs(TIa[s] - sgn * TIb[s]) < 1e-6
print(f"[{'PASS' if ok else 'FAIL'}] the two computations agree in every sector (up to the global S+- sign); "
      f"T_I(B-I-I) = {TIa[('B', 'I', 'I')]}, T_I(A-I-w) = {TIa[('A', 'I', 'w')]}, T_I(A-w-I) = {TIa[('A', 'w', 'I')]}")
supp = [s for s in SECTORS if TIa[s] != 0]
print("support:", ['-'.join(s) for s in supp])
# the relative sign is fixed: flipping one positive weight flips the product for every sector at once
