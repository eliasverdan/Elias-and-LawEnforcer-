"""Referee estimate (iteration 3): how large is a B-unique bulk multiplet for the gauge couplings?

Crude 4D estimate in the W_B sector (B-I-I): SU(2)_L and SU(2)_R are unbroken there, so each KK level of a 7D Dirac
fermion in (r4, jL, jR) adds full SU(2)_R multiplets. At level n (|mu| = n + 3/2 in units 1/R, a = 0) a component
of SU(4) x SU(2)_L phase p carries d_n(p) 4D Dirac fermions (untwisted d_n(0) = 2, 2, 10, 14, ...; twisted d_n(1) =
1, 5, 7, 13, ...). SU(2)_R index at level n: T(jR) * sum over SU(4) x SU(2)_L components of d_n(p).
One loop: d(1/alpha)/d ln mu = -b/(2 pi), b = (4/3) * (index of the 4D Dirac fermions below mu) (+ the PS gauge
content, ignored: |b0| ~ few). Start: 1/alpha_R = 4 pi/g_R^2 with g_R = 0.545 (NGE's carriers) at mu = 1/R.
This is an order-of-magnitude estimate of where perturbation theory fails, not a computation of the carriers.
"""
import itertools
import math
import cmath

W = cmath.exp(2j * math.pi / 3)


def ssyt(shape, nmax):
    cells = [(i, j) for i, row in enumerate(shape) for j in range(row)]
    out, T = [], {}

    def rec(k):
        if k == len(cells):
            c = [0] * nmax
            for v in T.values():
                c[v - 1] += 1
            out.append(tuple(c))
            return
        i, j = cells[k]
        lo = 1
        if j > 0:
            lo = max(lo, T[(i, j - 1)])
        if i > 0:
            lo = max(lo, T[(i - 1, j)] + 1)
        for v in range(lo, nmax + 1):
            T[(i, j)] = v
            rec(k + 1)
        T.pop((i, j), None)
    rec(0)
    return out


def mult(n, tw):
    dim = 2 * (n + 1) * (n + 2)
    c3 = lambda k: (0, 1, -1)[k % 3]
    tr = (n + 2) * c3(n + 1) + (n + 1) * c3(n + 2)
    return (dim - tr) // 3 if tw else (dim + 2 * tr) // 3


def TSU2(twoj):
    j = twoj / 2
    return j * (j + 1) * (2 * j + 1) / 3


def landau(lab, tl, tr, gR=0.545, label=""):
    w4 = ssyt([lab[0] + lab[1] + lab[2], lab[1] + lab[2], lab[2]], 4)
    eB = (1, 1, 1, 0)
    ph4 = [sum(n * x for n, x in zip(c, eB)) % 3 for c in w4]
    # SU(2)_L trivial in B-I-I: every SU(4) x SU(2)_L component has the SU(4) phase
    ntw = sum(1 for p in ph4 if p) * (tl + 1)
    nun = sum(1 for p in ph4 if not p) * (tl + 1)
    inv = 4 * math.pi / gR ** 2
    lnmu, b = math.log(1.0), 0.0
    out = []
    for n in range(0, 40):
        m = n + 1.5
        # run from previous threshold to this one with current b
        lnm = math.log(m)
        inv_new = inv - b / (2 * math.pi) * (lnm - lnmu)
        if inv_new <= 0:
            mu_lp = math.exp(lnmu + inv * 2 * math.pi / b)
            return mu_lp, out
        inv, lnmu = inv_new, lnm
        idx = TSU2(tr) * (ntw * mult(n, True) + nun * mult(n, False))
        b += 4.0 / 3.0 * idx
        out.append((m, b, inv))
    return None, out


for rep, nm in ((((2, 0, 1), 2, 3), "(36,3,4)"), (((2, 0, 1), 3, 2), "(36,4,3)"), (((2, 0, 1), 2, 5), "(36,3,6)"),
                (((0, 1, 3), 2, 5), "(84',3,6)")):
    mu, tab = landau(*rep)
    print(f"{nm:44s} SU(2)_R index added at the first level: {tab[0][1] * 3 / 4:8.1f}; b after level 0: {tab[0][1]:8.1f};"
          f"  one-loop Landau pole of g_R at mu ~ {mu:.2f}/R" if mu else f"{nm}: no pole below 40/R")
print("(for comparison, the first KK level of the fermion is at 1.5/R; for the scalar (10bar,3,1) the index is that of"
      " a complex scalar, 1/4 of a Dirac fermion's per unit index, so its b above is overstated by 4)")
