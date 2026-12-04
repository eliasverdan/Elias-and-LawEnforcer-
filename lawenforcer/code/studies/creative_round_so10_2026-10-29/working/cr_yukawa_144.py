"""cr_yukawa_144.py -- step 1 of the creative round's shortlist item 1: which Yukawa couplings a 144 admits.

For Weyl fermions in R1 and R2, a Lorentz-invariant Yukawa coupling psi chi phi exists iff phi* is in R1 x R2.
Decomposes 16 x 16, 16 x 16bar, 16 x 144, 16bar x 144, 144 x 144 and 144 x 144bar by the Brauer-Klimyk formula for
D5 (orthonormal weights, rho = (4,3,2,1,0)), and reports where the 10, 54, 126 and 126bar (and their conjugates)
occur. Self-contained; run with python -B.
"""
import itertools
import sys
from collections import Counter
import numpy as np

sys.dont_write_bytecode = True
RHO = np.array([4, 3, 2, 1, 0], float)
POS = []
for i in range(5):
    for j in range(i + 1, 5):
        r = np.zeros(5); r[i] = 1; r[j] = -1; POS.append(r)
        r = np.zeros(5); r[i] = 1; r[j] = 1; POS.append(r)


def wdim(lam):
    lam = np.asarray(lam, float)
    return round(np.prod([np.dot(lam + RHO, a) for a in POS]) / np.prod([np.dot(RHO, a) for a in POS]))


def key(v):
    return tuple(np.round(np.asarray(v, float) * 2).astype(int))     # twice the weight, integer


def unkey(k):
    return np.array(k, float) / 2


def to_dominant(mu):
    a = np.abs(mu)
    if len(set(np.round(a, 9))) < 5:
        return None, 0
    s = int(np.sum(mu < -1e-12))
    order = list(np.argsort(-a, kind='stable'))
    sign = 1
    for i in range(5):
        for j in range(i + 1, 5):
            if order[i] > order[j]:
                sign = -sign
    w = a[order].copy()
    if s % 2 == 1 and w[-1] > 1e-12:
        w[-1] = -w[-1]
    return w, sign


def weights_vector():
    out = Counter()
    for i in range(5):
        for s in (1, -1):
            v = np.zeros(5); v[i] = s; out[key(v)] += 1
    return out


def weights_spinor(parity):
    out = Counter()
    for signs in itertools.product((1, -1), repeat=5):
        if (sum(1 for x in signs if x < 0) % 2) == parity:
            out[key(np.array(signs) / 2)] += 1
    return out


def tensor_weights(A, B):
    out = Counter()
    for ka, ma in A.items():
        for kb, mb in B.items():
            out[tuple(np.array(ka) + np.array(kb))] += ma * mb
    return out


def decompose(hw_lambda, weights_mu):
    acc = Counter()
    lam = np.asarray(hw_lambda, float)
    for k, m in weights_mu.items():
        w, sg = to_dominant(lam + unkey(k) + RHO)
        if w is None:
            continue
        acc[key(w - RHO)] += sg * m
    return {k: m for k, m in acc.items() if m != 0}


def name(k):
    lam = unkey(k)
    return f'{wdim(lam)}[' + ', '.join(f'{x:g}' for x in lam) + ']'


S16 = weights_spinor(0)           # even number of minus signs: highest weight (1/2,...,1/2)
S16b = weights_spinor(1)
hw16 = np.array([0.5] * 5)
hw16b = np.array([0.5, 0.5, 0.5, 0.5, -0.5])
V10 = weights_vector()
# 144 = 10 x 16 - 16bar
W144 = tensor_weights(V10, S16)
for k, m in S16b.items():
    W144[k] -= m
W144 = Counter({k: m for k, m in W144.items() if m})
hw144 = np.array([1.5, 0.5, 0.5, 0.5, 0.5])
W144b = Counter({tuple(-np.array(k)): m for k, m in W144.items()})
hw144b = np.array([1.5, 0.5, 0.5, 0.5, -0.5])

print('check dims: 16', wdim(hw16), '144', wdim(hw144), 'weights(144)', sum(W144.values()))
d10x16 = decompose([1, 0, 0, 0, 0], S16)
print('control 10 x 16 =', ' + '.join(f'{m}x{name(k)}' for k, m in d10x16.items()))

targets = {key([1, 0, 0, 0, 0]): '10', key([2, 0, 0, 0, 0]): '54', key([1, 1, 1, 1, 1]): '126',
           key([1, 1, 1, 1, -1]): '126bar', key([1, 1, 0, 0, 0]): '45', key([1, 1, 1, 1, 0]): '210'}
products = [('16 x 16', hw16, S16), ('16 x 16bar', hw16, S16b), ('16 x 144', hw144, S16), ('16bar x 144', hw144, S16b),
            ('144 x 144', hw144, W144), ('144 x 144bar', hw144, W144b)]
for label, hw, wts in products:
    d = decompose(hw, wts)
    tot = sum(m * wdim(unkey(k)) for k, m in d.items())
    found = [f'{targets[k]} (x{m})' for k, m in d.items() if k in targets]
    print(f'{label:>14} = ' + ' + '.join(f'{m}x{wdim(unkey(k))}' for k, m in sorted(d.items(), key=lambda t: wdim(unkey(t[0])))) +
          f'   [total {tot}]   contains: {", ".join(found) if found else "none of 10/45/54/126/126bar/210"}')

# =====================================================================================================================
# POST-REFEREE PART (29 Oct 2026; referee items m4 and M2, working/referee.txt). Added after the referee's report and
# not pre-registered. Nothing above this line is changed, so the lines printed above are unchanged; this part only
# adds lines at the end of the output.
# A Majorana-type Yukawa psi psi phi with one Weyl field psi in R needs phi* in the SYMMETRIC square Sym^2(R): the
# Lorentz contraction psi^T eps psi of anticommuting fields is symmetric in the gauge indices. So 144 x 144 is split
# here into Sym^2(144) and Lambda^2(144), by the same Brauer-Klimyk peel with the trivial highest weight (each weight
# mu of the character contributes sign(w) to the irrep w(mu + rho) - rho).
# =====================================================================================================================
print('--- post-referee part (29 Oct; referee m4, M2): Sym^2 and Lambda^2 of the 144 ---')
L144 = [k for k, m in sorted(W144.items()) for _ in range(m)]          # the 144 weights, with multiplicity
SYM, ALT = Counter(), Counter()
for i in range(len(L144)):
    for j in range(i, len(L144)):
        wsum = tuple(np.array(L144[i]) + np.array(L144[j]))
        SYM[wsum] += 1
        if j > i:
            ALT[wsum] += 1
ZERO = np.zeros(5)
for label, wts, expect in (('Sym^2(144)', SYM, 144 * 145 // 2), ('Lambda^2(144)', ALT, 144 * 143 // 2)):
    d = decompose(ZERO, wts)
    tot = sum(m * wdim(unkey(k)) for k, m in d.items())
    found = [f'{targets[k]} (x{m})' for k, m in d.items() if k in targets]
    print(f'{label:>14} = ' + ' + '.join(f'{m}x{name(k)}' for k, m in sorted(d.items(), key=lambda t: (wdim(unkey(t[0])), t[0]))) +
          f'   [total {tot}, expected {expect}]   contains: {", ".join(found) if found else "none of 10/45/54/126/126bar/210"}')
    if label.startswith('Sym'):
        DSYM = d
    else:
        DALT = d
k126, k126b, k54, k10 = key([1, 1, 1, 1, 1]), key([1, 1, 1, 1, -1]), key([2, 0, 0, 0, 0]), key([1, 0, 0, 0, 0])
both = DSYM.get(k126, 0) == 1 and DSYM.get(k126b, 0) == 1 and DALT.get(k126, 0) == 0 and DALT.get(k126b, 0) == 0
print(f'    the 126 and the 126bar each occur once in Sym^2(144) and not in Lambda^2(144): {both}')
print(f'    the 54 occurs in neither (Sym^2 x{DSYM.get(k54, 0)}, Lambda^2 x{DALT.get(k54, 0)}); the 10 occurs in Sym^2 '
      f'x{DSYM.get(k10, 0)}')
print('    so a vector-like pair psi (144) + psi\' (144bar), with Dirac mass M0 psi psi\' (1 in 144 x 144bar), has four 126')
print('    Yukawas: y1 psi psi Sigma, y2 psi psi Sigma*, y3 psi\' psi\' Sigma, y4 psi\' psi\' Sigma*; the 54 couples only as')
print('    y_Phi psi psi\' Phi (54 in 144 x 144bar). Rephasing psi, psi\', Sigma leaves y2 y3 M0*^2 and y1 y4 M0*^2 invariant.')
