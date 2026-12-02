"""r2e2_relation.py - follow-up to r2e_injectivity.py (whose header is left as first written).

r2e found: the hand relation in its header does NOT vanish on G_SM, and the restriction is NOT injective at
dimension <= 65 (one kernel vector, 128 dimensions a side). The header relation had an arithmetic slip:
with A = b^{1/3} chi_3 + 1/b, Ab = b^{-1/3} chi_3b + b, S = b^{-2/3} chi_3 + b^{2/3} chi_3b, t = b + 1/b one has
S + b^2 + b^-2 = A/b + b Ab and b^2 + b^-2 = t^2 - 2, so P = S + t^2 - 2 (not - 3).

EXPECTED OUTCOME (written before the first run): with P = S + t^2 - 2 the virtual representation
   Phi = P (t (A + Ab) - P) - A^2 - Ab^2 - (t^2 - 2) A Ab
vanishes on G_SM and equals (up to sign) the kernel vector found by r2e: positive and negative parts of dimension
128, c = +1 irreducibles on one side and c = -1 on the other.
Also: Lemma B' as used in the report: the kernel of the restriction on the span of irreducibles of dimension <= 65
is spanned by one vector with 128 dimensions on each side, so two PS representations of dimension <= 65 each (in fact
<= 127) with constituents of dimension <= 65 that agree on G_SM are isomorphic.
"""
from cb_lib import *


def vmul(x, y):
    out = {}
    for r1, c1 in x.items():
        for r2, c2 in y.items():
            for rp, m in PS.tensor(r1, r2).items():
                out[rp] = out.get(rp, 0) + c1 * c2 * m
    return {k: v for k, v in out.items() if v}


def vadd(x, y, s=1):
    out = dict(x)
    for k, v in y.items():
        out[k] = out.get(k, 0) + s * v
    return {k: v for k, v in out.items() if v}


one = {ps((0, 0, 0), 1, 1): 1}
A = {ps((1, 0, 0), 1, 1): 1}
Ab = {ps((0, 0, 1), 1, 1): 1}
S = {ps((0, 1, 0), 1, 1): 1}
t = {ps((0, 0, 0), 1, 2): 1}
t2 = vmul(t, t)
P = vadd(vadd(S, t2), one, -2)
lhs = vmul(P, vadd(vmul(t, vadd(A, Ab)), P, -1))
rhs = vadd(vadd(vmul(A, A), vmul(Ab, Ab)), vmul(vadd(t2, one, -2), vmul(A, Ab)))
D = vadd(lhs, rhs, -1)
smD = {}
for r, cf in D.items():
    for s, m in ps_to_sm(r).items():
        smD[s] = smD.get(s, 0) + cf * m
smD = {k: v for k, v in smD.items() if v}
print('corrected relation: restriction to G_SM vanishes: %s' % (not smD))
print('   positive part (dim %d):' % sum(cf * PS.dim(r) for r, cf in D.items() if cf > 0),
      ' + '.join('%d %s' % (cf, ps_name(r)) for r, cf in sorted(D.items()) if cf > 0))
print('   negative part (dim %d):' % -sum(cf * PS.dim(r) for r, cf in D.items() if cf < 0),
      ' + '.join('%d %s' % (-cf, ps_name(r)) for r, cf in sorted(D.items()) if cf < 0))
print('   c of positive part:', sorted({c_of(r) for r, cf in D.items() if cf > 0}),
      ' c of negative part:', sorted({c_of(r) for r, cf in D.items() if cf < 0}))
kern_pos = {ps((1, 0, 0), 1, 2): 1, ps((0, 0, 1), 1, 2): 1, ps((1, 0, 0), 1, 4): 1, ps((0, 0, 1), 1, 4): 1,
            ps((1, 1, 0), 1, 2): 1, ps((0, 1, 1), 1, 2): 1}
kern_neg = {ps((0, 0, 0), 1, 1): 2, ps((0, 0, 0), 1, 5): 1, ps((2, 0, 0), 1, 1): 1, ps((0, 0, 2), 1, 1): 1,
            ps((0, 1, 0), 1, 3): 2, ps((0, 2, 0), 1, 1): 1, ps((1, 0, 1), 1, 3): 1}
K = vadd(kern_pos, kern_neg, -1)
print('equals the r2e kernel vector up to sign:', D == K or D == {k: -v for k, v in K.items()})
