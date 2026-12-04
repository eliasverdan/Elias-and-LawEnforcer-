"""RR3 form (b), part 3: which cubic couplings does b1 have at phi = 0? (kill 1's frozen reading: a 'current' is a scalar
coupled linearly to a bilinear of the carrier.) Rebuilds b1 by executing rr3_form_b.py up to its vacuum section.
Run: python -E rr3_form_b_cubic.py > rr3_form_b_cubic_runN_output.txt"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, 'rr3_form_b.py'), encoding='utf-8').read()
cut = src.index('# the M3 vacuum inside b1')
g = {'__file__': os.path.join(HERE, 'rr3_form_b.py'), '__name__': 'rr3_form_b_prefix'}
exec(compile(src[:cut], 'rr3_form_b.py[prefix]', 'exec'), g)
np, B1, LR, XU, out, check, rng, ad_on_scalars = (g[k] for k in ('np', 'B1', 'LR', 'XU', 'out', 'check', 'rng', 'ad_on_scalars'))

out('b1 cubic couplings at phi = 0, by sector (sectors: SO(3)_R Casimir and X charge of the scalars)')
CR = sum(ad_on_scalars(B1, x)[0] @ ad_on_scalars(B1, x)[0] for x in LR)
AX = ad_on_scalars(B1, XU)[0]
CX = AX @ AX
w, v = np.linalg.eigh((CR + CR.T) / 2 + np.sqrt(2) * (CX + CX.T) / 2)
sect = {}
for i in range(B1.K):
    key = (round(float(v[:, i] @ CR @ v[:, i])), round(float(v[:, i] @ CX @ v[:, i])))
    sect.setdefault(key, []).append(v[:, i])
names = {(-2, 0): 'neutral triplet (a (1,1,3)-type current)', (-2, -1): 'charged triplet (the carrier type)',
         (0, -4): 'charge-2 singlet', (0, 0): 'neutral singlet'}
out(f'  sectors: { {names[k]: len(x) for k, x in sect.items()} }')
mons = [(i, j) for i in range(5) for j in range(5) if i + j <= 4]
pts = [(s, t) for s in (-1.0, -0.5, 0.0, 0.5, 1.0) for t in (-1.0, -0.5, 0.0, 0.5, 1.0)]
A = np.array([[s ** i * t ** j for (i, j) in mons] for (s, t) in pts])


def coupling(U, Vv, ntry=60):
    """max |coefficient of s t^2| of V(s u + t v) over random unit u in span(U), v in span(Vv)."""
    best = 0.0
    for _ in range(ntry):
        u = np.array(U).T @ rng.standard_normal(len(U)); u /= np.linalg.norm(u)
        x = np.array(Vv).T @ rng.standard_normal(len(Vv)); x /= np.linalg.norm(x)
        vals = np.array([B1.V(s * u + t * x) for (s, t) in pts])
        c, *_ = np.linalg.lstsq(A, vals, rcond=None)
        fitres = float(np.linalg.norm(A @ c - vals))
        assert fitres < 1e-8, fitres
        best = max(best, abs(c[mons.index((1, 2))]))
    return best


tab = {}
for ku, U in sect.items():
    for kv, Vv in sect.items():
        tab[(names[ku], names[kv])] = coupling(U, Vv)
        out(f'  max |c(s t^2)|, s along [{names[ku]}], t along [{names[kv]}]: {tab[(names[ku], names[kv])]:.4f}')
cur, car = names[(-2, 0)], names[(-2, -1)]
check('b1: at phi = 0 the neutral triplet couples linearly to a bilinear of the charged triplets (cubic term present)',
      tab[(cur, car)] > 1e-3, f'(max coefficient {tab[(cur, car)]:.4f})')
out('note: phi = 0 is the canonical connection of the chosen complement; V(0) = 64 > 0, it is not a vacuum.')
