"""rc6_u8_span.py -- referee check 6: S10(i). Are RA's U(8) invariants t^2 and q = tr (H H^+)^2, pulled back by
iota_zeta, in the span of the four SO(10) quartics J_R restricted to the arena?  Exact over Q(sqrt2) (sympy), at 10
random arena points H (not rank one). Imports only ref_core, ref_arena. Output: rc6_u8_span_output.txt."""
import sys, pathlib
import numpy as np
import sympy as sp
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_core as R
import ref_arena as A

OUT = open(HERE / 'rc6_u8_span_output.txt', 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + '\n')


rng = np.random.default_rng(606)
RS = ['54', '1050', '4125', '2772']


def split(H):
    S = np.zeros_like(H)
    for i, (c, r) in enumerate(A.EIGHT):
        for j, (c2, r2) in enumerate(A.EIGHT):
            S[i, j] = (H[i, j] - H[A.IDX8[(c, r2)], A.IDX8[(c2, r)]]) / 2
    return S, H - S


def BofH(H):
    out = np.zeros(R.D, complex)
    for i in range(8):
        for j in range(8):
            if H[i, j] != 0:
                b = A.Bpair(i, j)
                out += H[i, j] * (b[0] + 1j * b[1])
    return out


pts = []
for _ in range(10):
    H = np.zeros((8, 8), complex)
    for i in range(8):
        for j in range(i, 8):
            H[i, j] = H[j, i] = complex(rng.integers(-1, 2), rng.integers(-1, 2))
    HS, HD = split(H)
    a2, s2 = A.to_pair(2 * BofH(HD)), A.to_pair(2 * BofH(HS))
    Vs = [R.outer(a2, a2), R.cadd((1, R.outer(a2, s2)), (1, R.outer(s2, a2))), R.outer(s2, s2)]
    pws = [R.Tpowers(V, 3) for V in Vs]
    M = {Rr: {} for Rr in RS}
    for k in range(3):
        for l in range(3):
            b = R.proj_bilinears(Vs[k], pws[l], R.LAG_SYM2)
            for Rr in RS:
                M[Rr][(k, l)] = sp.Rational(b[Rr][0].numerator, b[Rr][0].denominator) + sp.I * sp.Rational(b[Rr][1].numerator, b[Rr][1].denominator)
    t = sp.Rational(int(round(np.sum(abs(H) ** 2) * 4)), 4)
    G = H @ H.conj().T
    q = sp.Rational(int(round(np.trace(G @ G).real * 16)), 16)
    pts.append((M, t, q))
for zn, zv in (('1', sp.Integer(1)), ('sqrt2', sp.sqrt(2)), ('2', sp.Integer(2))):
    rows = []
    for M, t, q in pts:
        J = [sp.nsimplify(sp.expand(sum(zv ** (k + l) * M[Rr][(k, l)] for k in range(3) for l in range(3)))) for Rr in RS]
        rows.append(J + [t * t * 16, q * 16])                         # pieces were doubled: scale is irrelevant for ranks
    Mx = sp.Matrix(rows)
    r4 = Mx[:, :4].rank(simplify=True)
    rt = Mx[:, [0, 1, 2, 3, 4]].rank(simplify=True)
    rq = Mx[:, [0, 1, 2, 3, 5]].rank(simplify=True)
    say(f'zeta = {zn}: rank J_R = {r4}; with t^2: {rt} (t^2 in span: {rt == r4}); with q: {rq} (q in span: {rq == r4})')
OUT.close()
