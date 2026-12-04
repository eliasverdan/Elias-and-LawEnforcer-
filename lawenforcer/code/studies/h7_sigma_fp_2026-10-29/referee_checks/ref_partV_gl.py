"""ref_partV_gl.py -- REFEREE: does any element of the full gl(V) (not only the redundancy o(V,G)) preserve the FP
kinetic form at the four momenta of V0? If none does, the only compensators available for a vacuum sigma_0 are the
internal so(10) and the spacetime Lorentz transformations, which is what V2-V3 assume. Exact (sympy, QQ ranks).
Output: ref_partV_gl_output.txt."""
import sys, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent.parent / 'scripts' / '_deps'))
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy import QQ

R_ = sp.Rational
eta = sp.diag(1, -1, -1, -1)
IDX = [(a, b) for a in range(4) for b in range(a, 4)]


def s_of(I):
    a, b = IDX[I]
    u = sp.zeros(4, 4)
    if a == b:
        u[a, a] = 1
    else:
        u[a, b] = u[b, a] = R_(1, 2)
    return u


def fp_upper(sb, s, q):
    ql = eta * q
    q2 = (q.T * eta * q)[0]
    ddot = (eta * sb * eta * s).trace()
    trb, trs = (eta * sb).trace(), (eta * s).trace()
    term2 = ((ql.T * sb) * eta * (ql.T * s).T)[0]
    return q2 * ddot - 2 * term2 + (ql.T * sb * ql)[0] * trs + trb * (ql.T * s * ql)[0] - q2 * trb * trs \
        - (ddot - trb * trs)


qs = [sp.Matrix([2, R_(1, 3), R_(1, 2), R_(1, 5)]), sp.Matrix([R_(3, 2), 1, R_(-1, 2), R_(1, 3)]),
      sp.Matrix([R_(1, 2), 1, R_(2, 3), R_(-1, 5)]), sp.Matrix([1, R_(3, 5), R_(4, 5), 0])]
Bs = [sp.Matrix(10, 10, lambda I, J: fp_upper(s_of(I), s_of(J), q)) for q in qs]
cols = []
for i in range(10):
    for j in range(10):
        N = sp.zeros(10, 10)
        N[i, j] = 1
        col = []
        for B in Bs:
            col += list(N * B + B * N.T)
        cols.append(col)
A = sp.Matrix(len(cols[0]), len(cols), lambda r, c: cols[c][r])
rk = DomainMatrix.from_Matrix(A).convert_to(QQ).rank()
line = f'dim {{N in gl(V) : N B(q) + B(q) N^T = 0 for the four momenta of V0}} = {100 - rk}'
print(line)
(HERE / 'ref_partV_gl_output.txt').write_text(line + '\n', encoding='utf-8')
