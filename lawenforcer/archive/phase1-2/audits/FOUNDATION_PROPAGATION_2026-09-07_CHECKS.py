"""Exact finite witnesses for foundation step 2; not a continuum PDE proof."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent
checks = []


def mat(rows):
    return [[F(x) for x in r] for r in rows]


def tr(a):
    return [list(r) for r in zip(*a)]


def add(a, b):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scale(q, a):
    return [[q * x for x in r] for r in a]


def sub(a, b):
    return add(a, scale(-1, b))


def mul(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in tr(b)] for r in a]


def comm(a, b):
    return sub(mul(a, b), mul(b, a))


def zero(n):
    return mat([[0]*n for _ in range(n)])


def blocks(a, b, c, d):
    return [r+s for r, s in zip(a, b)] + [r+s for r, s in zip(c, d)]


def realify_generator(real_part, imag_part):
    # Generator G=real_part+i*imag_part acting on a+i*b.
    return blocks(real_part, scale(-1, imag_part), imag_part, real_part)


def check(name, truth, detail=None):
    checks.append(dict(name=name, passed=bool(truth), detail=detail))


def enc(a):
    return [[str(x) for x in r] for r in a]


I = mat([[1, 0], [0, 1]])
Z = zero(2)
S = mat([[2, 1], [1, 3]])
Si = scale(F(1, 5), mat([[3, -1], [-1, 2]]))
Sd = mat([[1, 2], [2, -1]])
K = mul(S, S)
Ki = mul(Si, Si)
Kd = add(mul(Sd, S), mul(S, Sd))
H = mat([[3, 1], [1, 4]])
check('positive square root witness', S[0][0] > 0 and S[0][0]*S[1][1]-S[0][1]**2 > 0)
check('exact inverse', mul(S, Si) == I and mul(K, Ki) == I)
check('noncommuting kinetic witness', comm(K, Kd) != Z, enc(comm(K, Kd)))

Omega = scale(F(1, 2), mul(Ki, Kd))
check('metric compatibility', add(mul(tr(Omega), K), mul(K, Omega)) == Kd)
A = mul(mul(Si, H), Si)
C = scale(F(1, 2), sub(mul(Sd, Si), mul(Si, Sd)))
check('canonical connection is nonzero', C != Z, enc(C))
check('canonical Hamiltonian Hermitian', tr(A) == A and tr(C) == scale(-1, C))
G = realify_generator(scale(-1, Omega), scale(-1, mul(Ki, H)))
K4 = blocks(K, Z, Z, K)
Kd4 = blocks(Kd, Z, Z, Kd)
check('varying-metric probability conserved', add(add(mul(tr(G), K4), mul(K4, G)), Kd4) == zero(4))
Gn = realify_generator(Z, scale(-1, mul(Ki, H)))
naive_defect = add(add(mul(tr(Gn), K4), mul(K4, Gn)), Kd4)
check('omitting Kdot loses norm conservation', naive_defect == Kd4 and naive_defect != zero(4), enc(naive_defect))
T = blocks(S, Z, Z, S)
Ti = blocks(Si, Z, Z, Si)
Td = blocks(Sd, Z, Z, Sd)
Gc = realify_generator(C, scale(-1, A))
check('canonical generator by exact variable change', add(mul(mul(T, G), Ti), mul(Td, Ti)) == Gc)
check('canonical real generator antisymmetric', add(tr(Gc), Gc) == zero(4))

# A different compatible connection: flat in the S-normalized frame.
Omega_flat = mul(Si, Sd)
Delta = sub(Omega_flat, Omega)
check('flat choice also metric compatible', add(mul(tr(Omega_flat), K), mul(K, Omega_flat)) == Kd)
check('connection freedom is K-skew', add(mul(tr(Delta), K), mul(K, Delta)) == Z and Delta != Z)
check('symmetrized and flat choices differ physically', sub(mul(mul(S, Omega), Si), mul(Sd, Si)) == scale(-1, C))

# Field-space family S=I+x*X+y*Zp on its open positive neighbourhood.
X = mat([[0, 1], [1, 0]])
Zp = mat([[1, 0], [0, -1]])
Kx, Ky = scale(2, X), scale(2, Zp)
Kxy = add(mul(X, Zp), mul(Zp, X))
dx_Oy = scale(F(1, 2), add(scale(-1, mul(Kx, Ky)), Kxy))
dy_Ox = scale(F(1, 2), add(scale(-1, mul(Ky, Kx)), Kxy))
Fxy = add(sub(dx_Oy, dy_Ox), scale(F(1, 4), comm(Kx, Ky)))
check('coefficient-space curvature formula', Fxy == scale(F(-1, 4), comm(Kx, Ky)))
check('coefficient-space curvature nonzero', Fxy == mat([[0, 2], [-2, 0]]), enc(Fxy))
check('curvature compatible with positive norm', tr(Fxy) == scale(-1, Fxy))
for x, y in [(F(0), F(0)), (F(1, 4), F(1, 3)), (F(-1, 3), F(1, 5))]:
    sample = add(I, add(scale(x, X), scale(y, Zp)))
    check(f'positive coefficient chart at {x},{y}', sample[0][0] > 0 and sample[0][0]*sample[1][1]-sample[0][1]**2 > 0)

# Orthogonal projector transport at two exact points of a rotating line.
J = mat([[0, -1], [1, 0]])
# A_x=0, A_y=x*J at the origin and K(x,y)=K+x*Kx+y*Ky.
# This realizes F_A=J and differentiates D_A K directly.
wx, wy = mul(Ki, Kx), mul(Ki, Ky)
dx_wy = add(scale(-1, mul(wx, wy)), mul(Ki, comm(J, K)))
dy_wx = scale(-1, mul(wy, wx))
Ftotal_direct = add(J, add(scale(F(1, 2), sub(dx_wy, dy_wx)), scale(F(1, 4), comm(wx, wy))))
Ftotal_formula = sub(scale(F(1, 2), add(J, mul(mul(Ki, J), K))), scale(F(1, 4), comm(wx, wy)))
check('total curvature from nonflat reference jets', Ftotal_direct == Ftotal_formula)
check('total curvature K-skew', add(mul(tr(Ftotal_direct), K), mul(K, Ftotal_direct)) == Z)
Ftotal_canonical = mul(mul(S, Ftotal_direct), Si)
check('canonical total curvature anti-Hermitian', tr(Ftotal_canonical) == scale(-1, Ftotal_canonical))

P0 = mat([[1, 0], [0, 0]])
for c, s in [(F(1), F(0)), (F(3, 5), F(4, 5))]:
    U = mat([[c, -s], [s, c]])
    P = mul(mul(U, P0), tr(U))
    Pd = comm(J, P)
    generator = comm(Pd, P)
    check(f'projector identities at {c},{s}', mul(P, P) == P and tr(P) == P)
    check(f'horizontal transport generator at {c},{s}', generator == J and comm(generator, P) == Pd)
U_end = scale(-1, I)  # U(pi) for P(theta)=rotation(theta) P0 rotation(theta)^T.
check('closed projector does not imply identity transport', mul(mul(U_end, P0), tr(U_end)) == P0 and U_end != I)

# Independent ten-dimensional Sym^2 computation for the observer Cartan map.
pairs = [(i, j) for i in range(4) for j in range(i, 4)]
basis = []
for i, j in pairs:
    h = zero(4)
    h[i][j] = h[j][i] = F(1)
    basis.append(h)
r = mat([[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
variations = []
for axis in range(1, 4):
    dr = zero(4)
    dr[0][axis], dr[axis][0] = F(2), F(-2)
    cols = []
    for h in basis:
        dh = add(mul(mul(tr(dr), h), r), mul(mul(tr(r), h), dr))
        cols.append([dh[i][j] for i, j in pairs])
    variations.append(tr(cols))
for i in range(3):
    for j in range(3):
        product = mul(variations[i], variations[j])
        pullback = -sum(product[k][k] for k in range(10))/8
        check(f'observer Cartan target pullback {i},{j}', pullback == (6 if i == j else 0), str(pullback))

result = {
    'scope': 'Exact algebraic witnesses; written proofs establish general categorical and causal statements.',
    'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'passed': sum(c['passed'] for c in checks),
    'total': len(checks),
    'checks': checks,
}
(HERE / 'FOUNDATION_PROPAGATION_2026-09-07_RESULT.json').write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
print(json.dumps({k: result[k] for k in ['passed', 'total', 'script_sha256']}))
if not all(c['passed'] for c in checks):
    raise SystemExit(1)
