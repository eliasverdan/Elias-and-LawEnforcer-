"""Exact witnesses for foundation evolution. Not a nonlinear PDE/QME test."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import itertools
import json

HERE = Path(__file__).resolve().parent
checks = []


def check(name, value, detail=None):
    checks.append(dict(name=name, passed=bool(value), detail=detail))


def mat(a):
    return [[F(x) for x in row] for row in a]


def tr(a):
    return [list(row) for row in zip(*a)]


def add(a, b):
    return [[x+y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def sc(c, a):
    return [[c*x for x in row] for row in a]


def mm(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def inv(a):
    n = len(a)
    rows = [list(row)+e for row, e in zip(a, eye(n))]
    for j in range(n):
        p = next(i for i in range(j, n) if rows[i][j])
        rows[j], rows[p] = rows[p], rows[j]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for i in range(n):
            if i != j:
                v = rows[i][j]
                rows[i] = [x-v*y for x, y in zip(rows[i], rows[j])]
    return [row[n:] for row in rows]


M, K, T = mat([[2, 0], [0, 3]]), mat([[5]]), mat([[1, 2]])
W = add(M, mm(tr(T), mm(K, T)))
Wi = inv(W)
check("constrained kinetic matrix", W == mat([[7, 10], [10, 23]]))
check("direct inverse and identity", Wi == sc(F(1, 61), mat([[23, -10], [-10, 7]])))
check("inverse left and right", mm(W, Wi) == eye(2) == mm(Wi, W))
constraint_inverse = inv(add(inv(K), mm(T, mm(inv(M), tr(T)))))
correction = mm(mm(inv(M), tr(T)), mm(constraint_inverse, mm(T, inv(M))))
woodbury = add(inv(M), sc(-1, correction))
check("second-class reduction equals pulled-back inverse", woodbury == Wi)
check("endpoint bracket differs from independent endpoint bracket",
      mm(T, mm(Wi, tr(T))) == mat([[F(11, 61)]]) != inv(K))

# A noncommuting, non-diagonal matrix example tests the full rectangular identity.
M2 = mat([[4, 1, 0], [1, 3, 1], [0, 1, 2]])
K2 = mat([[3, 1], [1, 2]])
T2 = mat([[1, 2, 0], [0, -1, 1]])
W2 = add(M2, mm(tr(T2), mm(K2, T2)))
Mi, Ki = inv(M2), inv(K2)
constraint_inverse2 = inv(add(Ki, mm(T2, mm(Mi, tr(T2)))))
correction2 = mm(mm(Mi, tr(T2)), mm(constraint_inverse2, mm(T2, Mi)))
Wi2 = add(Mi, sc(-1, correction2))
check("rectangular noncommuting Woodbury inverse", mm(W2, Wi2) == eye(3))
check("rectangular cross bracket respects trace",
      mm(T2, mm(Wi2, tr(T2))) == mm(mm(T2, Wi2), tr(T2)))

# Moving trace, constant whitened metric: M=9I-2T^T T near T=(1,1).
T0, dT, K0 = mat([[1, 1]]), mat([[0, 1]]), mat([[2]])
C = sc(F(1, 2), add(mm(tr(T0), mm(K0, dT)),
                    sc(-1, mm(tr(dT), mm(K0, T0)))))
check("moving-trace connection is anti-Hermitian", tr(C) == sc(-1, C))
check("moving-trace connection survives constant W", C == mat([[0, 1], [-1, 0]]))
Omega = sc(F(1, 9), C)
check("full whitening retains trace connection", Omega != mat([[0, 0], [0, 0]]))

# Noncommuting whitening connection curvature at R=diag(2,3).
R, X, Y = mat([[2, 0], [0, 3]]), mat([[0, 1], [1, 0]]), mat([[1, 0], [0, 0]])
Ri = inv(R)
def omega(d):
    return sc(F(1, 2), add(mm(Ri, d), sc(-1, mm(d, Ri))))
def domega(d1, d2):
    dri = sc(-1, mm(Ri, mm(d1, Ri)))
    return sc(F(1, 2), add(mm(dri, d2), sc(-1, mm(d2, dri))))
Ox, Oy = omega(X), omega(Y)
curv = add(add(domega(X, Y), sc(-1, domega(Y, X))),
           add(mm(Ox, Oy), sc(-1, mm(Oy, Ox))))
check("noncommuting normalization has nonzero curvature", curv != mat([[0, 0], [0, 0]]))
check("curvature is anti-Hermitian", tr(curv) == sc(-1, curv))
for n in [1, 2, 5, 11]:
    k = F(3, 2)
    tn = [list(map(F, [1]*n))]
    wn = add(eye(n), sc(k, mm(tr(tn), tn)))
    check(f"rank-one endpoint limit witness N={n}",
          mm(tn, mm(inv(wn), tr(tn)))[0][0] == F(n)/(1+k*n))

# Exterior algebra: form orientation and the mixed momentum shift.
def fa(*items):
    out = {}
    for d in items:
        for key, value in d.items():
            out[key] = out.get(key, F(0))+value
    return {k: v for k, v in out.items() if v}
def fs(c, a):
    return {k: c*v for k, v in a.items() if c*v}
def wedge(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if set(i).intersection(j):
                continue
            t = i+j
            sign = (-1)**sum(t[p] > t[q] for p in range(len(t)) for q in range(p+1, len(t)))
            key = tuple(sorted(t))
            out[key] = out.get(key, F(0))+sign*x*y
    return {k: v for k, v in out.items() if v}
dt = {(0,): F(1)}
beta = {(1,): F(2), (3,): F(-1)}
B0 = F(3)
bf = fa(fs(B0, dt), beta)
e1, e2 = {(2,): F(5), (4,): F(2)}, {(1,): F(-2), (2,): F(1)}
f1, f2 = {(1, 3): F(3), (2, 4): F(-1)}, {(1, 4): F(2), (2, 3): F(1)}
F1, F2 = fa(wedge(dt, e1), f1), fa(wedge(dt, e2), f2)
def characteristic(x1, x2):
    s = fa(x1, x2)
    return fa(wedge(s, s), fs(-3, fa(wedge(x1, x1), wedge(x2, x2))))
direct = wedge(bf, characteristic(F1, F2))
cross = fa(wedge(fa(e1, e2), fa(f1, f2)),
           fs(-3, fa(wedge(e1, f1), wedge(e2, f2))))
expected = wedge(dt, fa(fs(B0, characteristic(f1, f2)),
                       fs(-2, wedge(beta, cross))))
check("mixed B wedge colour-character temporal split", direct == expected)
check("mixed term has a nonzero electric momentum shift", wedge(beta, cross) != {})
# Velocity second differences vanish with magnetic and B backgrounds held fixed.
def lmix(q):
    a1, a2 = fa(wedge(dt, fs(q, e1)), f1), fa(wedge(dt, fs(q, e2)), f2)
    return wedge(bf, characteristic(a1, a2)).get((0, 1, 2, 3, 4), F(0))
check("mixed term has zero velocity Hessian witness", lmix(2)-2*lmix(1)+lmix(0) == 0)
check("spatial five-form vanishes in four spatial dimensions",
      wedge(beta, characteristic(f1, f2)) == {})

# Sourced real messenger derivative shift: A'=sqrt(2)L0[-J0+(J0+JL)r].
# Strip sqrt(2); all following coefficients are exact rational identities.
J0, JL, L0, b = F(2), F(3), F(5), F(7, 3)
Aprime = lambda r: L0*(-J0+(J0+JL)*r)
check("PQ homogeneous normal variable at left source", -b*Aprime(0) == L0*b*J0)
check("PQ homogeneous normal variable at right source", b*Aprime(1) == L0*b*JL)
cr = 1/(L0**2*b**3)
H = mat([[L0, 0], [0, L0*cr]])
Ar = mat([[0, cr], [1, 0]])
check("internal messenger principal symbol is symmetrized", mm(H, Ar) == tr(mm(H, Ar)))
check("internal messenger speed squared", mm(Ar, Ar) == sc(cr, eye(2)))
normal_trace = mat([[F(13)], [0]])
check("homogeneous messenger boundary energy flux vanishes",
      mm(tr(normal_trace), mm(H, mm(Ar, normal_trace)))[0][0] == 0)
check("internal speed is positive on selected radius stratum", cr > 0)

result = {
    "status": "PASS" if all(c["passed"] for c in checks) else "FAIL",
    "passed": sum(c["passed"] for c in checks), "total": len(checks),
    "scope": "Exact algebraic witnesses only: trace-constrained inverse, kinetic connections, mixed-form momentum shift, and real-PQ boundary principal block. No PDE existence or quantum test.",
    "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "checks": checks,
}
(HERE/"FOUNDATION_EVOLUTION_2026-09-07_RESULT.json").write_text(
    json.dumps(result, indent=2)+"\n", encoding="utf-8")
print(json.dumps({k: result[k] for k in ["status", "passed", "total", "scope"]}))
raise SystemExit(0 if result["status"] == "PASS" else 1)
