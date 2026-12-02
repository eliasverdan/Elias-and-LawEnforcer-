"""Exact finite diagnostics, not a certification of smooth PDE existence."""
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
import hashlib
import json

checks = []
def check(name, condition):
    checks.append({"name": name, "passed": bool(condition)})
def sign(p):
    return (-1) ** sum(p[i] > p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def eps(p):
    return sign(p) if len(set(p)) == len(p) else 0
metric = [-1, 1, 1, 1]
def field(e, b):
    f = [[Q(0) for _ in range(4)] for _ in range(4)]
    for i in range(3):
        f[0][i+1] = Q(e[i])
        f[i+1][0] = -Q(e[i])
        for j in range(3):
            f[i+1][j+1] = sum(Q(eps((i,j,k))) * b[k] for k in range(3))
    return f
def star(f):
    return [[sum(Q(eps((a,b,c,d)),2)*metric[c]*metric[d]*f[c][d]
                 for c in range(4) for d in range(4))
             for b in range(4)] for a in range(4)]
def invariant(f):
    return sum(metric[a]*metric[b]*f[a][b]**2 for a in range(4) for b in range(4))
def wedge(f, g):
    return sum(Q(sign(p),4)*f[p[0]][p[1]]*g[p[2]][p[3]] for p in permutations(range(4)))
def stress(f):
    z = invariant(f)
    return [[sum(metric[c]*f[a][c]*f[b][c] for c in range(4))
             - (Q(metric[a],4)*z if a == b else 0)
             for b in range(4)] for a in range(4)]
cases = [
    ((1,0,0),(0,0,0)),
    ((0,0,0),(0,2,0)),
    ((1,2,3),(4,-2,1)),
    ((Q(1,2),Q(-2,3),3),(Q(7,5),0,Q(-3,4))),
    ((1,1,0),(0,1,1)),
]
for k,(e,b) in enumerate(cases):
    f = field(e,b)
    sf = star(f)
    t,ts = stress(f),stress(sf)
    check(f"case {k}: Lorentz star squared", star(sf) == [[-v for v in row] for row in f])
    check(f"case {k}: dual invariant reverses", invariant(sf) == -invariant(f))
    check(f"case {k}: dual Pontryagin reverses", wedge(sf,sf) == -wedge(f,f))
    check(f"case {k}: dual stress agrees", ts == t)
    check(f"case {k}: paired trace invariant vanishes", 2*invariant(f)+2*invariant(sf) == 0)
    check(f"case {k}: paired character vanishes", 2*wedge(f,f)+2*wedge(sf,sf) == 0)
    check(f"case {k}: paired stress factor four",
          all(2*t[a][b]+2*ts[a][b] == 4*t[a][b] for a in range(4) for b in range(4)))
    check(f"case {k}: traceless stress", sum(metric[a]*t[a][a] for a in range(4)) == 0)

# T1=diag(1,1,-2)/sqrt(3), T2=diag(1,-1,0): evaluate
# squared traces rationally without approximating sqrt(3).
check("Cartan generators traceless", sum([1,1,-2]) == sum([1,-1,0]) == 0)
check("Cartan generators orthogonal", sum(x*y for x,y in zip([1,1,-2],[1,-1,0])) == 0)
check("Cartan squared traces both two", Q(sum(x*x for x in [1,1,-2]),3) == sum(x*x for x in [1,-1,0]) == 2)

# Physical conormal variable p=rho F/(lambda b).
rho,lam,b,F,db,dF = map(Q,[3,2,5,7,11,13])
p = rho*F/(lam*b)
dp = rho*dF/(lam*b)-p*db/b
check("physical current tangent reconstruction", lam*b/rho*dp+db/b*F == dF)
check("relative radius term absorbed in current", dp == rho/(lam*b)*(dF-F*db/b))

# Constant conformal seed and pointwise sub/supersolution signs.
kappa,M2,a,tau = Q(3,2),Q(9),Q(2),Q(2)
c = Q(2,3)*tau*tau
d = 4*kappa*a*a/M2
check("Einstein-Maxwell constant conformal seed", c == d)
check("constant CMC relation", tau*tau == 6*kappa*a*a/M2)
dmin,dmax = Q(1,3),Q(8,3)
check("conformal constant lower barrier", all(c*(dmin/c)-v <= 0 for v in [dmin,Q(1),dmax]))
check("conformal constant upper barrier", all(c*(dmax/c)-v >= 0 for v in [dmin,Q(1),dmax]))
check("conformal reaction strictly increasing",
      all(5*c*x**4+3*d*x**-4 > 0 for x in [Q(1,3),Q(1),Q(7,2)]))

# Form residual lift: (K+lambda)L=R, and subtracting L turns a
# V*-residual into the Hilbert-valued lambda*L-M*Ltt-D*Lt.
K,shift,L,M,Ltt,D,Lt = map(Q,[7,3,2,5,11,13,17])
R = (K+shift)*L
check("elliptic residual-lift identity",
      R-M*Ltt-D*Lt-K*L == shift*L-M*Ltt-D*Lt)

path = Path(__file__).resolve()
result = dict(
    status="PASS" if all(x["passed"] for x in checks) else "FAIL",
    passed=sum(x["passed"] for x in checks),
    total=len(checks),
    scope="Exact duality, Cartan normalization, physical conormal, conformal-constraint and residual-lift identities. Finite checks do not prove a smooth PDE theorem, convergence of an approximation, arbitrary initial compatibility or quantum completion.",
    checks=checks,
    script_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
path.with_name("FOUNDATION_SMOOTH_2026-09-08_RESULT.json").write_text(
    json.dumps(result,indent=2)+"\n",encoding="utf-8")
print(json.dumps({k:result[k] for k in ["status","passed","total","scope"]}))
raise SystemExit(0 if result["status"] == "PASS" else 1)
