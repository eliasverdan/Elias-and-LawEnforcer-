"""Exact algebra for the selected classical action, not continuum/QME tests."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent
checks = []


def check(name, passed, detail=None):
    checks.append({'name': name, 'passed': bool(passed), 'detail': detail})


# Jordan trace/radion Legendre inversion, including the gravitational trace.
for M2, b, ktrace, vb in [(Q(6), Q(2), Q(3), Q(-2)),
                         (Q(5), Q(1, 3), Q(-1), Q(7, 4)),
                         (Q(2), Q(5, 2), Q(0), Q(3))]:
    F, Fb = M2*b, M2
    Delta = 3*Fb**2/(2*F)
    pi = -F*ktrace-3*Fb*vb/2
    pb = -Fb*ktrace
    shifted = pb-Fb*pi/F
    v_recovered = shifted/Delta
    k_recovered = -pi/F-3*Fb*v_recovered/(2*F)
    lag = -F*ktrace**2/3-Fb*ktrace*vb
    ham_direct = 2*pi*ktrace/3+pb*vb-lag
    ham_inverse = -pi**2/(3*F)+shifted**2/(2*Delta)
    label = f'M2={M2},b={b}'
    check('nondegenerate scalar Schur block '+label, Delta > 0)
    check('exact velocity inversion '+label, (v_recovered, k_recovered) == (vb, ktrace))
    check('exact Legendre Hamiltonian '+label, ham_direct == ham_inverse)
    GEbb = M2*Delta/F
    check('Jordan/Einstein scalar metric '+label, GEbb == 3*M2/(2*b*b))

# Warped scalar metric dr^2+f(r)^2 dc^2, f'/f=-1/(2 alpha).
# Direct Christoffel/Riemann computation in a four-dimensional slice.
n = 4
alpha, f2 = Q(3), Q(4)
g = [[Q(0) for _ in range(n)] for _ in range(n)]
for i in range(n):
    g[i][i] = Q(1) if i == 0 else f2
Gamma = [[[Q(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
deriv = [[[[Q(0) for _ in range(n)] for _ in range(n)] for _ in range(n)] for _ in range(n)]
for a in range(1, n):
    Gamma[0][a][a] = f2/(2*alpha)
    Gamma[a][0][a] = Gamma[a][a][0] = -1/(2*alpha)
    deriv[0][0][a][a] = -f2/(2*alpha**2)
kappa = -1/(4*alpha**2)
curv = {}
identities = []
for i in range(n):
    for j in range(n):
        for k in range(n):
            for l in range(n):
                value = deriv[k][i][l][j]-deriv[l][i][k][j]
                value += sum(Gamma[i][k][m]*Gamma[m][l][j]-Gamma[i][l][m]*Gamma[m][k][j] for m in range(n))
                expected = kappa*((g[l][j] if i == k else 0)-(g[k][j] if i == l else 0))
                curv[i,j,k,l] = value
                identities.append(value == expected)
check('all 256 warped-target Riemann components', all(identities), {'components': len(identities), 'sectional_curvature': str(kappa)})
ricci = [[sum(curv[i,j,i,l] for i in range(n)) for l in range(n)] for j in range(n)]
check('contracted target Ricci tensor', all(ricci[i][j] == (n-1)*kappa*g[i][j] for i in range(n) for j in range(n)))
scalar = sum(ricci[i][i]/g[i][i] for i in range(n))
check('contracted target scalar curvature', scalar == n*(n-1)*kappa)
# Christoffels are dimension-independent; the written proof extends to all 313 coordinates.
check('negative tangential and radial sectional curvatures', curv[0,1,0,1]/g[1][1] == kappa and curv[1,2,1,2]/g[2][2] == kappa)

# Truncated rational series around b=1 for finite source-jet matching.
ORDER = 5


def mul(a, b):
    out = [Q(0)]*ORDER
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i+j < ORDER:
                out[i+j] += x*y
    return out


def add(a, b):
    return [x+y for x, y in zip(a, b)]


def scale(c, a):
    return [c*x for x in a]


one = [Q(1),Q(0),Q(0),Q(0),Q(0)]
b2 = [Q(1),Q(2),Q(1),Q(0),Q(0)]
invb2 = [Q(1),Q(-2),Q(3),Q(-4),Q(5)]
invb4 = [Q(1),Q(-4),Q(10),Q(-20),Q(35)]
logb = [Q(0),Q(1),Q(-1,2),Q(1,3),Q(-1,4)]
rho, a2, mr2 = Q(7), Q(9), Q(5)
U_ref = add(scale(rho, one), scale(a2*mr2/2, mul(logb, logb)))
source = [Q(-7),Q(3),Q(-5,2),Q(11,6),Q(-13,24)]
counter = [-source[0],-source[1],-source[2],Q(0),Q(0)]
V_total = add(mul(b2, U_ref), add(source, counter))
U_total = mul(invb2, V_total)
check('finite source energy value/tadpole matching', U_total[0] == rho and U_total[1] == 0)
check('finite source energy mass matching', 2*U_total[2]/a2 == mr2)
barrier = mul([Q(0),Q(0),Q(0),Q(0),Q(1)], invb4)
check('positive barrier has zero quadratic and cubic jets', barrier[:4] == [Q(0)]*4 and barrier[4] == 1)
check('Einstein stationary condition at nonzero density', V_total[1]-2*V_total[0] == 0)

# Canonical scalar momentum shift induced by the fermion connection.
# Verify the matrix part of the current algebra and curvature sign at a noncommuting point.
def mm(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]


def minus(a,b):
    return [[x-y for x,y in zip(r,s)] for r,s in zip(a,b)]


J12 = [[Q(0),Q(-1),Q(0)],[Q(1),Q(0),Q(0)],[Q(0),Q(0),Q(0)]]
J23 = [[Q(0),Q(0),Q(0)],[Q(0),Q(0),Q(-1)],[Q(0),Q(1),Q(0)]]
commutator = minus(mm(J12,J23),mm(J23,J12))
check('noncommuting fermion current curvature witness', commutator == [[0,0,1],[0,0,0],[-1,0,0]])

# Trace identities of the curved radion/coefficient scalar Hessian.
dim = 4
eye = [[Q(int(i==j)) for j in range(dim)] for i in range(dim)]
vel = [[Q(1),Q(2),Q(0),Q(-1)],[Q(0),Q(1),Q(3),Q(2)]]
S = [[sum(v[i]*v[j] for v in vel) for j in range(dim)] for i in range(dim)]
trace = lambda a: sum(a[i][i] for i in range(len(a)))
mat_scale = lambda q,a: [[q*x for x in r] for r in a]
T = trace(S)
mass = [[Q(1),Q(2),Q(0),Q(0)],[Q(2),Q(5),Q(-1),Q(0)],
        [Q(0),Q(-1),Q(3),Q(1)],[Q(0),Q(0),Q(1),Q(4)]]
kin = minus(mat_scale(T,eye),S)
E = minus(mass,mat_scale(kappa,kin))
check('scalar Hessian trace', trace(E) == trace(mass)-kappa*(dim-1)*T)
expected_e2 = trace(mm(mass,mass))-2*kappa*(T*trace(mass)-trace(mm(mass,S)))+kappa*kappa*((dim-2)*T*T+trace(mm(S,S)))
check('scalar squared Hessian trace', trace(mm(E,E)) == expected_e2)
omega_trace = Q(0)
for u in vel:
    for v in vel:
        omega = [[kappa*(u[i]*v[j]-v[i]*u[j]) for j in range(dim)] for i in range(dim)]
        omega_trace += trace(mm(omega,omega))
check('target-connection squared trace', omega_trace == 2*kappa*kappa*(trace(mm(S,S))-T*T))
pure = trace(mm(mat_scale(kappa,kin),mat_scale(kappa,kin)))/2+omega_trace/12
check('quartic-gradient heat combination', pure == kappa*kappa*(Q(3*dim-7,6)*T*T+Q(2,3)*trace(mm(S,S))))

# Explicit positive Schur reconstruction for a radial mode coupled to two heavy amplitudes.
heavy = [Q(2), Q(3)]
mixed = [Q(2), Q(-1)]
schur = Q(5)
bare = schur+sum(v*v/h for v,h in zip(mixed,heavy))
check('mixed static Hessian Schur complement', bare-sum(v*v/h for v,h in zip(mixed,heavy)) == schur and all(h>0 for h in heavy))
for r, u, v in [(Q(1),Q(2),Q(-3)),(Q(-2),Q(5,2),Q(1))]:
    direct = bare*r*r+2*r*(mixed[0]*u+mixed[1]*v)+heavy[0]*u*u+heavy[1]*v*v
    squares = schur*r*r+heavy[0]*(u+mixed[0]*r/heavy[0])**2+heavy[1]*(v+mixed[1]*r/heavy[1])**2
    check('mixed Hessian completing-square witness '+str(r), direct == squares and direct > 0)

result = {'scope': 'Exact algebraic witnesses; continuum boundary/domain, constraint and vacuum claims require the written proofs and premises.',
          'passed': sum(c['passed'] for c in checks), 'total':len(checks),
          'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), 'checks':checks}
(HERE/'FOUNDATION_ACTION_2026-09-07_RESULT.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps({k:result[k] for k in ['passed','total','script_sha256']}))
if result['passed'] != result['total']:
    raise SystemExit(1)
