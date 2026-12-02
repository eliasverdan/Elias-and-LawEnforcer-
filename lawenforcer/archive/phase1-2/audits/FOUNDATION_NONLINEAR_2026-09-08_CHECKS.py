"""Exact finite identities for the nonlinear continuation; no PDE certification."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json
HERE=Path(__file__).resolve().parent
checks=[]
def check(name,value):
    checks.append(dict(name=name,passed=bool(value)))
def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Q(0))
def add(a,b):
    d=dict(a)
    for k,v in b.items():
        d[k]=d.get(k,Q(0))+v
    return {k:v for k,v in d.items() if v}
def scale(c,a):
    return {k:c*v for k,v in a.items() if c*v}
def wedge(a,b):
    out={}
    for I,x in a.items():
        for J,y in b.items():
            if I&J:
                continue
            inversions=sum(1 for i in range(8) for j in range(8)
                           if I&(1<<i) and J&(1<<j) and i>j)
            K=I|J
            out[K]=out.get(K,Q(0))+(-1)**inversions*x*y
    return {k:v for k,v in out.items() if v}
one={0:Q(1)}
theta=[{1<<i:Q(1)} for i in range(4)]

# Exact finite-odd body/tangent structure for representative analytic nonlinearities.
even=add(scale(Q(2),wedge(theta[0],theta[1])),
         scale(Q(3),wedge(theta[2],theta[3])))
odd=add(theta[0],scale(Q(2),theta[2]))
nil3=wedge(wedge(even,even),even)
check("four-generator even augmentation cubes to zero",not nil3)
inverse=add(add(one,scale(-1,even)),wedge(even,even))
check("finite even inverse right",wedge(add(one,even),inverse)==one)
check("finite even inverse left",wedge(inverse,add(one,even))==one)
product=wedge(add(one,even),odd)
check("odd degree one uses body coefficient only",
      {k:v for k,v in product.items() if k.bit_count()==1}==odd)
check("odd degree three uses lower degree even field",
      {k:v for k,v in product.items() if k.bit_count()==3}==wedge(even,odd))
check("highest unknown odd coefficient times positive even vanishes",
      not wedge(even,wedge(wedge(theta[0],theta[1]),theta[2])))
psi2=add(wedge(theta[0],theta[1]),wedge(theta[2],theta[3]))
boson3=add(add(one,scale(3,even)),scale(3,wedge(even,even)))
direct=wedge(wedge(add(one,even),add(one,even)),add(one,even))
check("analytic even nonlinearity terminates exactly",direct==boson3)
check("nonzero fermion degree-two source is lower-degree data",bool(psi2))
check("all fermion pair degrees are positive and even",
      all(k.bit_count() in (2,4) for k in psi2))

# Endpoint product rule and transported current-map linearization in noncommuting matrices.
def M(a): return [[Q(x) for x in row] for row in a]
def plus(a,b): return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]
def neg(a): return [[-x for x in r] for r in a]
def mul(a,b): return [[sum((a[i][k]*b[k][j] for k in range(len(b))),Q(0))
                       for j in range(len(b[0]))] for i in range(len(a))]
def scalar(c,a): return [[c*x for x in r] for r in a]
def comm(a,b): return plus(mul(a,b),neg(mul(b,a)))
I=M([[1,0],[0,1]])
xi=M([[0,2],[-2,0]])
B=M([[2,0],[0,5]])
eta=M([[1,2],[3,4]])
deta=M([[2,1],[-1,3]])
p=neg(mul(B,eta))
dp=neg(plus(comm(xi,mul(B,eta)),mul(B,deta)))
transported=plus(dp,neg(comm(xi,p)))
check("covariant current variation cancels frame derivative",
      transported==neg(mul(B,deta)))
check("frame derivative in ordinary current is nonzero",comm(xi,mul(B,eta))!=M([[0,0],[0,0]]))
X=M([[1,0],[0,2]])
dX=M([[0,1],[1,0]])
v=M([[2],[3]])
dv=M([[4],[-1]])
derivative=plus(mul(dX,v),mul(X,dv))
check("moving trace product rule retains source derivative",
      derivative!=mul(X,dv) and derivative==M([[7],[0]]))

# Unit-gauge longitudinal boundary layer scaling (exact model amplitudes).
for n in (1,2,8,32):
    curl_div=Q(0)
    boundary=Q(n*n)
    H1_seminorm=Q(2*n*n*n)
    check("longitudinal trace cannot control bulk H1 at frequency "+str(n),
          curl_div==0 and H1_seminorm/boundary==2*n)

# Matter-assisted nonlinear Einstein constraints: three gradient directions and one energy direction.
for sine,cosine in [(Q(0),Q(1)),(Q(3,5),Q(4,5)),(Q(5,13),Q(12,13))]:
    A=Q(2)
    gradients=[]
    for j in range(3):
        e=[Q(0)]*7
        e[2*j]=-A*sine
        e[2*j+1]=A*cosine
        gradients.append(e)
    gram=[[dot(a,b) for b in gradients] for a in gradients]
    check("three everywhere-independent coefficient gradients "+str(sine),
          gram==[[A*A*Q(i==j) for j in range(3)] for i in range(3)])
    s=[Q(1),Q(-2),Q(3)]
    velocity=[sum((s[j]*gradients[j][i]/(A*A) for j in range(3)),Q(0))
              for i in range(7)]
    check("coefficient velocities solve momentum constraints "+str(sine),
          [dot(e,velocity) for e in gradients]==s)
    seventh=[Q(0)]*6+[Q(5)]
    check("seventh velocity changes energy without changing momentum "+str(sine),
          all(dot(e,seventh)==0 for e in gradients)
          and dot(seventh,seventh)==25)

# The exact colour pair and null gauge invariant, with squared flux amplitudes.
Te=[Q(1),Q(1),Q(-2)]
Tm=[Q(1),Q(-1),Q(0)]
check("electric Cartan is traceless",sum(Te)==0)
check("magnetic Cartan is traceless",sum(Tm)==0)
check("orthogonal commuting colour Cartans",dot(Te,Tm)==0)
check("magnetic integer cocharacter",all(x.denominator==1 for x in Tm))
check("equal trace electric and magnetic invariants",
      Q(1)*dot(Te,Te)==Q(3)*dot(Tm,Tm)==6)
check("colour Pontryagin cross character vanishes",dot(Te,Tm)==0)
rho=Q(7)
pressures=[-rho,rho,rho]
check("balanced colour stress is traceless",-rho+sum(pressures)==0)
check("balanced colour stress is nonzero and anisotropic",rho>0 and pressures[0]!=pressures[1])

# Exact Bianchi-I constraint propagation for stress diag(rho,-rho,rho,rho).
for H in [[Q(1),Q(1),Q(1)],[Q(2),Q(3),Q(5)],[Q(-1,3),Q(2),Q(4)]]:
    mass2=Q(3)
    rho=Q(7)
    total=sum(H)
    S=H[0]*H[1]+H[0]*H[2]+H[1]*H[2]
    C=S-rho/mass2
    dH=[-rho/mass2-total*H[0],
         rho/mass2-total*H[1],
         rho/mass2-total*H[2]]
    drho=-2*(H[1]+H[2])*rho
    dC=sum(dH[i]*(total-H[i]) for i in range(3))-drho/mass2
    check("Bianchi-I Hamiltonian constraint propagates "+str(H),
          dC==-2*total*C)
check("explicit expanding constraint point",3*Q(1)**2==Q(9)/Q(3))

# Cauchy derivative-width bound for representative monomials; proof remains analytic Cauchy formula.
for n in (1,2,5,12):
    s,sp=Q(3,2),Q(1)
    check("analytic derivative-width diagnostic "+str(n),
          n*sp**(n-1)<=s**n/(s-sp))

result=dict(status="PASS" if all(c["passed"] for c in checks) else "FAIL",
            passed=sum(c["passed"] for c in checks),total=len(checks),
            scope="Exact finite Grassmann, matrix, constraint, colour-flux and Bianchi-I identities; analytic diagnostics do not certify a PDE theorem or a smooth-data limit.",
            checks=checks,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(HERE/"FOUNDATION_NONLINEAR_2026-09-08_RESULT.json").write_text(
    json.dumps(result,indent=2)+"\n",encoding="utf-8")
print(json.dumps({k:result[k] for k in ("status","passed","total","scope")}))
raise SystemExit(0 if result["status"]=="PASS" else 1)
