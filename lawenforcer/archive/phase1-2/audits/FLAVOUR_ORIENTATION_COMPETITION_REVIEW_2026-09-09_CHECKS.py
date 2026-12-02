"""Independent finite-dimensional checks; no full graph/anomaly claim."""
import json
from pathlib import Path
import sympy as s

checks = {}
def ck(name, value):
    checks[name] = bool(value)
    assert value, name

Y = s.zeros(3); Y[0,1] = 1
Q = Y*Y.H
ck('nilpotent_rank_one', Y.rank()==1 and Y*Y==s.zeros(3) and s.trace(Y)==0)
ck('normalized_bridge', s.trace(Q)==1 and s.trace(Q*Q)==1)
basis=[]
for i in range(3):
    for j in range(3):
        E=s.zeros(3); E[i,j]=1; basis.extend([E,s.I*E])
def quad(E):
    dq=s.trace(Y*E.H+E*Y.H)
    dQ=Y*E.H+E*Y.H
    # Coefficient of epsilon^2 at lambda=kappa=xi=s=1.
    return s.expand(dq*dq + 2*s.trace(E*E.H)+dq*dq
                    -s.trace(dQ*dQ)-2*s.trace(Q*E*E.H)
                    +s.trace(E)*s.conjugate(s.trace(E)))
H=s.zeros(18)
for i,E in enumerate(basis):
    for j,F in enumerate(basis):
        H[i,j]=s.simplify(quad(E+F)-quad(E)-quad(F))
ev=H.eigenvals()
ck('nilpotent_Hessian_symmetric', H==H.T)
ck('nilpotent_Hessian_rank11', H.rank()==11)
ck('nilpotent_seven_orbit_zeros', ev.get(s.Integer(0),0)==7)
ck('nilpotent_positive_normal_modes', all(e>0 for e in ev if e!=0))

e=[s.eye(3)[:,i] for i in range(3)]
charge=-e[0]+e[1]
allowed=[(i,j) for i in range(3) for j in range(3) if charge+e[i]-e[j]==s.zeros(3,1)]
ck('continuous_residual_only_seed', allowed==[(0,1)])
def discrete_allowed(N):
    # Continuous phi_a=phi_b leaves the 2x2 block and the c diagonal.
    continuous=[(i,j) for i in range(3) for j in range(3) if (i==2)==(j==2)]
    u=[-1,0,0]
    return [(i,j) for i,j in continuous if (1+u[i]-u[j])%N==0]
ck('Z2_negative_control', discrete_allowed(2)==[(0,1),(1,0)])
ck('Z3_local_rank_protection', discrete_allowed(3)==[(0,1)])
ck('Z4_local_rank_protection', discrete_allowed(4)==[(0,1)])

beta=s.symbols('beta', real=True)
u=s.Matrix([s.cos(beta),s.sin(beta),0]); v=s.Matrix([s.sin(beta),s.cos(beta),0])
P=u*u.T; R=v*v.T; C=s.eye(3)-P; D=s.eye(3)-R
tt=s.sin(2*beta)**2
ck('projector_overlap', s.trigsimp((u.T*v)[0]**2-tt)==0)
comm=C*D-D*C
ck('commutator_angle', s.trigsimp(s.trace(comm.H*comm)-2*tt*(1-tt))==0)
ck('geometric_bound_saturation', s.trigsimp(2*s.sin(beta)**2-(1-s.cos(2*beta)))==0)
ck('difference_projector_spectrum', s.simplify(s.trace((P-R)**2)-2*(1-tt))==0)
t,alpha,gamma=s.symbols('t alpha gamma', positive=True)
F=-2*gamma*t*(1-t)+alpha*(1-s.sqrt(1-t))
ck('interior_threshold', s.diff(F,t).subs(t,0)==alpha/2-2*gamma)
ck('strict_convexity_formula', s.simplify(s.diff(F,t,2)-4*gamma-alpha/(4*(1-t)**s.Rational(3,2)))==0)
weightB=s.symbols('weightB',positive=True)
disc=(alpha+weightB)**2-4*alpha*weightB*t
cost=(alpha+weightB-s.sqrt(disc))/2
ck('unequal_weight_first_derivative',s.simplify(s.diff(cost,t)-alpha*weightB/s.sqrt(disc))==0)
ck('unequal_weight_strict_convexity',s.simplify(s.diff(cost,t,2)-2*alpha**2*weightB**2/disc**s.Rational(3,2))==0)
ck('unequal_weight_interior_threshold',s.simplify(s.diff(cost-2*gamma*t*(1-t),t).subs(t,0)-(alpha*weightB/(alpha+weightB)-2*gamma))==0)
ck('equal_weight_recovered',s.simplify(cost.subs(weightB,alpha)-alpha*(1-s.sqrt(1-t)))==0)
c1,c2=s.symbols('c1 c2',real=True)
Fgen=c1*t+c2*t*t+alpha*(1-s.sqrt(1-t))
ck('general_allowed_angular_polynomial', s.simplify(s.diff(Fgen,t,2)-2*c2-alpha/(4*(1-t)**s.Rational(3,2)))==0)
ck('mixed_quartic_projector_identity', s.trigsimp(s.trace(C*D*C*D)-(1+tt**2))==0)
ck('mixed_bilinear_projector_identity', s.trigsimp(s.trace(C*D)-(1+tt))==0)
def discrete_pure_test(N):
    return ((N*N+3*N+2)*24)%(6*N)==0 and (2*24)%N==0
ck('conditional_24carrier_Z3_pure_anomaly_fails', not discrete_pure_test(3))
ck('conditional_24carrier_Z4_pure_arithmetic_passes', discrete_pure_test(4))
ck('conditional_Z6_pure_anomaly_fails',not discrete_pure_test(6))
ck('conditional_SU4_candidate_divisors_fail',all(not discrete_pure_test(N) for N in [3,6]))
out={'status':'PASS_BOUNDED_INDEPENDENT_ORIENTATION_REVIEW','count':len(checks),'checks':checks,
     'nilpotent_Hessian_eigenvalues':{str(k):int(v) for k,v in ev.items()},
     'scope':'Exact local algebra and geometry only; no full graph minimum or anomaly cancellation certificate.'}
Path(__file__).with_name('FLAVOUR_ORIENTATION_COMPETITION_REVIEW_2026-09-09_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
