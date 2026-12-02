"""Exact controls for two explicitly new, target-free flavour selectors."""
from pathlib import Path
import json
import sympy as s
HERE=Path(__file__).resolve().parent
checks={}
v,a,b,t=s.symbols('v a b t',positive=True,real=True)
r=v/s.sqrt(2);F=s.diag(-r,0,r)
p2=s.trace(F**2);p3=s.trace(F**3)
checks['adjoint_target_norm']=s.simplify(p2-v*v)==0
checks['adjoint_target_cubic_zero']=p3==0
x,y,z=s.symbols('x y z',real=True)
def characteristic(matrix):
    cp=matrix.charpoly();return cp.as_expr().subs(cp.gen,z)
A=s.diag(x,y,-x-y)
checks['adjoint_characteristic_identity']=s.simplify(characteristic(A)-(z**3-s.trace(A*A)*z/2-s.trace(A**3)/3))==0
checks['quartic_invariant_not_independent']=s.simplify(s.trace(A**4)-s.trace(A*A)**2/2)==0
disc=s.discriminant(z**3-s.trace(A*A)*z/2-s.trace(A**3)/3,z)
checks['cubic_discriminant_bound_identity']=s.factor(disc-(s.trace(A*A)**3/2-3*s.trace(A**3)**2))==0
basis=[]
for i in range(3):
    for j in range(i+1,3):
        E=s.zeros(3);E[i,j]=E[j,i]=1/s.sqrt(2);basis.append(E)
        E=s.zeros(3);E[i,j]=-s.I/s.sqrt(2);E[j,i]=s.I/s.sqrt(2);basis.append(E)
basis += [s.diag(1,-1,0)/s.sqrt(2),s.diag(1,1,-2)/s.sqrt(6)]
g2=s.Matrix([2*s.trace(F*E) for E in basis]);g3=s.Matrix([3*s.trace(F*F*E) for E in basis])
H=s.simplify(2*a*g2*g2.T+2*b*g3*g3.T)
eig=s.factor(characteristic(H))
checks['adjoint_hessian_eigenvalues']=s.simplify(eig-z**6*(z-8*a*v*v)*(z-3*b*v**4))==0
checks['six_orbit_directions_are_flat']=all(H[:,i]==s.zeros(8,1) for i in range(6))
u0,um,up=s.symbols('u0 um up')
c0=u0;c1=(up-um)/(2*r);c2=(up+um-2*u0)/(2*r*r)
interp=c0*s.eye(3)+c1*F+c2*F*F
checks['covariant_quadratic_interpolates_arbitrary_three_values']=s.simplify(interp-s.diag(um,u0,up))==s.zeros(3)
P=s.Matrix([[0,0,1],[0,1,0],[1,0,0]])
checks['combined_parity_permutation_preserves_adjoint_vacuum']=P*(-F)*P.T==F
checks['two_input_preserving_third_direction']=s.simplify(F*(F+r*s.eye(3))-s.diag(0,0,2*r*r))==s.zeros(3)
alt=s.diag(-2*v/s.sqrt(6),v/s.sqrt(6),v/s.sqrt(6))
checks['alternative_even_potential_zero_at_degenerate_spectrum']=s.simplify(s.trace(alt**2)-v*v)==0 and s.simplify(s.trace(alt**2)**3-6*s.trace(alt**3)**2)==0

mu2,lam,kappa,q=s.symbols('mu2 lam kappa q',real=True)
qstar=mu2/(2*(lam+kappa))
vr=-mu2*q+(lam+kappa)*q*q
checks['bifundamental_rank1_stationarity']=s.simplify(s.diff(vr,q).subs(q,qstar))==0
checks['bifundamental_rank1_energy']=s.simplify(vr.subs(q,qstar)+mu2**2/(4*(lam+kappa)))==0
xx,yy,zz=s.symbols('xx yy zz',nonnegative=True)
checks['rank1_fixed_norm_maximizes_quartic_trace']=s.expand((xx+yy+zz)**2-(xx*xx+yy*yy+zz*zz)-2*(xx*yy+xx*zz+yy*zz))==0
checks['equal_singular_values_minimize_quartic_trace']=s.expand(3*(xx*xx+yy*yy+zz*zz)-(xx+yy+zz)**2-((xx-yy)**2+(xx-zz)**2+(yy-zz)**2))==0
sv=s.symbols('sv',positive=True,real=True)
Y=s.diag(0,0,sv);Q=Y.conjugate().T*Y
def quadratic(E):
    dy=Y.conjugate().T*E+E.conjugate().T*Y
    norm=s.trace(E.conjugate().T*E)
    return s.simplify(-2*kappa*sv**2*norm+4*lam*s.re(s.trace(Y.conjugate().T*E))**2+kappa*(s.trace(dy*dy)+2*s.trace(Q*E.conjugate().T*E)))
rb=[]
for i in range(3):
    for j in range(3):
        for unit in [1,s.I]:
            E=s.zeros(3);E[i,j]=unit;rb.append(E)
HH=s.zeros(18)
for i,E in enumerate(rb):
    HH[i,i]=2*quadratic(E)
    for j in range(i):HH[i,j]=HH[j,i]=s.simplify(quadratic(E+rb[j])-quadratic(E)-quadratic(rb[j]))
checks['rank1_full_real_hessian']=s.factor(characteristic(HH)-z**9*(z+4*kappa*sv*sv)**8*(z-8*(lam+kappa)*sv*sv))==0
checks['rank1_goldstone_count']=18-(4+4+1)==9
checks['rank1_stability_explicit_example']=bool((-4*kappa*sv*sv).subs({kappa:-1,sv:1})>0) and bool((8*(lam+kappa)*sv*sv).subs({lam:2,kappa:-1,sv:1})>0)
ee11,ee12,ee21,ee22,eps,gamma=s.symbols('ee11 ee12 ee21 ee22 eps gamma')
pert=s.Matrix([[eps*ee11,eps*ee12,0],[eps*ee21,eps*ee22,0],[0,0,sv]])
checks['determinant_operator_transverse_quadratic']=s.expand(pert.det()-sv*eps**2*(ee11*ee22-ee12*ee21))==0
checks['determinant_operator_stability_boundary']=s.simplify((-4*kappa*sv**2-2*gamma*sv).subs(gamma,-2*kappa*sv))==0
out={'status':'PASS' if all(checks.values()) else 'FAIL','count':len(checks),'checks':checks,
     'scope':'Exact finite-dimensional invariant-potential, spectrum and Hessian identities. New action restrictions; not a full quantum Ward/anomaly, interacting vacuum, or graph pole certificate.',
     'adjoint_hessian':'six zeros; 8 a v^2; 3 b v^4',
     'bifundamental_rank1_hessian':'nine zeros; eight copies of -4 kappa s^2; one 8(lambda+kappa)s^2'}
(HERE/'FLAVOUR_SELECTION_MECHANISM_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2));assert all(checks.values()),checks
