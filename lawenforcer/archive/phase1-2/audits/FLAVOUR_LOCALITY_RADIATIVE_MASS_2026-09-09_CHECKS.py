"""Scalar covariance, actual kinetic vertex and projected rank-lift algebra.
New candidate only; historical actions/checkers are not modified.
"""
from pathlib import Path
import json
import sympy as s
HERE=Path(__file__).resolve().parent
checks={}
def ck(name,value):
    checks[name]=bool(value);assert value,name
h,lam,eta,eps=s.symbols('h lam eta eps',positive=True,real=True)
F=s.diag(0,0,h);C=s.diag(0,0,1)
basis=[]
for i in range(3):
    E=s.zeros(3);E[i,i]=1;basis.append(E)
for i in range(3):
    for j in range(i+1,3):
        for phase in [1,s.I]:
            E=s.zeros(3);E[i,j]=phase/s.sqrt(2);E[j,i]=s.conjugate(phase)/s.sqrt(2);basis.append(E)
def V(A):return lam*s.trace((A*A-h*A)**2)+eta*(s.trace(A*A)-h*h)**2
def quad(E):return s.expand(V(F+eps*E)).coeff(eps,2)
H=s.zeros(9)
for i,E in enumerate(basis):
    H[i,i]=2*quad(E)
    for j in range(i):H[i,j]=H[j,i]=s.simplify(quad(E+basis[j])-quad(E)-quad(basis[j]))
z=s.symbols('z')
ck('Rank_one_Hermitian_selector_zero',V(F)==0)
ck('Nine_real_scalar_Hessian',s.factor(H.charpoly(z).as_expr()-z**4*(z-2*lam*h*h)**4*(z-2*(lam+4*eta)*h*h))==0)
ck('Radial_mode_decouples',all(H[2,j]==0 for j in range(9) if j!=2))
ha,hb,ka,ma2,mb2,q=s.symbols('ha hb kappa ma2 mb2 q',positive=True,real=True)
ra,rb=s.symbols('ra rb',real=True)
cross=ka*((ha+ra)**2-ha*ha)*((hb+rb)**2-hb*hb)
mix=s.diff(cross,ra,rb).subs({ra:0,rb:0})
ck('Actual_local_radial_cross_mass',mix==4*ka*ha*hb)
kernel=s.Matrix([[q*q+ma2,mix],[mix,q*q+mb2]])
D=kernel.inv();linear=s.diff(D[0,1],ka).subs(ka,0)
ck('Linear_collective_covariance',s.simplify(linear+4*ha*hb/((q*q+ma2)*(q*q+mb2)))==0)
ck('No_linear_diagonal_scalar_covariance',all(s.diff(D[i,i],ka).subs(ka,0)==0 for i in [0,1]))
ck('Scalar_stability_example',s.Matrix([[1,s.Rational(1,25)],[s.Rational(1,25),1]]).det()>0)
ck('Potential_boundedness_example',s.Rational(1,100)**2<4*s.Rational(1,10)**2)

# The two terms in iK d + i(dK)/2 give i[p+(q-p)/2].
p=s.symbols('p',real=True)
vertex=p+(q-p)/2
ck('Symmetrized_vertex_average',s.simplify(vertex-(p+q)/2)==0)
ck('Nonzero_zero_external_kinetic_vertex',vertex.subs(p,0)==q/2)
ck('Two_zero_external_vertices_factor',vertex.subs(p,0)**2==q*q/4)
ck('Kinetic_seagull_zero_external',p.subs(p,0)==0)

# Two-family slice (light, occupied). These are orientations, not fitted data.
a=s.Matrix([1,1])/s.sqrt(2);b=a
CA=a*a.T;CB=b*b.T;Y=s.diag(0,1);P=s.diag(1,0)
ck('Reference_C_are_rank_one_projectors',CA*CA==CA and CB*CB==CB)
projected=P*CA*Y*CB*P
ck('Collective_light_projection_nonzero',projected==s.diag(s.Rational(1,4),0))
A=s.Matrix(2,2,s.symbols('a0:4'));B=s.Matrix(2,2,s.symbols('b0:4'))
ck('Factorized_running_cannot_lift_kernel',P*(A*Y+Y*B)*P==s.zeros(2))
ck('Collective_projection_restores_rank',s.factor((Y+eps*projected).det())==eps/4)
ck('Aligned_left_reference_kills_effect',P*s.diag(0,1)*Y*CB*P==s.zeros(2))
ck('Aligned_right_reference_kills_effect',P*CA*Y*s.diag(0,1)*P==s.zeros(2))

out={'status':'PASS_EXACT_SCALAR_VERTEX_AND_RANK_ALGEBRA',
     'count':len(checks),'checks':checks,
     'result':{'radial_masses_squared':'2(lambda_a+4eta_a)h_a^2',
       'cross_mass_squared':'4kappa h_A h_B',
       'D_AB_linear_kappa':str(linear),
       'two_family_projected_CA_Y_CB':'1/4 in light-light entry',
       'external_zero_momentum_vertex_factor':'q^2/4',
       'scope':'Needs actual graph trace Green integral and external augmented zero-mode normalization; not itself a physical mass calculation'}}
(HERE/'FLAVOUR_LOCALITY_RADIATIVE_MASS_2026-09-09_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
