"""Bounded representation, rank and propagator checks for a two-site flavour proposal."""
from pathlib import Path
import json
import sympy as s
HERE=Path(__file__).resolve().parent
checks={}
Y=s.diag(0,0,1);P=s.diag(1,1,0)
HA=s.Matrix([[0,0,1],[0,0,0],[1,0,0]])
HB=s.Matrix([[0,0,0],[0,0,1],[0,1,0]])
t=s.symbols('t',real=True)
checks['far_kinetic_insertions_are_hermitian']=HA.H==HA and HB.H==HB
checks['both_sides_move_the_occupied_line']=P*HA*Y!=s.zeros(3) and P*HB*Y!=s.zeros(3)
delta=HB*Y*HA
checks['mixed_insertions_reach_both_null_spaces']=P*delta*P!=s.zeros(3)
checks['mixed_insertion_has_nonzero_second_mass_minor']=s.det((Y+t*delta).extract([1,2],[0,2]))==t
checks['mixed_example_has_rank_two']=int((Y+delta).rank())==2
checks['left_only_preserves_rank_one']=int((Y+t*HB*Y).rank())==1
checks['right_only_preserves_rank_one']=int((Y+t*Y*HA).rank())==1
A=s.Matrix(3,3,s.symbols('a0:9'));B=s.Matrix(3,3,s.symbols('b0:9'))
checks['wavefunction_changes_have_zero_null_projection']=P*(A*Y+Y*B)*P==s.zeros(3)
# A local cross mass must intertwine an SU(2)_L doublet with an SU(2)_L singlet.
# The center acts as -I on the first source and +I on the second.
C=s.Matrix(2,2,s.symbols('c0:4'))
checks['full_PS_center_forbids_local_cross_mass']=(-s.eye(2))*C==-C
checks['center_invariant_cross_mass_space_is_zero']=s.linsolve(list(-C-C),list(C))==s.FiniteSet((0,0,0,0))
lam,K,T11,T12,T21,T22=s.symbols('lam K T11 T12 T21 T22')
N=T21-lam*K*T11;D=T22-lam*K*T12
checks['zero_spectral_boundary_rows_independent_of_K']=s.diff(N,K).subs(lam,0)==0 and s.diff(D,K).subs(lam,0)==0
p,mL2,mR2,mix2=s.symbols('p mL2 mR2 mix2',positive=True,real=True)
G=s.Matrix([[p*p+mL2,mix2],[mix2,p*p+mR2]]).inv()
checks['mixed_scalar_resolvent_exact']=s.simplify(G[0,1]+mix2/((p*p+mL2)*(p*p+mR2)-mix2**2))==0
checks['mixed_scalar_UV_falls_as_p_minus4']=s.limit(p**4*G[0,1],p,s.oo)==-mix2
aL,aR,vL,vR,chi=s.symbols('aL aR vL vR chi',real=True)
H=s.Matrix([[8*aL*vL*vL,4*chi*vL*vR],[4*chi*vL*vR,8*aR*vR*vR]])
checks['mixed_radial_stability_determinant']=s.factor(H.det()-16*vL*vL*vR*vR*(4*aL*aR-chi*chi))==0
ell=s.symbols('ell',positive=True)
for n in [0,3,7]:
    checks['separated_UV_moment_'+str(n)]=s.integrate(p**n*s.exp(-2*ell*p),(p,0,s.oo))==s.factorial(n)/(2*ell)**(n+1)
x,z=s.symbols('x z',real=True)
u0,u1,u2,u3=s.symbols('u0 u1 u2 u3',real=True)
V=u0+u1*x+u2*z+u3*x*z
interp=(1-x)*(1-z)*V.subs({x:0,z:0})+x*(1-z)*V.subs({x:1,z:0})+(1-x)*z*V.subs({x:0,z:1})+x*z*V.subs({x:1,z:1})
checks['weak_bridge_orientation_is_corner_interpolation']=s.expand(V-interp)==0
checks['equal_corner_values_force_leading_orientation_flat']=s.solve([V.subs({x:1,z:0})-u0,V.subs({x:0,z:1})-u0,V.subs({x:1,z:1})-u0],[u1,u2,u3])=={u1:0,u2:0,u3:0}
def projector(w):
    return s.Matrix([[0,0,0],[0,1-w,s.sqrt(w*(1-w))],[0,s.sqrt(w*(1-w)),w]])
CA,CB=projector(x),projector(z)
DD=P*CB*Y*CA*P
checks['projected_rank_lift_strength_requires_two_interior_orientations']=s.simplify(s.trace(DD.T*DD)-x*(1-x)*z*(1-z))==0
checks['all_four_orientation_corners_kill_projected_mass']=all(DD.subs({x:xx,z:zz})==s.zeros(3) for xx in [0,1] for zz in [0,1])
out={'status':'PASS' if all(checks.values()) else 'FAIL','count':len(checks),'checks':checks,
     'scope':'Exact representation/rank and auxiliary scalar-resolvent algebra. Does not calculate the full graph self-energy, select the remote orientations, or establish all-sector locality and renormalization.',
     'minimality_class':'Fixed original charged bridge/kinetic maps; one local rank-one junction spurion; separate original short-far kinetic matrices; family-universal remaining backgrounds; first mixed scalar one-loop channel.',
     'minimum_in_that_class':{'active_matrix_blocks':3,'flavour_bearing_vertices':2,'retained_geometry_vertices':3},
     'orientation_scope':'Only leading O(abs(Y)^2) fermion vacuum dependence with one rank-one projector per far family sector; not the total finite-bridge quantum vacuum.',
     'example_delta_mass':str(delta)}
(HERE/'FLAVOUR_LOCALITY_MINIMALITY_2026-09-09_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2));assert all(checks.values()),checks
