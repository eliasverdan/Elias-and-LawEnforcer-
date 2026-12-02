"""Exact finite algebra for new, explicitly conditional flavour restrictions.
Does not run a complete interacting graph regulator or fit empirical masses.
"""
from pathlib import Path
import json
import sympy as s

HERE=Path(__file__).resolve().parent
checks={}
def ck(name,condition):
    checks[name]=bool(condition)
    assert condition,name

# Species order short L, short R, long quark, long lepton.
edges={'q':(0,2),'u':(1,2),'d':(1,2),'ell':(0,3),'e':(1,3)}
def incidence(names):
    rows=[]
    for name in names:
        row=[0]*4;i,j=edges[name];row[i]=1;row[j]=-1;rows.append(row)
    return s.Matrix(rows) if rows else s.zeros(0,4)
all_i=incidence(edges)
no_e=incidence(['q','u','d','ell'])
no_lep=incidence(['q','u','d'])
ck('All_bridges_one_common_phase',4-all_i.rank()==1)
ck('Removing_e_bridge_no_phase_enhancement',4-no_e.rank()==1)
ck('Removing_both_lepton_bridges_two_components',4-no_lep.rank()==2)
short_axial=s.Matrix([[1,-1,0,0]])
ck('Short_L_R_still_locked_without_lepton_bridges',all(short_axial*v==s.zeros(1,1) for v in no_lep.nullspace()))

a,c,k,y=s.symbols('a c k y',positive=True)
F=s.diag(-a,0,a)
I=s.eye(3)
columns=s.Matrix.hstack(s.Matrix(list(I.diagonal())),s.Matrix(list(F.diagonal())),s.Matrix(list((F*F).diagonal())))
ck('F_squared_independent_of_I_and_F',s.simplify(columns.det())!=0)
ck('F_squared_even',(-F)*(-F)==F*F)
mass=s.diag(s.exp(-k*a),1,s.exp(k*a))
physical=(I+c*F*F).inv()*mass
G=s.simplify(physical[0,0]*physical[2,2]/physical[1,1]**2)
ck('Even_kinetics_changes_geometric_holdout',s.simplify(G-(1+c*a*a)**-2)==0)
ck('Geometric_holdout_linear_sensitivity',s.simplify(s.diff(G,c).subs(c,0)+2*a*a)==0)
x=s.symbols('x',real=True)
ck('One_loop_kinetic_Feynman_weight',s.integrate(x,(x,0,1))==s.Rational(1,2))
ck('One_loop_mass_Feynman_weight',s.integrate(1,(x,0,1))==1)
ck('Radial_Yukawa_generates_F_squared', (y*F).H*(y*F)==y*y*F*F)

# A real correlated Hermitian Yukawa is an explicit zero-mass counterexample.
# It is not asserted to be the sum of all 312 original coefficient channels.
g,M=s.symbols('g M',positive=True)
Yoff=s.Matrix([[0,g],[g,0]])
Mm=s.diag(0,M)
ck('Zero_mass_not_enough_with_offdiagonal_real_Yukawa',(Yoff*Mm*Yoff)[0,0]==g*g*M)
# The conjugate real directions of a fully complex Yukawa may cancel this
# mass pole: do not misreport a single diagram as a complete model result.
ck('Complex_pair_mass_cancellation_negative_control',Yoff*Mm*Yoff+(s.I*Yoff)*Mm*(s.I*Yoff)==s.zeros(2))

# Exact unbroken SU(2)_A x SU(2)_B forbids every matrix entry except 33.
pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
gens=[]
for t in pauli:
    z=s.zeros(3);z[:2,:2]=t/2;gens.append(z)
variables=s.symbols('m0:9');mat=s.Matrix(3,3,variables)
constraints=[]
for t in gens:
    constraints+=list(t*mat)+list(mat*t)
solution=s.linsolve(constraints,variables)
ck('Independent_SU2_factors_only_allow_33_mass',solution==s.FiniteSet((0,0,0,0,0,0,0,0,variables[8])))
ck('Mixed_gauge_squared_and_gravity_flavour_trace_zero',all(s.trace(t)==0 for t in gens))
Y=s.diag(0,0,y)
ck('Rank_one_YYdagY_is_rank_preserving',Y*Y.H*Y==y*y*Y)
ck('Rank_one_trace_covariant_is_rank_preserving',s.trace(Y.H*Y)*Y==y*y*Y)
ck('Rank_one_wavefunction_is_kernel_preserving',(Y.H*Y)[:2,:2]==s.zeros(2))
ck('Unbroken_SU2_generators_annihilate_rank_one',all(t*Y==s.zeros(3) and Y*t==s.zeros(3) for t in gens))
l1,l2,l3=s.symbols('l1 l2 l3',nonnegative=True)
q=l1+l2+l3;r=l1*l1+l2*l2+l3*l3
ck('Target_free_rank_one_penalty',s.expand(q*q-r)==2*(l1*l2+l1*l3+l2*l3))

# Actual one-family graph at p=0. Universal zero bulk masses are an admitted
# new reference. Keep the exact short/long source polarizations and theta=pi/2.
rt=s.sqrt(2)/2
PJ=s.Matrix([[0,0,1,0],[0,1,0,0],[1,0,0,0],[0,0,0,-1]])
PF0=s.Matrix([[1,0,0,0],[0,0,0,1],[0,0,1,0],[0,-1,0,0]])
rot=s.diag(s.Matrix([[rt,rt],[-rt,rt]]),s.Matrix([[rt,rt],[-rt,rt]]))
long_transfer=PF0*rot*PJ.T
NL=long_transfer[2:,:2];DL=long_transfer[2:,2:]
zz=s.zeros(2);ii=s.eye(2)
def zero_graph(bridge_e):
    B=s.diag(1,bridge_e)
    return s.BlockMatrix([[zz,zz,-ii,zz],[zz,NL,zz,DL],
                          [zz,B,ii,zz],[B,zz,zz,ii]]).as_explicit()
ck('Actual_source_domain_two_chiral_zero_solutions_at_Y_zero',8-zero_graph(0).rank()==2)
ck('Actual_source_domain_no_zero_after_nonzero_bridge',zero_graph(1).det()!=0)
pure_B=s.zeros(8,1);pure_B[1]=1
ck('Decoupled_short_R_is_actual_zero_solution',zero_graph(0)*pure_B==s.zeros(8,1))

out={'status':'PASS_EXACT_CONDITIONAL_FLAVOUR_ALGEBRA',
     'count':len(checks),'checks':checks,
     'conventions':{'dimreg':'d=4-2epsilon; pole coefficient 1/epsilon_bar',
       'real_scalar_Dirac_deltaZ':'-YdagY/(32*pi^2*epsilon_bar)',
       'new_symmetry':'global family symmetry, not a new gauged group',
       'scope':'Full-action restrictions and invariant vacuum required; no full graph loop sum or anomaly-line trivialization inferred'},
     'results':{'phase_dimensions_all_no_e_no_lepton':[1,1,2],
       'geometric_G_after_even_kinetic':str(G),
       'rank_one_predicted_light_masses':[0,0],
       'no_empirical_fit':True}}
(HERE/'FLAVOUR_QUANTUM_PROTECTION_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
