"""Registered exact representation and local-operator transcription.

Uses exact SymPy matrices. Reuses, without rerunning, the separately registered
physical spectrum/vacuum witness. Does not calculate graph beta functions.
"""
from pathlib import Path
import argparse, hashlib, json, sys
from datetime import datetime, timezone
sys.dont_write_bytecode=True
parser=argparse.ArgumentParser();parser.add_argument('--deps');args=parser.parse_args()
if args.deps:sys.path.insert(0,args.deps)
import sympy as s
HERE=Path(__file__).resolve().parent;PFX='PARENT_OPERATOR_RESTRICTION_2026-09-09'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
protected=[PFX+'_REGISTRATION.md','GATE761A_SYNTHETIC_VALIDATION_CARD.json',
           'GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json',
           'SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESIDUAL_REGISTRATION.md',
           'SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESIDUAL_CHECKS.py',
           'SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESIDUAL_RESULT.json']
before={n:sha(HERE/n) for n in protected};checks={}
def check(n,ok):
    checks[n]=bool(ok)
    if not ok:raise AssertionError(n)
def zero(a):return all(s.simplify(x)==0 for x in a)
def comm(a,b):return a*b-b*a
def kron(a,b):return s.kronecker_product(a,b)
I2,I4,I16=s.eye(2),s.eye(4),s.eye(16)
pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
z2=s.zeros(2)
def block(a,b,c,d):return a.row_join(b).col_join(c.row_join(d))
gamma=[block(z2,-s.I*p,s.I*p,z2) for p in pauli]
gamma += [block(z2,I2,I2,z2),s.diag(1,1,-1,-1)]
spin5=[s.I*gamma[a]*gamma[b]/2 for a in range(5) for b in range(a+1,5)]
spin4=[s.I*gamma[a]*gamma[b]/2 for a in range(4) for b in range(a+1,4)]
check('exact_Clifford_five_generators',all(zero(gamma[a]*gamma[b]+gamma[b]*gamma[a]-(2*I4 if a==b else s.zeros(4)))
                                             for a in range(5) for b in range(5)))
check('spin_generators_Hermitian_traceless',all(zero(t-t.H) and s.trace(t)==0 for t in spin5))
def unit(n,i,j):
    a=s.zeros(n);a[i,j]=1;return a
su4=[]
for i in range(4):
    for j in range(i+1,4):
        su4 += [(unit(4,i,j)+unit(4,j,i))/2,(-s.I*unit(4,i,j)+s.I*unit(4,j,i))/2]
su4 += [s.diag(1,-1,0,0),s.diag(0,1,-1,0),s.diag(0,0,1,-1)]
colour=[]
for i,j in [(0,1),(0,2),(1,2)]:
    colour += [(unit(4,i,j)+unit(4,j,i))/2,(-s.I*unit(4,i,j)+s.I*unit(4,j,i))/2]
colour += [s.diag(1,-1,0,0)/2,s.diag(1,1,-2,0)/(2*s.sqrt(3))]
X4=s.diag(1,1,1,-3)
SL=[block(p/2,z2,z2,z2) for p in pauli]
SR=[block(z2,z2,z2,p/2) for p in pauli]
Hgen=[kron(t,I4) for t in su4]+[kron(I4,t) for t in spin5]
Kgen=[kron(t,I4) for t in colour]+[kron(X4,I4)]+[kron(I4,t) for t in SL+SR]
Y=kron(X4,I4)/6+kron(I4,SR[2])
Ggen=[kron(t,I4) for t in colour]+[kron(I4,t) for t in SL]+[Y]
shortgen=[kron(t,I4) for t in su4]+[kron(I4,t) for t in spin4]
longgen=[kron(t,I4) for t in colour]+[kron(X4,I4)]+[kron(I4,t) for t in spin5]

# Canonical long order is colour/lepton index then Spin(5) spinor index.
# Short order is left8 followed by right8, each colour/lepton then weak index.
T0=s.zeros(16)
for ch in range(2):
    for a in range(4):
        for b in range(2):T0[8*ch+2*a+b,4*a+2*ch+b]=1
check('canonical_parent_regrouping_is_unitary',T0*T0.T==I16 and T0.T*T0==I16)
check('canonical_map_intertwines_full_H_core',all(zero((T0*t*T0.T)*T0-T0*t) for t in Hgen))
check('short_spin4_has_two_eight_dimensional_blocks',all(zero((T0*t*T0.T)[:8,8:]) and zero((T0*t*T0.T)[8:,:8])
                                                        for t in shortgen))
check('long_group_has_quark12_lepton4_blocks',all(zero(t[:12,12:]) and zero(t[12:,:12]) for t in longgen))

kernel_H=[(a,b) for a in range(4) for b in range(2) if s.I**a*(-1)**b==1]
check('faithful_H_central_kernel_is_diagonal_Z2',kernel_H==[(0,0),(2,1)])
z=(1+s.I*s.sqrt(3))/2;omega=(-1+s.I*s.sqrt(3))/2
embedded_su4=s.diag(z*omega,z*omega,z*omega,z**-3).applyfunc(s.simplify)
check('long_Z6_generator_maps_to_diagonal_H_kernel',embedded_su4==-I4 and kron(embedded_su4,-I4)==I16)
check('long_cover_generator_has_order_six',s.simplify(z**6)==1 and all(s.simplify(z**n)!=1 for n in range(1,6)))
check('short_diagonal_Z2_maps_to_H_kernel',kron(-I4,s.diag(-1,-1,-1,-1))==I16)

# Exact commutants: each simultaneous Cartan weight is distinct, so a
# commuting matrix is diagonal. Nonzero root entries equate its diagonal
# values within each generator-connected component. This avoids float ranks.
def commutant_components(gens,cartans):
    weights=[tuple(t[i,i] for t in cartans) for i in range(16)]
    assert len(set(weights))==16
    adjacency=[set() for _ in range(16)]
    for t in gens:
        for i in range(16):
            for j in range(16):
                if i!=j and t[i,j]!=0:adjacency[i].add(j);adjacency[j].add(i)
    unseen=set(range(16));parts=[]
    while unseen:
        todo=[min(unseen)];part=set()
        while todo:
            i=todo.pop()
            if i in part:continue
            part.add(i);todo.extend(adjacency[i]-part)
        unseen-=part;parts.append(sorted(part))
    return parts
Hcart=[kron(t,I4) for t in su4[-3:]]+[kron(I4,SL[2]),kron(I4,SR[2])]
Kcart=[kron(t,I4) for t in colour[-2:]]+[kron(X4,I4),kron(I4,SL[2]),kron(I4,SR[2])]
Gcart=[kron(t,I4) for t in colour[-2:]]+[kron(I4,SL[2]),Y]
parts={name:commutant_components(gens,cart) for name,gens,cart in [('H',Hgen,Hcart),('K',Kgen,Kcart),('G',Ggen,Gcart)]}
check('exact_H_commutant_dimension_one',len(parts['H'])==1)
check('exact_K_commutant_dimension_four',sorted(map(len,parts['K']))==[2,2,6,6])
check('exact_G_commutant_dimension_six',sorted(map(len,parts['G']))==[1,1,2,3,3,6])

Pplus=kron(I4,(I4+gamma[4])/2);Pminus=I16-Pplus
PiS=block(Pplus,s.zeros(16),s.zeros(16),Pminus)
PiL=block(Pminus,s.zeros(16),s.zeros(16),Pplus)
broken=kron(I4,s.I*gamma[3]*gamma[4]/2)
obstruction=comm(PiS,kron(I2,broken))
check('opposite_source_chirality_projectors_are_complementary',PiS*PiS==PiS and PiL*PiL==PiL and PiS+PiL==s.eye(32))
check('source_projection_commutes_with_actual_K',all(zero(comm(PiS,kron(I2,t))) for t in Kgen))
check('source_projection_does_not_commute_with_parent_H',not zero(obstruction))

C3=sum((kron(t,I4)**2 for t in colour),s.zeros(16))
C2=sum((kron(I4,t)**2 for t in SL),s.zeros(16))
C=s.Rational(3,4)*C3;W=s.Rational(4,3)*C2
projectors={
    'q':C*W,
    'ell':(I16-C)*W,
    'u':C*(I16-W)*(3*Y**2-I16/3),
    'd':C*(I16-W)*(4*I16/3-3*Y**2),
    'e':(I16-C)*(I16-W)*Y**2,
    'N':(I16-C)*(I16-W)*(I16-Y**2),
}
projectors={n:p.applyfunc(s.simplify) for n,p in projectors.items()}
ranks={n:int(s.trace(p)) for n,p in projectors.items()}
check('six_local_projectors_are_orthogonal_idempotents',all(p*p==p and p.H==p for p in projectors.values())
      and all(zero(p*q) for n,p in projectors.items() for m,q in projectors.items() if n!=m))
check('six_local_projectors_are_complete_with_physical_ranks',sum(projectors.values(),s.zeros(16))==I16
      and ranks==dict(q=6,ell=2,u=3,d=3,e=1,N=1))
check('all_local_projectors_commute_with_G',all(zero(comm(p,t)) for p in projectors.values() for t in Ggen))
Pu=projectors['u'];Delta=T0*Pu
check('up_projector_breaks_H_and_K_but_is_G_equivariant',
      any(not zero(comm(Pu,t)) for t in Hgen) and any(not zero(comm(Pu,t)) for t in Kgen)
      and all(zero((T0*t*T0.T)*Delta-Delta*t) for t in Ggen))
check('up_bridge_operator_is_independent_of_universal_core',Pu!=s.trace(Pu)*I16/16)

# Finite G representative witness for sigma dressing; all-generator tests
# above provide the connected-group identity for an arbitrary representative.
gweak=block(s.Matrix([[0,1],[-1,0]]),z2,z2,I2)
h=kron(s.diag(-1,-1,1,1),gweak)
us=kron(I4,block(I2,z2,z2,s.Matrix([[0,1],[-1,0]])))
ul=kron(s.diag(s.I,-s.I,1,1),I4)
Rs=lambda a:T0*a*T0.T
dressed=Rs(us)*Delta*ul.H
redressed=Rs(us*h)*Delta*(ul*h).H
check('sigma_up_operator_is_representative_independent',dressed==redressed)

casimirs={n:dict(C3=s.sstr(s.trace(p*C3)/s.trace(p)),C2=s.sstr(s.trace(p*C2)/s.trace(p)),
                         Y2=s.sstr(s.trace(p*Y**2)/s.trace(p))) for n,p in projectors.items()}
check('colour_and_hypercharge_contractions_leave_identity_span',C3!=s.trace(C3)*I16/16 and Y**2!=s.trace(Y**2)*I16/16)
check('hypercharge_contraction_distinguishes_up_down',casimirs['u']['Y2']=='4/9' and casimirs['d']['Y2']=='1/9')

ks,kl,lr,li=s.symbols('k_s k_l lambda_R lambda_I',real=True)
Kcore=s.diag(ks*I16,kl*I16)
Bcore=block(s.zeros(16),(lr+s.I*li)*T0,(lr-s.I*li)*T0.T,s.zeros(16))
core_generators=[s.diag(T0*t*T0.T,t) for t in Hgen]
check('independent_kinetic_weights_and_complex_bridge_all_commute_with_H',
      all(zero(comm(Kcore,t)) and zero(comm(Bcore,t)) for t in core_generators))
check('fixed_internal_bilinear_does_not_tie_derivative_orders',
      s.trace(Kcore)==16*(ks+kl) and s.simplify(s.trace(Bcore**2)-32*(lr**2+li**2))==0)

old=json.loads((HERE/'SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESIDUAL_RESULT.json').read_text(encoding='utf-8'))
witness=[]
for row in old['parameter_rows']:
    witness.append(dict(epsilon=row['lambda_u']-1,lambda_u=row['lambda_u'],
                        theta=row['lowest_sample_theta'],curvature_pi=row['curvature_pi'],
                        first_up_over_lepton=row['first_up_over_lepton'],
                        scope='Preserved prior tree-spectrum and one-loop static local-vacuum diagnostic.'))
check('preserved_physical_witness_changes_ratio_at_same_locally_stable_endpoint',
      all(r['curvature_pi']>0 and r['theta']==witness[0]['theta'] for r in witness)
      and abs(witness[0]['first_up_over_lepton']-witness[1]['first_up_over_lepton'])>s.Rational(1,20))
for n in protected:check('preserved_'+n,sha(HERE/n)==before[n])
out=dict(status='COMMON_PARENT_CORE_EXISTS__EXISTING_BOUNDARY_DOES_NOT_PROTECT_ITS_TIES',
         generated_utc=datetime.now(timezone.utc).isoformat(),checks=checks,check_count=len(checks),
         parent_group='(SU4 x Spin5)/diagonal Z2',internal_representation='(4,4)',internal_dimension=16,
         central_kernel_H=kernel_H,exact_commutant_components=parts,
         bridge_complex_dimensions={n:len(v) for n,v in parts.items()},
         residual_projector_ranks=ranks,casimir_eigenvalues=casimirs,
         source_obstruction_rank=int(obstruction.rank()),
         source_obstruction_Frobenius_squared=s.sstr(s.trace(obstruction.H*obstruction)),
         independent_core_parameters=['positive k_s','positive k_l','complex lambda'],
         current_junction_family_singlet_parameters=dict(kinetic_real=12,bridge_complex=6),
         preserved_spectral_witness=witness,
         scope=dict(exact_finite_matrix_transcription=True,all_graph_beta_functions_computed=False,
                    full_parent_boundary_symmetry_constructed=False,new_vacuum_scan=False,
                    empirical_fit=False,UV_parent_no_go=False,Gate762_opened=False),
         inputs_sha256=before,source_sha256=sha(Path(__file__)),sympy_version=s.__version__)
(HERE/(PFX+'_RESULT.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(check_count=len(checks),dimensions=out['bridge_complex_dimensions'],
                     ranks=ranks,casimirs=casimirs,source_obstruction_rank=out['source_obstruction_rank'],
                     witness=witness),indent=2),flush=True)
