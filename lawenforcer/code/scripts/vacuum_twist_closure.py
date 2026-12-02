"""Published grand-algebra correction and the surviving twist-fixed slice."""
from correlated_model import *
checks={};record={}
def check(name,ok):
 checks[name]=bool(ok);print(name,'PASS' if ok else 'FAIL',flush=True)
 if not ok:raise AssertionError(name)
def show(name,value):record[name]=value;print(name,'=',value,flush=True)
cl,cr,cc=s.Integer(1),s.Integer(2),s.Integer(1)
check('B4_input_obeys_one_copy_identification',cl==cc)
check('B4_partial_flip_does_not_preserve_identification',cr!=cc)
show('grand_closure_counterexample_before',(cl,cr,cc))
show('grand_closure_counterexample_after',(cr,cl,cc))
g5=s.diag(1,1,-1,-1);pp=(s.eye(4)+g5)/2;pm=(s.eye(4)-g5)/2
def spinrep(a,b):return kron(pp,a)+kron(pm,b)
DM=kron(g5,DE(s.zeros(2),composite(X0)))
pairs=[]
for q in QB:pairs.extend([(alg(l=q),s.zeros(32)),(s.zeros(32),alg(l=q))])
for c in [s.Integer(1),s.I]:
 a=alg(m=c*E(4,3,3),r=s.diag(c,s.conjugate(c)));pairs.append((a,a))
for i in range(3):
 for j in range(3):
  for phase in [1,s.I]:
   a=alg(m=phase*E(4,i,j));pairs.append((a,a))
check('B4_repaired_algebra_has28_real_basis_elements',len(pairs)==28)
check('B4_common_complex_copy_has_no_Majorana_fluctuation',all(zero(DM*spinrep(a,b)-spinrep(b,a)*DM) for a,b in pairs))

# On twist-fixed diagonal tensors, rho(a)=a and rhohat(ahat)=ahat.
# The relaxed quadratic formula therefore reduces exactly to the ordinary one.
X=X0+s.Rational(1,3)*EX(0,1);terms=perturbation(s.zeros(2),X)
check('B4_fixed_tensor_normalization_and_reality',all(tensor_checks(terms)))
Df=D0; A=clean(sum((a*comm(Df,b) for a,b in terms),s.zeros(32)))
A2=clean(sum((hat(a)*comm(A,hat(b)) for a,b in terms),s.zeros(32)))
Dp=clean(Df+A+hat(A)+A2);target=DE(s.zeros(2),composite(X))
check('B4_fixed_sector_quadratic_fluctuation',zero(Dp-target) and zero(Dp-apply(terms,Df)))
Ds=kron(g5,Dp)
check('B4_fixed_sector_trace_action',s.trace(Ds*Ds)==4*s.trace(Dp*Dp) and s.trace((Ds*Ds)**2)==4*s.trace((Dp*Dp)**2))
show('fixed_sector_kinetic_and_potential_spin_factor',4)
show('scope','The same pure-Majorana saddle survives on the twist-fixed subspace of a relaxed doubled extension with the ordinary trace action. Additional-field vacua and modified twisted bosonic actions remain open.')
record['checks']=checks;save('vacuum_twist_closure.json',record)
print('ALL',len(checks),'EXACT CHECKS PASS',flush=True)
