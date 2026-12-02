"""Distinguish full-product-grading twisting from spin-chirality doubling."""
from correlated_model import *
from dynamics_model_III import CH
checks={};record={}
def check(name,ok):
 checks[name]=bool(ok);print(name,'PASS' if ok else 'FAIL',flush=True)
 if not ok:raise AssertionError(name)
def show(name,value):record[name]=value;print(name,'=',value,flush=True)
sx=s.Matrix([[0,1],[1,0]]);sy=s.Matrix([[0,-s.I],[s.I,0]]);sz=s.diag(1,-1)
gamma=[kron(sx,s.eye(2))]+[kron(sy,t) for t in [sx,sy,sz]]
g5=kron(sz,s.eye(2));G=kron(g5,CH);P=(s.eye(128)+G)/2;M=(s.eye(128)-G)/2
df=DE(s.eye(2),composite(X0));D=kron(g5,df)
check('B3_full_grading_anticommutes_with_finite_D',zero(G*D+D*G))
def rep(a,b):return P*kron(s.eye(4),a)+M*kron(s.eye(4),b)
A=rep(EL,ER);Ar=rep(ER,EL)
check('B3_flip_boundedness_control',all(zero(kron(g,s.eye(32))*A-Ar*kron(g,s.eye(32))) for g in gamma))
check('B3_central_twisted_commutator_vanishes',zero(D*P-M*D))
check('B3_J_flips_finite_grading',zero(C0*CH.conjugate()*C0+CH))

# Any first-order condition on the twisted algebra restricts to ordinary
# first order on its rho-fixed subalgebra. Here that subalgebra is all PS.
a,b=ER,EC
old=comm(comm(df,a),hat(b))
A=rep(a,a);Bop=kron(s.eye(4),hat(b))
res=comm(comm(D,A),Bop)
check('B3_inherited_first_order_residual',zero(res-kron(g5,old)))
check('B3_inherited_PS_obstruction_nonzero',norm2(res)>0)
show('ordinary_PS_first_order_witness_norm2',norm2(old))
show('full_grading_twisted_witness_norm2',norm2(res))

# Embedded A_SM = C + H_L + M3(C), with c shared by the lepton colour
# entry and the first right-isospin diagonal entry.
SM=[alg(l=q) for q in QB]
for c in [s.Integer(1),s.I]:
 SM.append(alg(m=c*E(4,3,3),r=s.diag(c,s.conjugate(c))))
for i in range(3):
 for j in range(3):
  for phase in [1,s.I]:SM.append(alg(m=phase*E(4,i,j)))
check('B3_SM_subalgebra_real_dimension24',len(SM)==24 and s.Matrix.hstack(*map(algebra_coordinates,SM)).rank()==24)
bad=[]
for i,a in enumerate(SM):
 first=comm(df,a)
 for j,b in enumerate(SM):
  if not zero(comm(first,hat(b))):bad.append((i,j))
check('B3_SM_ordinary_first_order_576_pairs',not bad)
show('SM_first_order_pairs_checked',len(SM)**2)
show('verdict','Full grading yields a valid bounded-twist candidate after adding algebra doubling, but full twisted first order excludes the diagonal PS seed. Restricting to SM restores the control and presupposes the desired reduction; relaxed twisted first order remains OPEN.')
record['checks']=checks;save('vacuum_full_grading_twist.json',record)
print('ALL',len(checks),'EXACT CHECKS PASS; NO DYNAMICAL SM SELECTION ESTABLISHED',flush=True)
