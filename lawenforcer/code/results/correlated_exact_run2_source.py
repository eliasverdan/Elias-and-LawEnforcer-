"""A1--A3: exact semigroup image, correlations, traces and induced metric."""
from correlated_model import *
checks={};record={}
def check(name,condition):
 checks[name]=bool(condition);print(name,'PASS' if condition else 'FAIL',flush=True)
 if not condition:raise AssertionError(name)
def show(name,value):record[name]=value;print(name,'=',value,flush=True)

check('A1_real_basis',s.Matrix.hstack(*map(algebra_coordinates,AR))==s.eye(40))
samples=[(quat([1,2,-1,1]),s.Matrix([[1,s.I],[2-s.I,0],[0,1+s.I],[2,1]])),
         (quat([0,1,0,-2]),s.Matrix([[0,2],[1,s.I],[1-s.I,2],[0,-1]])),
         (s.eye(2),X0),(s.zeros(2),s.zeros(4,2))]
for k,(phi,X) in enumerate(samples):
 terms=perturbation(phi,X);normal,selfadj=tensor_checks(terms)
 check(f'A1_normalization_{k}',normal);check(f'A1_tensor_selfadjoint_{k}',selfadj)
 D=apply(terms,D0);target=DE(phi,composite(X))
 check(f'A2_direct_map_{k}',zero(D-target));check(f'A2_three_term_map_{k}',zero(D-three_terms(terms,D0)))
 check(f'A2_Hermitian_Jreal_{k}',zero(D-dagger(D)) and zero(D-hat(D)))
 q=dagger(phi)*phi;Q=dagger(X)*X;z=norm2(X);v=norm2(phi)/2
 t2=s.trace(D*D);t4=s.trace((D*D)**2)
 check(f'A3_T2_{k}',s.expand(t2-32*v-2*z*z)==0)
 check(f'A3_T4_{k}',s.expand(t4-32*v*v-8*v*z*z-2*s.trace(Q*Q)**2)==0)
 rr=realign(composite(X))-s.Matrix(list(X))*s.Matrix(list(X)).T
 if not zero(rr):print('REALIGNMENT_DIAGNOSTIC',X,composite(X),rr,flush=True)
 check(f'A2_realignment_{k}',zero(rr))
 show(f'ordinary_H_rank_{k}',composite(X).rank())

phi,X=samples[0];p2=perturbation(*samples[1]);p1=perturbation(phi,X)
Dtwice=apply(p2,apply(p1,D0));product=[(c*a,b*d) for c,d in p2 for a,b in p1]
check('A2_composed_normalization_selfadjoint',all(tensor_checks(product)))
check('A2_semigroup_composition',zero(Dtwice-apply(product,D0)))
pp,hh=extract(Dtwice)
check('A2_composed_image',pp==quat(list(algebra_coordinates(alg(l=pp)))[32:36]) and realign(hh).rank()==1)
show('composed_realignment_rank',realign(hh).rank())

# Nontrivial exact unitary in every factor; physical colour c is conjugate to algebra m.
c=s.diag(s.I,-s.I,1,1);l=QB[2];r=QB[1];u=alg(m=c.conjugate(),l=l,r=r)
U=u*hat(u);cov=U*DE(phi,composite(X))*dagger(U)
check('A2_gauge_covariance',zero(cov-DE(l*phi*dagger(r),composite(c*X*r.T))))

# Entire first differential has independent quaternion and X directions off the vertex.
for name,X in [('rank_one',X0),('rank_two',samples[0][1]),('vertex',s.zeros(4,2))]:
 tangents=[DE(q,s.zeros(8)) for q in QB]+[DE(s.zeros(2),dcomposite(X,y)) for y in XB]
 gram=s.Matrix([[inner(a,b) for b in tangents] for a in tangents])
 expected=4 if name=='vertex' else 20
 check('A3_metric_rank_'+name,gram.rank()==expected)
 show('metric_rank_'+name,gram.rank())
 if name=='rank_one':show('metric_at_unit_rank_one_diagonal',list(gram.diagonal()));check('A3_metric_diagonal',gram.is_diagonal())

# General symbolic derivative identity for the reshuffled Veronese map is checked
# independently against direct 32x32 matrix derivatives on every coordinate and a mixed one.
phi,X=samples[0];Y=sum(((i-5)*b for i,b in enumerate(XB)),s.zeros(4,2))
kinetic_res=[]
for q,y in [(b,s.zeros(4,2)) for b in QB]+[(s.zeros(2),b) for b in XB]+[(quat([2,1,-1,3]),Y)]:
 dD=DE(q,dcomposite(X,y));zz=(dagger(s.Matrix(list(X)))*s.Matrix(list(y)))[0]
 predicted=16*norm2(q)+4*norm2(X)*norm2(y)+4*s.expand(zz*s.conjugate(zz))
 kinetic_res.append(s.expand(s.trace(dD*dD)-predicted))
check('A3_kinetic_21_directions',all(r==0 for r in kinetic_res))
show('A3_kinetic_max_residual',max(abs(r) for r in kinetic_res))
show('independent_real_coordinates_away_from_vertex',20)
show('discrete_redundancy','X and -X give exactly the same Dirac operator; no other identification off zero')
show('scope','Real quaternionic colour-universal seed only. Complex-span dimensions 80 are not its physical image. General Yukawa seeds are different.')
record['checks']=checks;save('correlated_exact.json',record)
print('ALL',len(checks),'EXACT CHECKS PASS',flush=True)
