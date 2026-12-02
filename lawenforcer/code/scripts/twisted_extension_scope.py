"""Exact scope checks for the failed full-grading twisted extension."""
from correlated_model import *
import hashlib
checks={};record={}
def check(name,ok):
    checks[name]=bool(ok);print(name,'PASS' if ok else 'FAIL',flush=True)
    save('twisted_extension_scope.json',dict(record,checks=checks))
    if not ok:raise AssertionError(name)
def show(name,value):
    record[name]=value;print(name,'=',value,flush=True)
    save('twisted_extension_scope.json',dict(record,checks=checks))
note=Path('../RESULTS_2026-09-21_twisted_extension.md').read_bytes()
marker=b'(Results follow below; nothing above this line was edited after the run.)'
end=note.rindex(marker)+len(marker)
show('frozen_scope_prefix_sha256',hashlib.sha256(note[:end]).hexdigest())
O.joinpath('twisted_extension_scope_run2_source.py.txt').write_bytes(Path(__file__).read_bytes())

charges=[s.Rational(2,3),-s.Rational(1,3)]*3+[s.Integer(0),s.Integer(-1)]
neutral=[(i,j) for i in range(8) for j in range(i,8) if charges[i]+charges[j]==0]
check('T5a_unique_complex_neutral_symmetric_slot',neutral==[(6,6)])
show('T5a_neutral_majorana_basis',str(E(8,6,6)))

R=s.Matrix([[1,s.I,0],[s.I,2,1],[0,1,3]])
a=s.trace(dagger(R)*R);b=s.trace((dagger(R)*R)**2)
r,c2,c4=s.symbols('r c2 c4',positive=True)
eps=s.symbols('epsilon',real=True)
Ys=[phase*EX(i,1) for i in range(3) for phase in (1,s.I)]
Ts=[kron(dcomposite(r*X0,y),R) for y in Ys]
Gram=s.Matrix([[s.expand(2*s.re(s.trace(dagger(v)*w))) for w in Ts] for v in Ts])
check('T5b_family_shape_trace_Gram',zero(Gram-4*a*r*r*s.eye(6)))
show('T5b_family_shape_trace_Gram_diagonal',Gram[0,0])
H=kron(composite(r*X0+eps*Ys[0]),R)
HH=clean(dagger(H)*H)
tr2=s.expand(2*s.trace(HH))
tr4=s.expand(2*s.trace(HH*HH))
check('T5b_family_common_shape_trace_square',s.expand(tr2-2*a*(r*r+eps*eps)**2)==0)
check('T5b_family_common_shape_trace_fourth',s.expand(tr4-2*b*(r**4+eps**4)**2)==0)
curvature=s.expand(s.diff(c4*tr4-c2*tr2,eps,2).subs(eps,0))
check('T5b_family_negative_shape_curvature',s.expand(curvature+8*c2*a*r*r)==0)
show('T5b_family_common_shape_curvature',curvature)

C,L,t=s.symbols('C L t',positive=True)
vp_aligned=-2*C*t*t+2*L*t**4
vp_antialigned=6*C*t*t+2*L*t**4
check('T5c_origin_aligned_negative_curvature',s.diff(vp_aligned,t,2).subs(t,0)==-4*C)
check('T5c_antialigned_no_positive_radial_root',s.expand(s.diff(vp_antialigned,t)-4*t*(3*C+2*L*t*t))==0)
show('physical_status','P1 FAIL; P2 FAIL for the full neutral selfadjoint scalar branch of the fixed seed; P3 NOT REACHED')
print('ALL',len(checks),'SCOPE CHECKS PASS',flush=True)
