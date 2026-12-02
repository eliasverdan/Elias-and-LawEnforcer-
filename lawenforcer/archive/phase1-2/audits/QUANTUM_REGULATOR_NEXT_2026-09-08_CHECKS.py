"""Exact algebraic controls for the new augmented-regulator note.
The form/domain and full-tower proofs are in the markdown, not inferred from matrices.
"""
from pathlib import Path
import json
import sympy as s

t=s.symbols('t', real=True)
i=s.I
comm=lambda a,b:a*b-b*a
simp=lambda m:m.applyfunc(s.simplify)
zero=lambda m:all(s.simplify(z)==0 for z in m)
K=s.Matrix([[2+t*t,t],[t,3+t*t]])
T=i*s.Matrix([[t,1+t*t],[1+t*t,-t]])
B=s.Matrix([[t,1+i*t],[1-i*t,2*t]])
x=s.Matrix([1+i*t+t*t,2-t+i*t*t])
y=s.Matrix([t+i,1+2*i*t])
J=s.Matrix([[1+t*t,t*t],[t*t,2+t]])
L=s.Matrix([[1,i*t],[-i*t,t]])
dA=-T.diff(t)
dx=T*x
dy=T*y
dK=comm(T,K)
dB=comm(T,B)
dDx=dx.diff(t)+dA*x
dDK=dK.diff(t)+comm(dA,K)
E=i*K*x.diff(t)+i*s.Rational(1,2)*K.diff(t)*x-B*x-y
dE=i*(dK*x.diff(t)+K*dDx)+i*s.Rational(1,2)*(dDK*x+K.diff(t)*dx)-dB*x-B*dx-dy
ward=simp(dE-T*E)
# Physical coefficient insertion, including its induced half connection.
dJ=comm(T,J)
dL=comm(T,L)
dDJ=dJ.diff(t)+comm(dA,J)
V=i*J*x.diff(t)+i*s.Rational(1,2)*J.diff(t)*x-L*x
dV=i*(dJ*x.diff(t)+J*dDx)+i*s.Rational(1,2)*(dDJ*x+J.diff(t)*dx)-dL*x-L*dx
ward_c=simp(dV-T*V)
Omega=s.Rational(1,2)*K.inv()*K.diff(t)
metric=simp(Omega.conjugate().T*K+K*Omega-K.diff(t))
missing_frozen_DK=simp(i*s.Rational(1,2)*dDK*x)
missing_frozen_A=simp(i*s.Rational(1,2)*comm(T.diff(t),K)*x)
# Noncommuting finite trace witness for the regulator and vertex terms.
r1,r2=s.symbols('r1 r2',real=True)
R=s.diag(r1,r2)
Tf=s.Matrix([[0,1],[-1,0]])
Vf=s.Matrix([[2,3],[3,5]])
reg_term=s.expand(s.trace(comm(Tf,R)*Vf))
vertex_term=s.expand(s.trace(R*comm(Tf,Vf)))
# Actual SU(2) bracket / nonlinear ghost mode multiplication witness.
T1=i*s.Matrix([[0,1],[1,0]])/2
T2=i*s.Matrix([[0,-i],[i,0]])/2
bracket=comm(T1,T2)
tau=s.symbols('tau',positive=True)
heat_bracket=s.exp(-4*tau)-s.exp(-2*tau)
trace_defect=s.exp(-s.pi*s.pi*tau)-1
assert zero(ward)
assert zero(ward_c)
assert zero(metric)
assert not zero(missing_frozen_DK)
assert not zero(missing_frozen_A)
assert s.simplify(reg_term+vertex_term)==0
assert reg_term!=0 and vertex_term!=0
assert not zero(bracket)
# K is positive globally: first minor>0 and det=(t^2+2)(t^2+3)-t^2.
assert s.expand(K.det())==t**4+4*t**2+6
result={
 'status':'EXACT_ALGEBRA_PASS__ANALYTICAL_FORM_PROOF_IN_NOTE__FULL_QUANTUM_BV_OPEN',
 'background_boundary_ward_zero':zero(ward),
 'one_coefficient_boundary_ward_zero':zero(ward_c),
 'half_connection_metric_compatibility_zero':zero(metric),
 'K_positive_principal_minor':str(K[0,0]),
 'K_positive_determinant':str(s.expand(K.det())),
 'missing_frozen_DK_at_t1':[str(z) for z in missing_frozen_DK.subs(t,1)],
 'missing_frozen_A_at_t1':[str(z) for z in missing_frozen_A.subs(t,1)],
 'regulator_trace_term':str(reg_term),
 'vertex_trace_term':str(vertex_term),
 'trace_sum':str(s.simplify(reg_term+vertex_term)),
 'nonabelian_SU2_bracket':str(bracket),
 'smooth_heat_BRST_product_defect':str(heat_bracket),
 'smooth_heat_BRST_product_defect_tau1':float(heat_bracket.subs(tau,1)),
 'separate_endpoint_trace_defect':str(trace_defect),
 'separate_endpoint_trace_defect_tau1':float(trace_defect.subs(tau,1)),
 'scope':'Exact local boundary algebra and negative controls. No finite matrix test certifies infinite tower, full physical Hessian, BRST restoration, or global Pfaffian phase.'
}
output=Path(__file__).with_name('QUANTUM_REGULATOR_NEXT_2026-09-08_RESULT.json')
output.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result,indent=2))

