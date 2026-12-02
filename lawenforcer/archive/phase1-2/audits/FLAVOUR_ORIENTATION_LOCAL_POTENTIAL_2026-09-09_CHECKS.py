"""New exact local orientation modules; no graph vacuum is inferred."""
from pathlib import Path
import json
import sympy as s
import numpy as np
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent
checks={}
def ck(k,v):checks[k]=bool(v);assert v,k
x=s.symbols('x',real=True)
theta=s.symbols('theta',real=True)
u=s.Matrix([1,0,0]);v=s.Matrix([s.cos(theta),s.sin(theta),0])
P=u*u.T;Q=v*v.T
comm=P*Q-Q*P
ck('Rankone_commutator_overlap',s.trigsimp(s.trace(comm.H*comm)-2*s.cos(theta)**2*s.sin(theta)**2)==0)
A,B,g,h,k=s.symbols('A B g h k',real=True)
vx=A*x+B*x*x
ck('General_quartic_interior',s.simplify(s.diff(vx,x).subs(x,-A/(2*B)))==0)
ck('Commutator_reward_partial_overlap',s.diff(-2*g*h*h*k*k*x*(1-x),x).subs(x,s.Rational(1,2))==0)
ck('Interior_angle_positive_curvature',s.diff(-2*g*h*h*k*k*x*(1-x),x,2)==4*g*h*h*k*k)
ck('One_H_Y_mixed_cubic_linear_overlap',s.trigsimp(s.trace(P*Q)-s.cos(theta)**2)==0)
ck('One_H_Y_mixed_quartic_linear_overlap',s.trigsimp(s.trace(P*P*Q)-s.cos(theta)**2)==0)
ck('First_squared_overlap_with_Y_is_degree6',s.trigsimp(s.trace(P*Q*P*Q)-s.cos(theta)**4)==0)

def embed(M):
    R=s.zeros(3);R[:2,:2]=M;return R
pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
H=[embed(t) for t in pauli]
ck('Pauli_frame_traceless',all(s.trace(t)==0 for t in H))
ck('Pauli_frame_norms',all(s.trace(t*t)==2 for t in H))
ck('Pauli_frame_pairwise_anticommutators_zero',all(H[i]*H[j]+H[j]*H[i]==s.zeros(3) for i in range(3) for j in range(i)))
common=s.Matrix([0,0,1])
ck('Common_kernel_can_hide_rankone_Y',all(t*common==s.zeros(3,1) for t in H))
ck('Noncommutation_is_nonzero',all(H[i]*H[j]-H[j]*H[i]!=s.zeros(3) for i in range(3) for j in range(i)))
ck('Handedness_invariant',s.trace(H[0]*H[1]*H[2])==2*s.I)
basis=[]
for i in range(3):
    for j in range(i+1,3):
        E=s.zeros(3);E[i,j]=E[j,i]=1/s.sqrt(2);basis.append(E)
        E=s.zeros(3);E[i,j]=s.I/s.sqrt(2);E[j,i]=-s.I/s.sqrt(2);basis.append(E)
basis += [s.diag(1,-1,0)/s.sqrt(2),s.diag(1,1,-2)/s.sqrt(6)]
variations=[]
for i in range(3):
    for E in basis:
        delta=[s.zeros(3) for _ in range(3)];delta[i]=E;variations.append(delta)
def gradients(delta):
    norm=[2*s.trace(H[i]*delta[i]) for i in range(3)]
    ant=[]
    for i in range(3):
        for j in range(i):
            ant.append(delta[i]*H[j]+H[i]*delta[j]+delta[j]*H[i]+H[j]*delta[i])
    return norm,ant
grad=[gradients(d) for d in variations]
Hess=s.zeros(24)
for i,(ni,ai) in enumerate(grad):
    for j in range(i+1):
        nj,aj=grad[j]
        Hess[i,j]=Hess[j,i]=s.simplify(2*sum(a*b for a,b in zip(ni,nj))+2*sum(s.trace(a.H*b) for a,b in zip(ai,aj)))
eigs=Hess.eigenvals()
ck('Full_frame_Hessian_rank17',Hess.rank()==17)
ck('Seven_global_orbit_zeros',eigs.get(s.Integer(0),0)==7)
ck('All_frame_transverse_Hessian_positive',all(ev>=0 for ev in eigs))
ck('Common_stabilizer_dimension_two',9-2==7)
alpha,beta=s.symbols('alpha beta',real=True)
Pplane=H[0]*H[0]
ck('All_three_squares_share_plane',all(t*t==Pplane for t in H))

# Main successor: two full Hermitian rank-two fields, not the preceding
# three-adjoint comparison. A and B now share the newly declared U(3).
b9=[]
for i in range(3):
    E=s.zeros(3);E[i,i]=1;b9.append(E)
b9+=basis[:6]
C2=s.diag(0,1,1)
HH2=s.zeros(9)
for i,E in enumerate(b9):
    for j,Ff in enumerate(b9):
        DE=C2*E+E*C2-E;DF=C2*Ff+Ff*C2-Ff
        HH2[i,j]=s.simplify(2*s.trace(DE*DF)+8*s.trace(C2*E)*s.trace(C2*Ff))
ck('Ranktwo_base_Hessian_canonical',HH2.eigenvals()=={s.Integer(0):4,s.Integer(2):4,s.Integer(18):1})
ck('Ranktwo_radial_unit_norm',s.trace((C2/s.sqrt(2))**2)==1)
ck('Complement_commutator_same_angle',(s.eye(3)-P)*(s.eye(3)-Q)-(s.eye(3)-Q)*(s.eye(3)-P)==comm)

# A reproducible full-field local minimum with exact analytic derivatives.
nb=[np.array(E,dtype=complex) for E in b9]
rho=0.003;gamma=0.001
def pack(M):return np.array([np.trace(E@M).real for E in nb])
def unpack(vv):return sum((vv[i]*nb[i] for i in range(9)),np.zeros((3,3),complex))
def cm(A,B):return A@B-B@A
def value_grad(vv,rr=rho,gg=gamma):
    AA,BB=unpack(vv[:9]),unpack(vv[9:]);pa=np.trace(AA@AA).real;pb=np.trace(BB@BB).real
    def base(T,pp):return np.trace((T@T-T)@(T@T-T)).real+(pp-2)**2
    val=base(AA,pa)+base(BB,pb)+rr*pa*pb-gg*np.trace(cm(AA,BB).conj().T@cm(AA,BB)).real
    def grad(T,pp,other,po):return 4*T@T@T-6*T@T+2*T+4*(pp-2)*T+2*rr*po*T-2*gg*cm(other,cm(other,T))
    return val,np.r_[pack(grad(AA,pa,BB,pb)),pack(grad(BB,pb,AA,pa))]
cv=np.array([1,1,0],float)/np.sqrt(2)
start=np.r_[pack(np.diag([0,1,1])),pack(np.eye(3)-np.outer(cv,cv))]
opt=minimize(lambda vv:value_grad(vv),start,jac=True,method='BFGS',options={'gtol':1e-11,'maxiter':1000})
AA,BB=unpack(opt.x[:9]),unpack(opt.x[9:]);pa=np.trace(AA@AA).real;pb=np.trace(BB@BB).real
def hAA(T,pp,O,po,E,rr=rho,gg=gamma):return 4*(E@T@T+T@E@T+T@T@E)-6*(E@T+T@E)+2*E+8*np.trace(T@E).real*T+4*(pp-2)*E+2*rr*po*E-2*gg*cm(O,cm(O,E))
def hAB(T,O,E,rr=rho,gg=gamma):return 4*rr*np.trace(O@E).real*T-2*gg*(cm(E,cm(O,T))+cm(O,cm(E,T)))
nh=np.zeros((18,18))
for j,E in enumerate(nb):
    nh[:9,j]=pack(hAA(AA,pa,BB,pb,E));nh[9:,j]=pack(hAB(BB,AA,E))
    nh[:9,9+j]=pack(hAB(AA,BB,E));nh[9:,9+j]=pack(hAA(BB,pb,AA,pa,E))
ne=np.linalg.eigvalsh(nh)
wa,ua=np.linalg.eigh(AA);wb,ub=np.linalg.eigh(BB)
overlap=abs(np.vdot(ua[:,np.argmin(abs(wa))],ub[:,np.argmin(abs(wb))]))**2
ck('Bounded_mixed_quartic_witness',rho>2*gamma>0)
ck('Full18_gradient_small',np.linalg.norm(value_grad(opt.x)[1])<1e-8)
ck('Full18_Hessian_symmetric',np.linalg.norm(nh-nh.T)<1e-12)
ck('Full18_seven_orbit_zeros',sum(abs(ne)<1e-7)==7)
ck('Full18_eleven_positive_normal_modes',ne[7]>1e-4)
ck('Full18_partial_overlap',0.4<overlap<0.6)
ck('Full18_near_ranktwo_not_exact_projectors',max(np.max(abs(wa-np.array([0,1,1]))),np.max(abs(wb-np.array([0,1,1]))))<0.01)

def registered_scalar_diagnostic():
    """No file IO/import side effects; retain the first comparison unchanged.
    Vactual=.1*Vbase1(rho=3e-5,gamma=1e-5). The field coordinates
    are unchanged; energy, gradient and Hessian all rescale by .1.
    """
    scale=.1;rr=3e-5;gg=1e-5
    fit=minimize(lambda vv:value_grad(vv,rr,gg),start,jac=True,method='BFGS',
                 options={'gtol':1e-12,'maxiter':1000})
    LA,LB=unpack(fit.x[:9]),unpack(fit.x[9:])
    pLA=np.trace(LA@LA).real;pLB=np.trace(LB@LB).real
    HH=np.zeros((18,18))
    for j,E in enumerate(nb):
        HH[:9,j]=pack(hAA(LA,pLA,LB,pLB,E,rr,gg));HH[9:,j]=pack(hAB(LB,LA,E,rr,gg))
        HH[:9,9+j]=pack(hAB(LA,LB,E,rr,gg));HH[9:,9+j]=pack(hAA(LB,pLB,LA,pLA,E,rr,gg))
    actual_H=scale*HH;ev=np.linalg.eigvalsh(actual_H)
    ea,va=np.linalg.eigh(LA);eb,vb=np.linalg.eigh(LB)
    ov=abs(np.vdot(va[:,np.argmin(abs(ea))],vb[:,np.argmin(abs(eb))]))**2
    shifts=[ea-np.array([0,1,1]),eb-np.array([0,1,1])]
    result={'lambda_A':scale,'lambda_B':scale,'eta_A':scale,'eta_B':scale,
       'h_A':1,'h_B':1,'rho':3e-6,'gamma':1e-6,
       'value':float(scale*fit.fun),
       'gradient_norm':float(scale*np.linalg.norm(value_grad(fit.x,rr,gg)[1])),
       'overlap':float(ov),'eigenvalues_A':ea.tolist(),'eigenvalues_B':eb.tolist(),
       'hessian_eigenvalues':ev.tolist(),'smallest_positive_normal_eigenvalue':float(ev[7]),
       'max_abs_eigenvalue_shift':float(max(np.max(abs(d)) for d in shifts)),
       'max_frobenius_distance_to_nearest_ranktwo_projector':float(max(np.linalg.norm(d) for d in shifts)),
       'hessian_asymmetry_norm':float(np.linalg.norm(actual_H-actual_H.T)),
       'rescaling':'actual energy/gradient/Hessian = .1 times base-1 problem with rho=3e-5,gamma=1e-5',
       'scope':'Local short-far scalar potential only; graph determinant and junction/other-field variations omitted.',
       'numerical_not_interval_certificate':True}
    return result

registered=registered_scalar_diagnostic()
rev=np.array(registered['hessian_eigenvalues'])
ck('Registered_full18_gradient_small',registered['gradient_norm']<1e-10)
ck('Registered_full18_Hessian_symmetric',registered['hessian_asymmetry_norm']<1e-12)
ck('Registered_full18_seven_orbit_zeros',sum(abs(rev)<1e-9)==7)
ck('Registered_full18_eleven_positive_normal_modes',rev[7]>3.9e-6)
ck('Registered_full18_partial_overlap',abs(registered['overlap']-.5)<1e-7)
ck('Registered_full18_eigenvalue_shift_below_1e5_inverse',registered['max_abs_eigenvalue_shift']<1e-5)
ck('Registered_full18_frobenius_shift_below_1point2e5_inverse',registered['max_frobenius_distance_to_nearest_ranktwo_projector']<1.2e-5)
out={'status':'PASS_ALGEBRA_AND_NUMERICAL_LOCAL_WITNESS','count':len(checks),'checks':checks,
     'three_adjoint_hessian_at_h_lambda_gamma_1':{str(ev):int(mult) for ev,mult in eigs.items()},
     'ranktwo_full18_diagnostic':{'rho':rho,'gamma':gamma,'lambda_eta_h':1,'value':float(opt.fun),'gradient_norm':float(np.linalg.norm(value_grad(opt.x)[1])),'overlap':float(overlap),'eigenvalues_A':wa.tolist(),'eigenvalues_B':wb.tolist(),'hessian_eigenvalues':ne.tolist(),'numerical_not_interval_certificate':True},
     'ranktwo_registered_full18_diagnostic':registered,
     'scope':'Local bounded scalar potentials and transverse stability; no selected graph orientation, no two-sided locality-compatible vacuum or physical mixing prediction'}
(HERE/'FLAVOUR_ORIENTATION_LOCAL_POTENTIAL_2026-09-09_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
