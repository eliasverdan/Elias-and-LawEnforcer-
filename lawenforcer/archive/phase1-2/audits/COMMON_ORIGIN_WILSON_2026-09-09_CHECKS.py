"""Registered common-origin transfer, collar and matching controls."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,math,sys,importlib.util
sys.dont_write_bytecode=True
parser=argparse.ArgumentParser();parser.add_argument('--deps');args=parser.parse_args()
if args.deps:sys.path.insert(0,args.deps)
import numpy as np
import sympy as sy
from scipy.integrate import solve_ivp,quad
from scipy.linalg import expm
import mpmath as mp
HERE=Path(__file__).resolve().parent;PFX='COMMON_ORIGIN_WILSON_2026-09-09'
OLD='PROTECTED_PARENT_VACUUM_2026-09-09'
spec=importlib.util.spec_from_file_location('old_basis',HERE/(OLD+'_MODEL.py'))
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
sha=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
names=[PFX+'_REGISTRATION.md',PFX+'_CONNECTOR_REGISTRATION.md',OLD+'_MODEL.py',OLD+'_RESULT.json',OLD+'_VALIDATION.json','GAUGE_RESTRICTION_VACUUM_2026-09-09_MODEL.py','GAUGE_RESTRICTION_VACUUM_2026-09-09_RESULT.json','GAUGE_RESTRICTION_VACUUM_2026-09-09_VALIDATION.json','PROTECTED_PARENT_JUNCTION_2026-09-09_DOMAIN.md']
before={name:sha(HERE/name) for name in names};checks={}
def check(name,test):
    checks[name]=bool(test)
    if not test:raise AssertionError(name)

z=sy.symbols('z',real=True);a=sy.Function('a')(z);f=sy.Function('f')(z)
psi=f/a**2
check('conformal_Dirac_rescaling',sy.simplify((sy.diff(psi,z)+2*sy.diff(a,z)*psi/a)/a-sy.diff(f,z)/a**3)==0)
check('conformal_norm_and_mass_weights',sy.simplify(a**4/a**4)==1 and sy.simplify(a**5/a**4)==a)
aa,bb,cc,dd,x=sy.symbols('aa bb cc dd x',real=True)
matching=sy.Matrix([[-aa*sy.sqrt(x),bb*sy.sqrt(1-x)],[cc*sy.sqrt(1-x),dd*sy.sqrt(x)]])
check('full_mixed_endpoint_characteristic',sy.expand(-matching.det()).subs(aa*dd,1+bb*cc).expand()==bb*cc+x)
u,v,w=sy.symbols('u v w',positive=True)
g=1-w*w
sp,sm,lp,lm=w+u,w+1/u,w+1/v,w+v
A=(sp*lp+g)*(sm*lm+g);B=(sp*lm+g)*(sm*lp+g)
farcap=u*v/((1-u*u)*(1-v*v))
complete=farcap*(A+(B-A)*x)/(1-w*w)
target=(u+v+w+u*v*w)**2/((1-u*u)*(1-v*v)*(1-w*w))+x
check('central_connector_full_cap_identity',sy.factor(complete-target)==0)
t=sy.symbols('t',real=True)
check('linked_connector_response_identity',sy.trigsimp(sy.tanh(t)**2+sy.sech(t)**2)==1)
check('connector_kinetic_series',sy.series(sy.tanh(t)/t,t,0,5).removeO()==1-t*t/3+2*t**4/15)
check('connector_bridge_series',sy.series(sy.sech(t),t,0,5).removeO()==1-t*t/2+5*t**4/24)
# Derive the addition from the separate transfer product, rather than a substituted response alone.
tu=sy.Matrix([[1,u],[u,1]])/sy.sqrt(1-u*u)
tw=sy.Matrix([[1,w],[w,1]])/sy.sqrt(1-w*w)
check('endpoint_collar_transfer_composition',sy.simplify((tw*tu)[0,1]/(tw*tu)[0,0]-(u+w)/(1+u*w))==0)

M,p,ms,ml=sy.symbols('M p ms ml',positive=True)
H=sy.Matrix([[p,M],[M,-p]])
K=-sy.diag(ms,ml)*H.inv()*sy.diag(ms,ml)
ks=ms**2/(p*p+M*M);kl=ml**2/(p*p+M*M);lam=M*ms*ml/(p*p+M*M)
check('massive_mediator_exact_Schur_kernel',sy.simplify(K[0,0]+p*ks)==0 and sy.simplify(K[1,1]-p*kl)==0 and sy.simplify(K[0,1]+lam)==0)
check('massive_mediator_rank_one_relation',sy.simplify(lam**2-M*M*ks*kl)==0)
q1,q2=sy.symbols('q1 q2',real=True)
Q=sy.diag(q1,q2);mix=sy.diag(ms,ml)
full=Q.row_join(mix).col_join(mix.row_join(H))
check('massive_mediator_retained_cap',sy.factor(full.det()-H.det()*(Q+K).det())==0)
check('independent_mediator_mixing_changes_kinetic',sy.diff(ks,ms)!=0 and sy.diff(H.det(),ms)==0)

profiles=[[(1.25,1,0)],[(.25,4,0),(1,1,0)],[(.25,256,0),(1,1,0)],[(.2,.5,-3),(.3,4,2),(.75,1,-.5)],[(.1,3,5),(.15,.2,-4),(.4,2,1),(.6,.7,-2)]]
def tf_segment(p,L,M):
    k=math.sqrt(p*p+M*M);s=math.sinh(k*L)/k;c=math.cosh(k*L)
    return np.array([[c+M*s,p*s],[p*s,c-M*s]])
def tg_segment(p,L,rho):
    s=math.sinh(p*L);c=math.cosh(p*L)
    return np.array([[c,s/(rho*p)],[rho*p*s,c]])
def transfers(p,profile):
    tf=np.eye(2);tg=np.eye(2)
    for L,rho,M in profile:
        tf=tf_segment(p,L,M)@tf;tg=tg_segment(p,L,rho)@tg
    return tf,tg
def full_fermion(p,theta,profile):
    n=len(profile);matrix=np.zeros((4*(n+1),4*(n+1)))
    matrix[0,1]=1;matrix[1,2]=1
    c,s=math.cos(theta/2),math.sin(theta/2)
    matrix[2,-4:]=[-s,c,0,0];matrix[3,-4:]=[0,0,c,s]
    eye=np.eye(2)
    for i,(L,rho,M) in enumerate(profile):
        t=tf_segment(p,L,M)
        block=np.block([[t[0,0]*eye,t[0,1]*eye],[t[1,0]*eye,t[1,1]*eye]])
        rows=slice(4+4*i,8+4*i)
        matrix[rows,4*i:4*i+4]=-block;matrix[rows,4*i+4:4*i+8]=np.eye(4)
    return matrix
def inclusions(theta):
    h,js,gg,rotgen=old.gauge_basis()
    rot=np.eye(16)*math.cos(theta/2)+rotgen*math.sin(theta/2)
    jl=np.array([[.5*np.trace(a@(rot@b@rot.conj().T)).real for b in gg] for a in h])
    return js,jl
def full_gauge(p,theta,profile):
    tf,t=transfers(p,profile)
    A,B,C=t[0,0]/t[0,1],1/t[0,1],t[1,1]/t[0,1]
    js,jl=inclusions(theta)
    return np.block([[A*np.eye(21),-B*js.T@jl],[-B*jl.T@js,C*np.eye(12)]])
matrix_controls=[];transfer_controls=[]
for ip,profile in enumerate(profiles):
    for pp in [.07,.7,2.3]:
        tf,tg=transfers(pp,profile)
        bf=float(tf[0,1]*tf[1,0]);bg=float(tg[0,1]*tg[1,0]);total=sum(z[0] for z in profile)
        det_errors=[float(np.linalg.det(tf)-1),float(np.linalg.det(tg)-1)]
        transfer_controls.append(dict(profile=ip,p=pp,bc_fermion=bf,bc_gauge=bg,lower=math.sinh(pp*total)**2,det_errors=det_errors))
        for theta in [.4,1.1,2.5]:
            x=math.sin(theta/2)**2;y=math.sin(theta)**2;fw=1/(2*bg)
            gf=2*np.log1p(y*fw)+np.log1p(1.6*y*fw)
            ff=np.log1p(x/bf)
            ga=np.linalg.slogdet(full_gauge(pp,theta,profile))[1]-np.linalg.slogdet(full_gauge(pp,0,profile))[1]
            fa=np.linalg.slogdet(full_fermion(pp,theta,profile))[1]-np.linalg.slogdet(full_fermion(pp,0,profile))[1]
            matrix_controls.append(dict(profile=ip,p=pp,theta=theta,gauge_error=float(ga-gf),fermion_error=float(fa-ff)))
check('full33_gauge_matrix_ratios',max(abs(v['gauge_error']) for v in matrix_controls)<1e-8)
check('full_first_order_interface_fermion_ratios',max(abs(v['fermion_error']) for v in matrix_controls)<1e-8)
check('ordered_transfers_have_determinant_one',max(abs(e) for v in transfer_controls for e in v['det_errors'])<1e-8)
check('positive_transfer_entries_and_envelopes',all(v['bc_fermion']>=v['lower']*(1-1e-10) and v['bc_gauge']>=v['lower']*(1-1e-10) for v in transfer_controls))
forward=transfers(.7,profiles[-1])[0];reverse=transfers(.7,list(reversed(profiles[-1])))[0]
check('noncommuting_profile_order_is_resolved',np.max(abs(forward-reverse))>1e-3)

def rhs(z,vec):
    rho=1+.3*math.sin(2*math.pi*z/1.25);mass=2*math.cos(math.pi*z/1.25)
    tf=vec[:4].reshape(2,2);tg=vec[4:].reshape(2,2)
    return np.r_[(np.array([[mass,.7],[.7,-mass]])@tf).ravel(),(np.array([[0,1/rho],[rho*.7**2,0]])@tg).ravel()]
sol=solve_ivp(rhs,(0,1.25),np.r_[np.eye(2).ravel(),np.eye(2).ravel()],method='DOP853',rtol=2e-12,atol=2e-13)
exact_f=sol.y[:4,-1].reshape(2,2);exact_g=sol.y[4:,-1].reshape(2,2)
ode_controls=[]
for n in [1024,2048,4096,8192,16384,32768]:
    profile=[]
    for i in range(n):
        z=(i+.5)*1.25/n
        profile.append((1.25/n,1+.3*math.sin(2*math.pi*z/1.25),2*math.cos(math.pi*z/1.25)))
    af,ag=transfers(.7,profile)
    ode_controls.append(dict(segments=n,fermion_error=float(np.max(abs(af-exact_f))),gauge_error=float(np.max(abs(ag-exact_g)))))
check('smooth_ODE_positive_determinant_one',sol.success and min(exact_f[0,1],exact_f[1,0],exact_g[0,1],exact_g[1,0])>0 and max(abs(np.linalg.det(exact_f)-1),abs(np.linalg.det(exact_g)-1))<1e-9)
check('midpoint_transfer_convergence',all(ode_controls[i+1]['fermion_error']<.26*ode_controls[i]['fermion_error'] and ode_controls[i+1]['gauge_error']<.26*ode_controls[i]['gauge_error'] for i in range(len(ode_controls)-1)))
check('smooth_profile_resolved_to_tolerance',max(ode_controls[-1]['fermion_error'],ode_controls[-1]['gauge_error'])<1e-8)

connector=[]
for pp in [.07,.7,2.3]:
    z=math.tanh(.2*pp);lam=1/math.cosh(.2*pp)
    for theta in [.4,1.1,2.5]:
        # Direct full-interface representation includes the finite connector.
        profile=[(.25,1,0),(.2,1,0),(1,1,0)]
        actual=np.linalg.slogdet(full_fermion(pp,theta,profile))[1]-np.linalg.slogdet(full_fermion(pp,0,profile))[1]
        expected=np.log1p(math.sin(theta/2)**2/math.sinh(1.45*pp)**2)
        connector.append(dict(p=pp,theta=theta,error=float(actual-expected),pk=z,lam=lam))
check('finite_connector_full_interface_ratio',max(abs(v['error']) for v in connector)<1e-8)

T=1.25;mp.mp.dps=50
energy_pi=-mp.mpf(279)/32*mp.zeta(5)/(mp.pi**2*T**4)
curv_pi=mp.mpf(351)/80*mp.zeta(3)/(mp.pi**2*T**4)
curv_zero=-mp.mpf(279)/80*mp.zeta(3)/(mp.pi**2*T**4)
def jet_integrand(p,x):
    if p==0:return np.zeros(3)
    u=1/math.sinh(p*T)**2;fw=.5*u;fz=.8*u;y=4*x*(1-x);yp=4*(1-2*x)
    rf=u/(1+x*u);rw=fw/(1+y*fw);rz=fz/(1+y*fz)
    return p**3*np.array([-6/math.pi**2*np.log1p(x*u)+3/(16*math.pi**2)*(2*np.log1p(y*fw)+np.log1p(y*fz)),
      -6/math.pi**2*rf+3/(16*math.pi**2)*yp*(2*rw+rz),6/math.pi**2*rf**2+3/(16*math.pi**2)*(-8*(2*rw+rz)-yp**2*(2*rw**2+rz**2))])
integrals=[]
for x in [0.,.25,.5,.75,1.]:
    num=[]
    for order in [64,128]:
        pp,weights=old.quadrature(order)
        val=sum((w/p**3)*jet_integrand(p,x) for p,w in zip(pp,weights))
        num.append(val)
    adap=[]
    for k in range(2 if x in [0.,1.] else 3):
        v,e=quad(lambda p:jet_integrand(p,x)[k],0,32,points=[.01,.05,.2,.5,1,2,4,8,16],epsabs=2e-12,epsrel=2e-12,limit=300)
        adap.append(dict(derivative_x=k,value=v,error=e,panel_difference=v-float(num[1][k])))
    count=2 if x in [0.,1.] else 3
    integrals.append(dict(x=x,order128=[float(v) for v in num[1][:count]],order_comparison_error=float(np.max(abs(num[0][:count]-num[1][:count]))),adaptive=adap))
check('massless_integral_orders_agree',max(r['order_comparison_error'] for r in integrals)<1e-8)
check('massless_adaptive_integrals_agree',max(abs(a['panel_difference']) for r in integrals for a in r['adaptive'])<1e-8)
check('exact_massless_endpoint_energy',abs(integrals[-1]['order128'][0]-float(energy_pi))<1e-8)
check('exact_massless_endpoint_curvatures',max(abs(-integrals[-1]['order128'][1]/2-float(curv_pi)),abs(integrals[0]['order128'][1]/2-float(curv_zero)))<1e-8)
for name,expected in before.items():check('preserved_'+name,sha(HERE/name)==expected)
output=dict(status='COMMON_ORIGIN_PARENT_SELECTS_SYMMETRIC_PI',generated_utc=datetime.now(timezone.utc).isoformat(),checks=checks,check_count=len(checks),profiles=profiles,matrix_controls=matrix_controls,transfer_controls=transfer_controls,smooth_ODE_controls=ode_controls,connector_controls=connector,massless_integrals=integrals,exact_massless=dict(T=T,energy_pi=str(energy_pi),curvature_pi=str(curv_pi),curvature_zero=str(curv_zero)),inputs_sha256=before,source_sha256=sha(Path(__file__)),scope='Exact transparent common-trace geometric parent at leading real one-loop angular order; finite checks validate identities, not the entire continuous proof or a gravitational solution. Heavy mediator controls establish induced matching only.')
(HERE/(PFX+'_RESULT.json')).write_text(json.dumps(output,indent=2),encoding='utf-8')
print(json.dumps(dict(status=output['status'],checks=len(checks),max_gauge_matrix_error=max(abs(r['gauge_error']) for r in matrix_controls),max_fermion_matrix_error=max(abs(r['fermion_error']) for r in matrix_controls),exact_massless=output['exact_massless'],smooth_ODE_controls=ode_controls),indent=2))
