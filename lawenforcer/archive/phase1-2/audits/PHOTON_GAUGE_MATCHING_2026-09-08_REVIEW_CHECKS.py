"""Independent photon threshold review: actual arrays, heat weight, selector control."""
from pathlib import Path
import importlib.util, json, hashlib, math
import numpy as np
import sympy as s

root=Path(__file__).resolve().parent
cardpath=root/'GATE761A_SYNTHETIC_VALIDATION_CARD.json'
card=json.loads(cardpath.read_text(encoding='utf-8'))
sp=importlib.util.spec_from_file_location('independent_photon_gauge',root/'GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py')
g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g)
arr=g.electroweak_arrays(card,2/3)
slots=list(range(13))+[17]
R=np.eye(18)[:,slots]
j=R.T@g.electroweak_junction_embedding(0)
Zi=np.linalg.inv(R.T@arr['Z_j0']@R)
B=Zi-Zi@j@np.linalg.solve(j.T@Zi@j,j.T@Zi)
charged=[0,1,3,4,7,8,10,11]
Bc=B[np.ix_(charged,charged)]
jc=j[np.ix_(charged,[0,1])]
checks={}
def ck(name,test):
    checks[name]=bool(test)
    assert test,name
ck('charged_B_has_rank_six_real',np.linalg.matrix_rank(Bc,tol=1e-8)==6)
ck('charged_kernel_is_common_weak_pair',np.linalg.norm(Bc@jc)<1e-10)
ck('all_nonzero_charged_B_eigenvalues_positive',np.linalg.eigvalsh(Bc)[2]>0)
ck('charged_complement_decouples',np.linalg.norm(B[np.ix_(charged,[i for i in range(14) if i not in charged])])<1e-12)

# At zero base momentum eliminate the free long far trace. Its quadratic
# energy is rho/L times the squared far-Dirichlet projection of the J trace.
# Long charged cosets are H1,H2; charged J trace has only L1,L2,R1,R2.
embedding=np.zeros((11,8))
for col,idx in enumerate(charged):
    if idx>=7:embedding[idx-7,col]=1
rows=[]
for angle in [.23,.71,1.2,math.pi/2,2.1,2.9]:
    U=g.long_wilson_rotation(angle)
    P=U.T@np.diag([0]*6+[1]*4+[0])@U
    D=embedding.T@P@embedding/arr['ell_l']
    value=np.linalg.det(Bc+D)
    rows.append({'theta':angle,'real_determinant':value,'det_over_sin4':value/math.sin(angle)**4})
    ck('long_charged_DtN_rank_two_'+str(angle),np.linalg.matrix_rank(D,tol=1e-10)==2)
    ck('complex_sector_exponent_one_'+str(angle),abs(math.sqrt(value/np.linalg.det(Bc+embedding.T@(g.long_wilson_rotation(math.pi/2).T@np.diag([0]*6+[1]*4+[0])@g.long_wilson_rotation(math.pi/2))@embedding/arr['ell_l']))-math.sin(angle)**2)<1e-10)
ck('actual_matrix_determinant_sin4_real',max(x['det_over_sin4'] for x in rows)/min(x['det_over_sin4'] for x in rows)-1<1e-10)

# One complex charged vector, one complex Goldstone, two complex ghost
# determinants gives log det vector - log det scalar. The following a4
# coefficients multiply q^2 F_{mu nu} F_{mu nu}/(4 pi)^2.
scalar=-s.Rational(1,12)
vector=4*scalar+s.Rational(1,2)*4
net=vector-scalar
ck('vector_heat_5_over_3',vector==s.Rational(5,3))
ck('vector_minus_scalar_heat_7_over_4',net==s.Rational(7,4))
ck('threshold_Z_log_mass_squared_7_over_16pi2',4*net/s.Integer(16)==s.Rational(7,16))
ck('three_scalar_shortcut_has_wrong_sign',3*scalar<0<net)

# For constant transverse coset perturbation epsilon, reduction invariance
# gives w=cos(sqrt(theta^2+epsilon^2)). The exact second derivative at zero
# follows from the chain rule (theta>0). A selector is not generally inert.
t,ws,k=s.symbols('theta wstar kappa',positive=True,real=True)
wpp=-s.sin(t)/t
Vpp=2*k*(s.cos(t)-ws)*wpp
ck('selector_charged_Hessian_zero_at_its_minimum',s.simplify(Vpp.subs(ws,s.cos(t)))==0)
ck('fixed_selector_derivative_nonzero_at_minimum',s.simplify(s.diff(Vpp,t).subs(ws,s.cos(t)))==2*k*s.sin(t)**2/t)
ck('generic_offshell_selector_negative_control',abs(float(Vpp.subs({t:1.2,ws:0,k:1})))>.1)

# Independent real-coordinate consistent-mass finite-element check of the
# finite-p product. This is a convergence diagnostic, not the continuum proof.
sp2=importlib.util.spec_from_file_location('reviewed_photon_product',root/'PHOTON_GAUGE_MATCHING_2026-09-08_CHECKS.py')
gp=importlib.util.module_from_spec(sp2);sp2.loader.exec_module(gp)
def real_fe_product(N,p,theta):
    dim=16+10*(N-1)
    K=np.zeros((dim,dim));mass=np.zeros_like(K)
    K[:8,:8]=Bc
    short_nodes=[];long_nodes=[]
    s0=np.zeros((4,dim));s0[:,:4]=np.eye(4);short_nodes.append(s0)
    l0=np.zeros((6,dim));l0[:4,4:8]=np.eye(4);long_nodes.append(l0)
    offset=16
    for _ in range(N-1):
        sn=np.zeros((4,dim));sn[:,offset:offset+4]=np.eye(4);offset+=4;short_nodes.append(sn)
        ln=np.zeros((6,dim));ln[:,offset:offset+6]=np.eye(6);offset+=6;long_nodes.append(ln)
    sf=np.zeros((4,dim));sf[:,8:12]=np.eye(4);short_nodes.append(sf)
    lf=np.zeros((6,dim));longidx=[0,1,3,4,6,7]
    rot=g.long_wilson_rotation(theta)[np.ix_(longidx,longidx)]
    lf[:,12:16]=rot[:,:4];long_nodes.append(lf)
    for nodes,rho,length in [(short_nodes,4.,.25),(long_nodes,1.,1.)]:
        h=length/N
        for u,v in zip(nodes,nodes[1:]):
            difference=v-u;K[:]+=rho/h*difference.T@difference
            mass[:]+=rho*h/6*(2*u.T@u+u.T@v+v.T@u+2*v.T@v)
    return .5*(np.linalg.slogdet(K+p*p*mass)[1]-np.linalg.slogdet(K)[1])
fe=[]
exact_product=gp.ew_log_product(.7,1.)
for N in [4,8,16]:
    approx=real_fe_product(N,.7,1.)
    fe.append({'elements_per_edge':N,'real_FE_complex_log_product':approx,'difference_from_DtN':approx-exact_product})
ck('independent_real_FE_product_converges_to_DtN',all(abs(fe[i+1]['difference_from_DtN'])<abs(fe[i]['difference_from_DtN']) for i in range(2)))
ck('independent_real_FE_error_decreases_linearly',abs(fe[-1]['difference_from_DtN'])<.4*abs(fe[0]['difference_from_DtN']))
out={'status':'PASS','scope':'Independent exact heat/selector algebra plus floating actual-array transcription controls; no full fixed-action determinant or floating certification',
     'check_count':len(checks),'checks':checks,'actual_array_diagnostics':rows,'independent_real_FE_diagnostics':fe,'exact_DtN_complex_log_product':exact_product,
     'selector_charged_hessian':'-2*kappa*(cos(theta)-wstar)*sin(theta)/theta (common positive dimension factor omitted)',
     'input_sha256':{'card':hashlib.sha256(cardpath.read_bytes()).hexdigest(),
         'actual_gauge_assembly':hashlib.sha256((root/'GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py').read_bytes()).hexdigest()}}
Path(__file__).with_name('PHOTON_GAUGE_MATCHING_2026-09-08_REVIEW_RESULT.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'status':out['status'],'check_count':len(checks),'det_over_sin4':[x['det_over_sin4'] for x in rows]},indent=2))
