"""Exact Fierz, Ward, spin-sum and kaon/QCD certificates for VIII."""
from matching_model_VIII import *
from conversion_model_VII import unitary
baseline()
zero=s.zeros(2);eye=s.eye(2);pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
gamma=[s.diag(1,1,-1,-1)]+[zero.row_join(x).col_join((-x).row_join(zero)) for x in pauli]
g5=s.simplify(s.I*gamma[0]*gamma[1]*gamma[2]*gamma[3]);PL=(s.eye(4)-g5)/2;PR=(s.eye(4)+g5)/2
metric=[1,-1,-1,-1];residuals={}
for name,X,Y,fac in [('LL',PL,PL,-1),('RR',PR,PR,-1),('LR',PL,PR,2),('RL',PR,PL,2)]:
    residual=[]
    for a in range(4):
      for b in range(4):
       for c in range(4):
        for d in range(4):
         lhs=sum(metric[mu]*(gamma[mu]*X)[a,b]*(gamma[mu]*Y)[c,d] for mu in range(4))
         rhs=fac*(sum(metric[mu]*(gamma[mu]*X)[a,d]*(gamma[mu]*Y)[c,b] for mu in range(4)) if name in ['LL','RR'] else Y[a,d]*X[c,b])
         residual.append(s.simplify(lhs-rhs))
    residuals[name]=max(abs(z) for z in residual)
    assert residuals[name]==0,(name,residuals[name])
# Raw matrix identities acquire one minus sign when Grassmann fields are reordered.
M,mi,mj,k=s.symbols('mP mi mj k',real=True,positive=True)
E1=(M*M+mi*mi-mj*mj)/(2*M);E2=(M*M+mj*mj-mi*mi)/(2*M)
k2=(M*M-(mi+mj)**2)*(M*M-(mi-mj)**2)/(4*M*M)
U=E1*gamma[0]-k*gamma[3]+mi*s.eye(4);VV=E2*gamma[0]+k*gamma[3]-mj*s.eye(4)
traceS=s.factor(s.trace(U*VV).subs(k*k,k2));traceP=s.factor(s.trace(U*g5*VV*(-g5)).subs(k*k,k2))
traceSP=s.simplify(s.trace(U*VV*(-g5)));tracePS=s.simplify(s.trace(U*g5*VV))
assert s.simplify(traceS-2*(M*M-(mi+mj)**2))==0
assert s.simplify(traceP-2*(M*M-(mi-mj)**2))==0 and traceSP==tracePS==0
LL,RR,LR,RL,H,r=s.symbols('LL RR LR RL H r');S,P=s.symbols('S P')
wl=mi*(S-P)/2-mj*(S+P)/2;wr=mi*(S+P)/2-mj*(S-P)/2
amp=s.expand(-LL*wl+RR*wr+2*r*H*(LR*(S-P)/2-RL*(S+P)/2))
sexpect=(mi-mj)*(RR-LL)+2*r*H*(LR-RL);pexpect=(mi+mj)*(LL+RR)-2*r*H*(LR+RL)
assert s.expand(2*amp-sexpect*S-pexpect*P)==0
# The scalar/vector term vanishes when final masses are equal; mixed chirality need not.
assert s.expand(sexpect.subs({mi:mj,LR:0,RL:0}))==0
ss,cc=s.symbols('s c',real=True)
la=s.Matrix([[ss,cc,0],[-cc,ss,0],[0,0,1]]);ra=s.Matrix([[cc,ss,0],[-ss,cc,0],[0,0,1]])
def sysp(a,b):
    z={'LL':la[a,1]*la[b,0]/2,'RR':ra[a,1]*ra[b,0]/2,'LR':la[a,1]*ra[b,0]/2,'RL':ra[a,1]*la[b,0]/2}
    sub={LL:z['LL'],RR:z['RR'],LR:z['LR'],RL:z['RL']}
    return s.Matrix([sexpect.subs(sub),pexpect.subs(sub)])
spKL=s.simplify((sysp(1,0)+sysp(0,1))/s.sqrt(2))
assert s.simplify(spKL[0]-(mi-mj)*(cc*cc-ss*ss)/s.sqrt(2))==0 and spKL[1]==0
# Zero-mass identity alignment gives the independently published normalization.
c0=products(np.eye(3),np.eye(3),1,0,0,1)
one,_=sp_coefficients(c0,0.,0.,1.);rev,_=sp_coefficients(products(np.eye(3),np.eye(3),0,1,0,1),0.,0.,1.)
normalization=2*width((one+rev)/np.sqrt(2),1.,1.,0.,0.,1.)/(1/(32*np.pi))
assert abs(normalization-1)<1e-13
rng=np.random.default_rng(20260920);tests=[]
for it in range(20):
    L=unitary(rng.normal(size=9));R=unitary(rng.normal(size=9));qa=rng.normal(size=3);ell=rng.normal(size=3)
    L2=np.exp(1j*qa)[:,None]*L*np.exp(-1j*ell)[None,:];R2=np.exp(1j*qa)[:,None]*R*np.exp(-1j*ell)[None,:]
    mass,f,_,mq,a,b=MESONS['K'];ab,_=oriented(L,R,a,b,0,1,mass,mq,1.7);ba,_=oriented(L,R,b,a,0,1,mass,mq,1.7)
    ab2,_=oriented(L2,R2,a,b,0,1,mass,mq,1.7);ba2,_=oriented(L2,R2,b,a,0,1,mass,mq,1.7)
    p=(1+.003j)/np.sqrt(2*(1+.003**2));q=(1-.003j)/np.sqrt(2*(1+.003**2))
    co=p*ab+q*ba;orth=-q.conjugate()*ab+p.conjugate()*ba
    shifted=p*np.exp(-1j*(qa[a]-qa[b]))*ab2+q*np.exp(1j*(qa[a]-qa[b]))*ba2
    rephase=np.linalg.norm(shifted-co*np.exp(1j*(ell[0]-ell[1])))/max(np.linalg.norm(co),1e-30)
    normres=abs(np.linalg.norm(co)**2+np.linalg.norm(orth)**2-np.linalg.norm(ab)**2-np.linalg.norm(ba)**2)/(np.linalg.norm(ab)**2+np.linalg.norm(ba)**2)
    tests.append(dict(rephase=rephase,coherent_norm=normres))
assert max(max(z.values()) for z in tests)<1e-11
mx=matching_scale();scales=[2.,3.,4.18,20.,91.1876,172.5,1000.,mx]
rg=[]
for mu in scales:
    comp=abs(scalar_run(mu,mx)-scalar_run(mu,91.1876)*scalar_run(91.1876,mx))
    inv=abs(scalar_run(mu,mx)*scalar_run(mx,mu)-1)
    # Both mass and scalar Wilson coefficient obey the same running law.
    c_at_mu=scalar_run(mu,mx);m_at_mu=.093*scalar_run(mu,2.)
    invariant=abs(c_at_mu/m_at_mu-scalar_run(2.,mx)/.093)/(scalar_run(2.,mx)/.093)
    rg.append(dict(mu_GeV=mu,alpha_s=alpha_s(mu),scalar_factor=scalar_run(mu,mx),composition=comp,inverse=inv,invariant=invariant))
assert max(max(z[k] for k in ['composition','inverse','invariant']) for z in rg)<1e-11
out=dict(fierz_raw_tensor_residuals=residuals,operator_fierz_coefficients={'LL':1,'RR':1,'LR':-2,'RL':-2},trace_scalar=str(traceS),trace_pseudoscalar=str(traceP),trace_interference=[str(traceSP),str(tracePS)],scalar_coefficient=str(sexpect),pseudoscalar_coefficient=str(pexpect),coherent_family_coefficients=spKL,identity_kaon_normalization_ratio=normalization,rephasing_tests=tests,QCD=rg,w_GeV=8000.,MX_GeV=mx,alpha_s_input=alpha_s(I['mu0']),M1_pass=True,M2_pass=True,M3_QCD_pass=True,M4_algebra_pass=True)
dump('matching_VIII_certificates.json',out);dump('matching_VIII_dirac_matrices.json',dict(gamma=gamma,gamma5=g5,PL=PL,PR=PR))
print('FIERZ_4_TIMES_256_RESIDUALS',residuals)
print('SPIN_SUM_SCALAR',traceS,'SPIN_SUM_PSEUDOSCALAR',traceP,'INTERFERENCE',traceSP,tracePS)
print('COHERENT_OLD_FAMILY',spKL)
print('IDENTITY_KAON_NORMALIZATION_RATIO',normalization)
print('MAX_REPHASING_AND_COHERENCE_RESIDUAL',max(max(z.values()) for z in tests))
print('QCD_RUNNING',json.dumps(rg,indent=2));print('MATCHING_SCALE_GEV',mx)
print('M1_MATCHING_PASS M2_COHERENCE_PASS M3_QCD_PASS M4_ALGEBRA_PASS')
print('MATCHING_ALGEBRA_VIII_COMPLETED')
