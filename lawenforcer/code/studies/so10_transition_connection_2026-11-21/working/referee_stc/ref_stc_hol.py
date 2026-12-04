# Referee STC: holonomy (not just curvature at one point) of the densitised fibre LC.
# EXPECTATION (before run): curvature at a point spans 36 = so(9) because the densitised metric is a metric CONE
# over SL(4)/SO(4) (radial r ~ |det g|^{s/2}); R(radial, .) = 0. Transporting curvature from other points back
# to I should add the missing 9 directions: holonomy 45 = so(10) (definite, lam>-1/4), so(9,1) at lam=-1/2 Eucl.
import numpy as np, itertools, importlib.util, sys, os
sp=importlib.util.spec_from_file_location("r",os.path.join(os.path.dirname(__file__),"ref_stc.py"))
src=open(sp.origin).read().split('I=np.eye(4)')[0]; ns={}; exec(src,ns)
G,Gam,Riem,span_dim,lie_closure,basis,N,mat=[ns[k] for k in "G Gam Riem span_dim lie_closure basis N mat".split()]
def transport(g0,g1,lam,s,steps=40):
    P=np.eye(N); d=g1-g0; dx=np.array([np.sum(d*B) for B in basis])
    f=lambda t,P: -np.einsum('kab,a,bl->kl',Gam(g0+t*d,lam,s),dx,P)
    h=1/steps; t=0
    for _ in range(steps):
        k1=f(t,P);k2=f(t+h/2,P+h/2*k1);k3=f(t+h/2,P+h/2*k2);k4=f(t+h,P+h*k3); P=P+h/6*(k1+2*k2+2*k3+k4); t+=h
    return P  # maps T_{g0} -> T_{g1}
def norm_mats(g,R):
    Gm=G(g,lam,s); w,V=np.linalg.eigh(Gm); S=V@np.diag(np.sqrt(abs(w)))@V.T; J=V@np.diag(np.sign(w))@V.T
    return S,J
rng=np.random.default_rng(1)
I=np.eye(4)
for lam in [0.0,1.0,-0.5]:
    for s in [0.5,0.0]:
        mats=[]
        R0=Riem(I,lam,s); mats+=[R0[:,:,a,b] for a in range(N) for b in range(a+1,N)]
        for q in range(3):
            A=rng.normal(size=(4,4))*0.3; g1=I+A@A.T+0.2*I
            P=transport(I,g1,lam,s); Pi=np.linalg.inv(P); R1=Riem(g1,lam,s)
            mats+=[Pi@R1[:,:,a,b]@P for a in range(N) for b in range(a+1,N)]
        S,J=norm_mats(I,None); Si=np.linalg.inv(S)
        mats=[S@M@Si for M in mats]; mats=[0.5*(M-J@M.T@J) for M in mats]
        print(f"lam={lam} s={s}: span={span_dim(mats)[0]} generated hol lower bound={lie_closure(mats)}")
