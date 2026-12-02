import numpy as np, itertools
rng=np.random.default_rng(1)
def eta(n): return np.diag([1.]+[-1.]*(n-1))
def sob(n):
    g=eta(n);out=[]
    for a,b in itertools.combinations(range(n),2):
        E=np.zeros((n,n));E[a,b]=1;E[b,a]=-1;out.append(np.linalg.inv(g)@E)
    return out
def symb(n):
    B=[]
    for a in range(n):
        for b in range(a,n):
            E=np.zeros((n,n));E[a,b]=E[b,a]=1;B.append(E)
    return B
def altb(n):
    B=[]
    for a,b in itertools.combinations(range(n),2):
        E=np.zeros((n,n));E[a,b]=1;E[b,a]=-1;B.append(E)
    return B
def co(M,B):
    A=np.array([b.ravel() for b in B]).T
    return np.linalg.lstsq(A,M.ravel(),rcond=None)[0]
def rep(L,B): return np.array([co(-(L.T@b+b@L),B) for b in B]).T
def little(n,k):
    bs=sob(n); A=np.array([(L.T@k) for L in bs]).T
    u,s,vt=np.linalg.svd(A); ns=vt[np.sum(s>1e-9):]
    return [sum(c*L for c,L in zip(v,bs)) for v in ns]
def C1(n,k):
    S,Al=symb(n),altb(n); lit=little(n,k)
    ds,dd=len(S),len(Al); rows=[]
    for L in lit:
        RS,RA=rep(L,S),rep(L,Al)
        rows.append(np.kron(np.eye(dd),RS.T)-np.kron(RA,np.eye(ds)))  # vec(M) row-major
    for a in range(n):
        xi=np.zeros(n);xi[a]=1;v=co(np.outer(k,xi)+np.outer(xi,k),S)
        rows.append(np.kron(np.eye(dd),v[None,:]))
    A=np.vstack(rows); s=np.linalg.svd(A,compute_uv=False)
    return int(np.sum(s<1e-8))+max(0,A.shape[1]-len(s))
for n,k in [(6,np.array([3.,1,1,0,1,0])),(6,np.array([1.,2,0,1,1,0])),(4,np.array([3.,1,1,0])),(3,np.array([2.,1,0]))]:
    print("n",n,"k",k,"dim gauge-inv equivariant maps",C1(n,k))
# Lemma G (i): N_k cap N_xi for random independent null k, xi in n=4
def nullv():
    v=rng.normal(size=3);v/=np.linalg.norm(v);return np.r_[1.,v]
S=symb(4)
for t in range(3):
    k,x=nullv(),nullv()
    Nk=np.array([co(np.outer(k,e)+np.outer(e,k),S) for e in np.eye(4)]).T
    Nx=np.array([co(np.outer(x,e)+np.outer(e,x),S) for e in np.eye(4)]).T
    r=np.linalg.matrix_rank(np.hstack([Nk,Nx]),1e-9)
    print("dim N_k cap N_xi =",4+4-r)
