import numpy as np, itertools
from math import comb
rng=np.random.default_rng(1)
idx=[(i,a) for i in range(4) for a in range(2)]
eps=np.array([[0,1],[-1,0]])
pairs=list(itertools.combinations(range(4),2))
def q(z): return np.array([z[i,0]*z[j,1]-z[i,1]*z[j,0] for i,j in pairs])
# (1) coefficient matching: symmetric 8x8 bilinears B with z^T B z in span(q) -> dimension
# map sym B (36 params) -> quadratic form coefficients (36 monomials); find those in span of q's
basis=[]
for A,B in itertools.combinations_with_replacement(range(8),2):
    M=np.zeros((8,8)); M[A,B]+=.5; M[B,A]+=.5; basis.append(M)
Qmat=[]
for (i,j) in pairs:
    M=np.zeros((8,8))
    for a in range(2):
        for b in range(2):
            M[idx.index((i,a)),idx.index((j,b))]+=eps[a,b]/2; M[idx.index((j,b)),idx.index((i,a))]+=eps[a,b]/2
    Qmat.append(M)
V=np.array([m[np.triu_indices(8)] for m in Qmat])
print("(1) rank of quadric span among 36 sym bilinears:",np.linalg.matrix_rank(V),"-> bracket uniquely eps_ab P_ij, other 30 components forced zero")
# (2) set-theoretic: 5 generic combos already cut out cone? sample z with L q(z)=0 via Newton from random points
L=rng.normal(size=(5,6))
def F(x): return L@q(x.reshape(4,2))
hits=[]
for t in range(200):
    x=rng.normal(size=8)
    for k in range(60):
        J=np.array([(F(x+1e-7*e)-F(x))/1e-7 for e in np.eye(8)]).T
        x=x-np.linalg.lstsq(J,F(x),rcond=None)[0]
    if np.linalg.norm(F(x))<1e-10:
        z=x.reshape(4,2); hits.append(np.linalg.norm(q(z))/np.linalg.norm(z)**2)
print("(2) 5 generic combos: solutions",len(hits)," max |q|/|z|^2 on them:",max(hits))
L4=rng.normal(size=(4,6)); 
def F4(x): return L4@q(x.reshape(4,2))
mx=0
for t in range(50):
    x=rng.normal(size=8)
    for k in range(60):
        J=np.array([(F4(x+1e-7*e)-F4(x))/1e-7 for e in np.eye(8)]).T
        x=x-np.linalg.lstsq(J,F4(x),rcond=None)[0]
    if np.linalg.norm(F4(x))<1e-10: mx=max(mx,np.linalg.norm(q(x.reshape(4,2)))/np.linalg.norm(x)**2)
print("   4 generic combos: max |q|/|z|^2 on zero set:",mx,"(nonzero -> larger locus; real z may miss complex lines)")
# (3) Hilbert series: A = C[z]/(minors), dim A_n = C(n+3,3)(n+1). Koszul: H_A(t) H_A!(-t)=1
N=8
HA=[comb(n+3,3)*(n+1) for n in range(N)]
inv=[1]+[0]*(N-1)
for n in range(1,N): inv[n]=-sum(HA[k]*inv[n-k] for k in range(1,n+1))
HAd=[(-1)**n*inv[n] for n in range(N)]
# U(super-translation): (1+t)^8/(1-t^2)^6
U=np.zeros(N); 
p=np.polynomial.polynomial
num=[comb(8,k) for k in range(9)]
den=[comb(5+m,5) if n%2==0 else 0 for n in range(N) for m in [n//2]]
U=np.convolve(num,den)[:N]
print("(3) H_{A!} from Koszul:",HAd)
print("    U(6D (1,0) translations):",list(U.astype(int)))
