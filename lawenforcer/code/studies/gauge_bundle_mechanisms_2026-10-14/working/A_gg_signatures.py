# A2 check: signatures of (i) DeWitt form G_lam on Sym^2 at Minkowski for lam = 0, -1/2;
# (ii) the O(4,4) coset metric on (g,B) directions at the Minkowski point (generalised metric H = diag(g, g^-1)).
import numpy as np, itertools
eta = np.diag([-1.,1,1,1]); gi = np.linalg.inv(eta)
def basis_sym():
    out=[]
    for i in range(4):
        for j in range(i,4):
            h=np.zeros((4,4)); h[i,j]=h[j,i]=1; out.append(h)
    return out
def basis_asym():
    out=[]
    for i in range(4):
        for j in range(i+1,4):
            b=np.zeros((4,4)); b[i,j]=1; b[j,i]=-1; out.append(b)
    return out
def sig(M):
    w=np.linalg.eigvalsh((M+M.T)/2); return (int((w>1e-9).sum()), int((w<-1e-9).sum()), int((abs(w)<=1e-9).sum()))
for lam in (0.0,-0.25,-0.5):
    S=basis_sym(); M=np.array([[np.trace(gi@a@gi@b)+lam*np.trace(gi@a)*np.trace(gi@b) for b in S] for a in S])
    print("DeWitt lam=%5.2f on Sym^2 (10 dims): (+,-,0) ="%lam, sig(M))
# generalised metric H(g,B) = [[g - B g^-1 B, B g^-1],[-g^-1 B, g^-1]]; coset metric ~ -1/8 tr(dH^-1 dH) ~ tr(H^-1 dH H^-1 dH)
def H(g,B):
    gi=np.linalg.inv(g); return np.block([[g-B@gi@B, B@gi],[-gi@B, gi]])
dirs=[('g',h) for h in basis_sym()]+[('B',b) for b in basis_asym()]
eps=1e-5
H0=H(eta,np.zeros((4,4))); H0i=np.linalg.inv(H0)
dH=[]
for t,X in dirs:
    if t=='g': dH.append((H(eta+eps*X,np.zeros((4,4)))-H(eta-eps*X,np.zeros((4,4))))/(2*eps))
    else: dH.append((H(eta,eps*X)-H(eta,-eps*X))/(2*eps))
M=np.array([[np.trace(H0i@a@H0i@b) for b in dH] for a in dH])
print("O(4,4) coset metric tr(H^-1 dH H^-1 dH) on (g,B) (16 dims): (+,-,0) =", sig(M))
print("   g-block:", sig(M[:10,:10]), "  B-block:", sig(M[10:,10:]))
