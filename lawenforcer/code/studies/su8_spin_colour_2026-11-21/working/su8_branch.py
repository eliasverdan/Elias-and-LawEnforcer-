# SU8 scoping computations.
# RUN 2: fixed adrep (commutator of hermitians is antihermitian; multiply by i). First run gave all-zero Casimirs.
# EXPECTED (written before first run): adjoint 63 -> (3,1)+(1,15)+(3,15) [no (1,1): protocol's list has one too many];
# V=(8,2,1)+(8b,1,2) -> (2,4,2,1)+(2,4b,1,2) = (2,16); su(8) cubic anomaly over V = 0;
# any real form R of sl(8,C) meets span_C(sigma x 1) in real dim <= 3 (so no SL(2,C) inside R);
# compact su(8) Killing form negative-definite on all pieces; sl(8,C) viewed as real: signature (63,63), on (3,15) (45,45);
# soldering-type vev e = sigma_i x 1_4 gives mass to (3,1)+(3,15) (48), leaves su(4) (15) massless.
import numpy as np, itertools
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
def gellmann(n):
    G=[]
    for i in range(n):
        for j in range(i+1,n):
            m=np.zeros((n,n),complex);m[i,j]=m[j,i]=1;G.append(m)
            m=np.zeros((n,n),complex);m[i,j]=-1j;m[j,i]=1j;G.append(m)
    for k in range(1,n):
        m=np.zeros((n,n),complex)
        for i in range(k):m[i,i]=1
        m[k,k]=-k;G.append(m*np.sqrt(2/(k*(k+1))))
    return G
T4=gellmann(4); I2=np.eye(2); I4=np.eye(4)
J=[np.kron(x,I4)/2 for x in s]          # su(2)_grav
C=[np.kron(I2,t)/2 for t in T4]          # su(4)
# adjoint basis of su(8) (hermitian traceless)
H8=gellmann(8)
def vec(M): return np.concatenate([M.real.ravel(),M.imag.ravel()])
B=np.array([vec(h) for h in H8]).T
def adrep(X):
    return np.array([np.linalg.lstsq(B,vec(1j*(X@h-h@X)),rcond=None)[0] for h in H8]).T
# Casimirs on adjoint
cJ=sum(adrep(x)@adrep(x) for x in J); cC=sum(adrep(x)@adrep(x) for x in C)
cJ=np.real(cJ);cC=np.real(cC)
w=np.linalg.eigvals(cJ+1000*cC)  # simultaneous: decode
pairs={}
# joint eigen via cJ eigvecs then cC
ev,U=np.linalg.eig(cJ)
for val in sorted(set(np.round(ev.real,6))):
    P=U[:,np.abs(ev-val)<1e-6]
    sub=np.linalg.lstsq(P,cC@P,rcond=None)[0]
    for v2 in np.round(np.linalg.eigvals(sub).real,6):
        pairs[(val,v2)]=pairs.get((val,v2),0)+1
print("adjoint (C2_su2, C2_su4): multiplicity",pairs)
print("  j(j+1)=2 -> spin1 (3); su4 C2 for 15 with this norm = 4 (check), 0 -> singlet")
# cubic anomaly of su(8) over V: 2 copies of 8, 2 copies of 8bar
def d(rep,a,b,c): return np.trace(rep[a]@(rep[b]@rep[c]+rep[c]@rep[b])).real
R8=[h/2 for h in H8]; R8b=[-h.conj()/2 for h in H8]
mx=max(abs(2*d(R8,a,b,c)+2*d(R8b,a,b,c)) for a,b,c in itertools.combinations(range(63),3) if (a+b+c)%7==0)
print("max |su(8) cubic anomaly| over V (sample):",mx)
# real-form argument: Killing signature on pieces
def sig(M):
    e=np.linalg.eigvalsh((M+M.T)/2);return (int((e>1e-9).sum()),int((e<-1e-9).sum()))
gens_31=[1j*x for x in J]; gens_115=[1j*x for x in C]
gens_315=[1j*np.kron(a,t)/2 for a in s for t in T4]
for nm,g in [("(3,1)",gens_31),("(1,15)",gens_115),("(3,15)",gens_315)]:
    K=np.array([[np.trace(a@b).real for b in g] for a in g]); print("compact su(8) tr-form on",nm,sig(K))
# sl(8,C) as real: generators X and iX, form Re tr
for nm,g in [("(3,1)",gens_31),("(3,15)",gens_315)]:
    gg=g+[1j*x for x in g]
    K=np.array([[np.trace(a@b).real for b in gg] for a in gg]); print("sl(8,C)_R Re-tr form on",nm,sig(K))
# soldering vev masses: M2_ab = sum_i tr([X_a,E_i]^dag [X_b,E_i]) with E_i = sigma_i x 1
E=[np.kron(x,I4) for x in s]
Xs=[1j*h/2 for h in H8]
M2=np.array([[sum(np.trace((Xa@e-e@Xa).conj().T@(Xb@e-e@Xb)).real for e in E) for Xb in Xs] for Xa in Xs])
ev=np.round(np.linalg.eigvalsh(M2),6); vals,counts=np.unique(ev,return_counts=True)
print("soldering-vev mass^2 spectrum:",dict(zip(vals,counts)))
