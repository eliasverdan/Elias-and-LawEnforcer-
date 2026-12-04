# Referee recomputation SU8. EXPECTATION (before first run):
# E1 adjoint 63 -> (3,1)+(1,15)+(3,15) dims 3,15,45, no (1,1).
# E2 V=(8,2,1)+(8bar,1,2) -> 16 states per spin component, SU(4)xSU2LxSU2R content 4,2,1 + 4bar,1,2.
# E3 cubic anomaly tr_V(X{Y,Z}) = 0 exactly (8 and 8bar cancel).
# E4 no nonzero sesquilinear invariant form, no antilinear (real/quaternionic) structure commuting with sl(2,C)x1 => no real form.
#    Dirac-type 8=(2+2bar)x2 DOES preserve a (4,4) Hermitian form (control).
# E5 Re tr on sl(2,C)x1 (3,3); on complexified (3,15) (45,45).
# E6 soldering mass^2: 48 nonzero equal, 15 zero.
import numpy as np, itertools
rng=np.random.default_rng(1)
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
I2,I4=np.eye(2),np.eye(4)
def su4basis():
    B=[]
    for i in range(4):
        for j in range(i+1,4):
            M=np.zeros((4,4),complex);M[i,j]=M[j,i]=1;B.append(M)
            M=np.zeros((4,4),complex);M[i,j]=-1j;M[j,i]=1j;B.append(M)
    for k in range(1,4):
        M=np.zeros((4,4),complex)
        for i in range(k):M[i,i]=1
        M[k,k]=-k;B.append(M/np.sqrt(k*(k+1)/2))
    return B
L4=su4basis()
A31=[np.kron(a,I4) for a in s];A115=[np.kron(I2,l) for l in L4];A315=[np.kron(a,l) for a in s for l in L4]
H=A31+A115+A315
M=np.array([h.flatten() for h in H]);print("E1 dims",len(A31),len(A115),len(A315),"rank",np.linalg.matrix_rank(M),"(63 expected)")
# casimirs via commutators
def ad(X,basis):
    Bm=np.array([b.flatten() for b in basis]).T
    return np.array([np.linalg.lstsq(Bm,(X@b-b@X).flatten(),rcond=None)[0] for b in basis]).T
c2=sum(ad(0.5*np.kron(a,I4),H)@ad(0.5*np.kron(a,I4),H) for a in s)
for name,blk,off in [("31",A31,0),("115",A115,3),("315",A315,18)]:
    print("E1 su2 C2 on",name,np.round(np.diag(c2)[off:off+len(blk)].real.mean(),6))
# E3 anomaly: V rep matrices: on 8 X, on 8bar -X^T; two copies each
gens=[1j*h for h in H] # antihermitian su(8)
mx=0
for _ in range(300):
    X,Y,Z=[sum(rng.normal()*g for g in gens) for _ in range(3)]
    a=2*np.trace(X@(Y@Z+Z@Y))+2*np.trace((-X.T)@((-Y.T)@(-Z.T)+(-Z.T)@(-Y.T)))
    mx=max(mx,abs(a))
print("E3 max anomaly",mx)
# E4 invariant sesquilinear form H: X^dag H + H X = 0 for X in sl(2,C)x1 (real span of s_a, i s_a)
def inv_forms(Xs,n):
    rows=[]
    for X in Xs:
        # linear map on vec(H) over R: split real/imag of H (2n^2 real unknowns)
        cols=[]
        for k in range(2*n*n):
            Hm=np.zeros(n*n,complex);Hm[k%(n*n)]=1 if k<n*n else 1j;Hm=Hm.reshape(n,n)
            R=X.conj().T@Hm+Hm@X;cols.append(np.concatenate([R.real.flatten(),R.imag.flatten()]))
        rows.append(np.array(cols).T)
    A=np.vstack(rows);return 2*n*n-np.linalg.matrix_rank(A,tol=1e-9)
sl2c_w=[np.kron(a,I4)*c for a in s for c in (1j,1)]
print("E4 dim invariant Hermitian/sesq forms, Weyl 2x4:",inv_forms(sl2c_w,8))
# antilinear J commuting: J conj(X) v ... X J = J conj(X): linear in J
def anti(Xs,n):
    rows=[]
    for X in Xs:
        cols=[]
        for k in range(2*n*n):
            Jm=np.zeros(n*n,complex);Jm[k%(n*n)]=1 if k<n*n else 1j;Jm=Jm.reshape(n,n)
            R=X@Jm-Jm@X.conj();cols.append(np.concatenate([R.real.flatten(),R.imag.flatten()]))
        rows.append(np.array(cols).T)
    return 2*n*n-np.linalg.matrix_rank(np.vstack(rows),tol=1e-9)
print("E4 dim commuting antilinear maps, Weyl 2x4:",anti(sl2c_w,8))
# control: Dirac (2 + 2bar) x 2 : X -> diag(x, -x^dag)
dir_=[np.kron(np.block([[x*c,np.zeros((2,2))],[np.zeros((2,2)),-(x*c).conj().T]]),I2) for x in s for c in (1j,1)]
n=inv_forms(dir_,8);print("E4 control Dirac(2+2bar)x2 invariant forms dim:",n)
# signature of a generic invariant Hermitian form for control: known gamma0 type -> (4,4)
G0=np.kron(np.block([[np.zeros((2,2)),I2],[I2,np.zeros((2,2))]]),I2)
print("E4 control gamma0 invariant:",max(np.abs(X.conj().T@G0+G0@X).max() for X in dir_),"sig",np.sum(np.linalg.eigvalsh(G0)>0),np.sum(np.linalg.eigvalsh(G0)<0))
# E5 Re tr on real span {T, iT}
def sig(blk):
    R=[b*c for b in blk for c in (1,1j)]
    G=np.array([[np.trace(x@y).real for y in R] for x in R]);e=np.linalg.eigvalsh(G)
    return (int((e>1e-9).sum()),int((e<-1e-9).sum()))
print("E5 sl(8,C)_R sig (3,1):",sig(A31)," (3,15):",sig(A315)," (1,15):",sig(A115))
# E6 soldering vev E_i = s_i x 1, mass^2 = sum_i |[X,E_i]|^2, X hermitian basis normalised tr X^2 = 1
Hn=[h/np.sqrt(np.trace(h@h).real) for h in H]
Mm=np.array([[sum(np.trace((x@E-E@x).conj().T@(y@E-E@y)).real for E in A31) for y in Hn] for x in Hn])
ev=np.round(np.linalg.eigvalsh(Mm),6);u,c=np.unique(ev,return_counts=True);print("E6 spectrum",dict(zip(u,c)))
