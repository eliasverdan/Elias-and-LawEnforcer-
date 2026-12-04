# Fibre/majorant modes vs the u(8)-adjoint channels of G = HH^dag (31 Oct 2026).
# Cl(10) Euclidean model (signature signs do not change Clebsch content). Index a=0..5 (V+, so(6)), i=6..9 (V-, so(4)).
import numpy as np, itertools
np.random.seed(1)
s0=np.eye(2);sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1.,-1]).astype(complex)
def kron(*m):
    r=np.eye(1)
    for x in m: r=np.kron(r,x)
    return r
G=[]
for k in range(5):
    G.append(kron(*([sz]*k+[sx]+[s0]*(4-k)))); G.append(kron(*([sz]*k+[sy]+[s0]*(4-k))))
G=[g.astype(complex) for g in G]
G6=np.eye(32,dtype=complex)
for a in range(6): G6=G6@G[a]
G4=np.eye(32,dtype=complex)
for a in range(6,10): G4=G4@G[a]
G11=G6@G4; c=1j**5; G11=G11*(1/ (c)) if not np.allclose(G11@G11,np.eye(32)) else G11
# Weyl 16 then split by so(4) chirality
w,U=np.linalg.eigh((G11+G11.conj().T)/2); W=U[:,w>0]
g4=W.conj().T@G4@W; g4=(g4+g4.conj().T)/2 if np.allclose(g4,g4.conj().T) else g4/1j
w4,U4=np.linalg.eigh((g4+g4.conj().T)/2)
R=W@U4[:,w4>0]; L=W@U4[:,w4<0]          # two 8-dim blocks; one is (4,2,1), other (4bar,1,2)
# identify carrier on which so(4) acts through one su(2) only: su(2)_L x su(2)_R generators
gen=lambda a,b:0.5*G[a]@G[b]
so4=[gen(i,j) for i,j in itertools.combinations(range(6,10),2)]
def rank_action(P):
    return np.linalg.matrix_rank(np.array([ (P.conj().T@g@P).ravel() for g in so4]),1e-8)
print("so(4) generator rank on blocks R,L:",rank_action(R),rank_action(L),"(3 = one su(2) acts)")
P=R   # C^8 carrier; by symmetry either block gives the same Clebsches (Z2 swaps L<->R)
su4=[P.conj().T@gen(a,b)@P for a,b in itertools.combinations(range(6),2)]
su2=[P.conj().T@g@P for g in so4]
# channel projectors on End(C^8) via adjoint Casimirs
def adjcas(gs):
    M=np.zeros((64,64),complex)
    for g in gs:
        A=np.kron(g,np.eye(8))-np.kron(np.eye(8),g.T); M+=A@A
    return -M
C4=adjcas(su4);C2=adjcas(su2)
print("Casimir eigenvalues su4:",np.unique(np.round(np.linalg.eigvalsh((C4+C4.conj().T)/2),6)),
      " su2:",np.unique(np.round(np.linalg.eigvalsh((C2+C2.conj().T)/2),6)))
e4,V4=np.linalg.eigh((C4+C4.conj().T)/2); e2,V2=np.linalg.eigh((C2+C2.conj().T)/2)
P4={k:V4[:,np.isclose(e4,k)]@V4[:,np.isclose(e4,k)].conj().T for k in np.unique(np.round(e4,6))}
P2={k:V2[:,np.isclose(e2,k)]@V2[:,np.isclose(e2,k)].conj().T for k in np.unique(np.round(e2,6))}
k4=sorted(P4);k2=sorted(P2)
chan={"(1,1,1)":P4[k4[0]]@P2[k2[0]],"(15,1,1)":P4[k4[1]]@P2[k2[0]],"(1,1,3)":P4[k4[0]]@P2[k2[1]],"(15,1,3)":P4[k4[1]]@P2[k2[1]]}
for n,p in chan.items(): print(n,"dim",round(np.trace(p).real))
def response(ops,name):
    # mass operator M2_{AB}(G) = 2 tr(G K_AB), K_AB = sym part of P^dag O_A^dag O_B P ; report which channels it sees
    n=len(ops); K=np.zeros((n,n,8,8),complex)
    for A in range(n):
        for B in range(n):
            K[A,B]=(P.conj().T@ops[A].conj().T@ops[B]@P); 
    K=(K+K.transpose(1,0,2,3))/2   # real boson: only the symmetric part survives
    out={}
    for nm,pr in chan.items():
        v=np.array([ (pr@K[A,B].T.ravel()) for A in range(n) for B in range(n)])  # vec(K^T) so <G,K> pairs
        out[nm]=np.linalg.norm(v)
    print(name,"| norm of mass-operator response per G channel:",{k:round(v,6) for k,v in out.items()})
    return K
vec6=[G[a] for a in range(6)]; vec4=[G[i] for i in range(6,10)]
Kv6=response(vec6,"metric fibre V+ = (6,1,1) [Clifford mult.]")
Kv4=response(vec4,"metric fibre V- = (1,2,2) [Clifford mult.]")
pmod=[1j*G[a]@G[i] for a in range(6) for i in range(6,10)]
Kp=response(pmod,"majorant modulus p = (6,2,2) [so(6,4) noncompact gen.]")
# linear couplings: rep content check (B-L quadrality / SU(2)_L) recorded in REPORT; here: one-loop quartic Clebsch
def quartic_form(K,G_):
    M2=np.array([[2*np.trace(G_@K[A,B]).real for B in range(K.shape[1])] for A in range(K.shape[0])]); return np.trace(M2@M2)
def rand_in(pr):
    X=(pr@np.random.randn(64)+1j*pr@np.random.randn(64)).reshape(8,8); X=(X+X.conj().T)/2
    return X/np.linalg.norm(X)
print("Tr_phi (dM^2)^2 per unit-HS G in each channel (p-modulus):")
for nm,pr in chan.items():
    vals=[quartic_form(Kp,rand_in(pr)) for _ in range(3)]; print("  ",nm,np.round(vals,6))
# rank-one checks: |G_153|^2 at D5 and E
def comps(H):
    Gm=H@H.conj().T; Gm=Gm/np.trace(Gm); g=Gm.T.ravel()
    return {nm:np.real(np.vdot(g,pr@g)) for nm,pr in chan.items()}
# build product (D5-type) and entangled lines in carrier: find su(2) acting on C^8 as 1x2 via tensor structure: use rank-one H = v v^T
# D5: v a joint highest-weight vector (Cartan eigenvector); E: generic su(2)-singlet-entangled; test via |G_153|^2 numerically
H3=[P.conj().T@g@P for g in so4]
# weak marginal purity proxy: <v|J|v>^2 summed ; product lines maximise it
best=None
for t in range(400):
    v=np.random.randn(8)+1j*np.random.randn(8); v/=np.linalg.norm(v)
    cc=comps(np.outer(v,v)); 
    if best is None or cc["(15,1,3)"]<best[1]["(15,1,3)"]: best=(v,cc)
print("min |G_153|^2 over 400 random rank-one lines:",round(best[1]["(15,1,3)"],4),"(D5 value 3/8 = 0.375; E 3/4)")
