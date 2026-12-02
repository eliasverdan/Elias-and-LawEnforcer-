# Restrict several SU(4)xSU(2)_R quartic invariants of H in Sym^2(C^4 x C^2) to the composite cone
# H_(Ia),(Jb) = X_(Ja) X_(Ib), X = x e4 e0^T + y e1 e1^T, and fit alpha z^4 + eta z^2 d + kappa d^2.
import numpy as np, itertools
def H_of_X(X):
    H = np.zeros((4,2,4,2), complex)
    for I,a,J,b in itertools.product(range(4),range(2),range(4),range(2)):
        H[I,a,J,b] = X[J,a]*X[I,b]
    return H
def invariants(H):
    M = H.reshape(8,8)
    P = M.conj().T @ M                      # 8x8, indices (J b),(J' b')
    P4 = P.reshape(4,2,4,2)
    A = np.einsum('iaja->ij', P4)           # colour reduced (trace over SU(2)_R)
    B = np.einsum('iaib->ab', P4)           # SU(2)_R reduced (trace over colour)
    out = {}
    out['single tr(PP)'] = np.trace(P@P).real
    out['double (trP)^2'] = np.trace(P).real**2
    out['colour-partial tr(A A)'] = np.trace(A@A).real
    out['weak-partial tr(B B)'] = np.trace(B@B).real
    # "symmetric-part" invariant: |tr(H H^T-type)|: sum_{IaJb} H_IaJb H_JbIa^* is just trP since H symmetric; use
    # contraction on the colour pair inside H: C_(a b) = sum_I H_(I a)(I b)  (colour-singlet part, SU(2)_R x SU(2)_R)
    C = np.einsum('iaib->ab', H)
    out['|colour contraction of H|^4'] = (np.trace(C.conj().T@C).real)**2
    return out
def fit(name_fn):
    rows=[]; vals=[]
    rng=np.random.default_rng(1)
    for _ in range(12):
        x,y = rng.uniform(0.2,1.5,2)
        X=np.zeros((4,2),complex); X[3,0]=x; X[0,1]=y
        z=x*x+y*y; d=x*x*y*y
        rows.append([z**4, z*z*d, d*d]); vals.append(name_fn(H_of_X(X)))
    sol,res,_,_=np.linalg.lstsq(np.array(rows),np.array(vals),rcond=None)
    resid=np.max(np.abs(np.array(rows)@sol-np.array(vals)))
    return sol,resid
names = list(invariants(H_of_X(np.eye(4,2))).keys())
for n in names:
    sol,r = fit(lambda H,n=n: invariants(H)[n])
    print(f"{n:32s} alpha={sol[0]:+.4f} eta={sol[1]:+.4f} kappa={sol[2]:+.4f}  resid={r:.1e}")
# check majorization claim: rank-one spectrum majorizes others at fixed z
x,y=0.8,0.6; z=x*x+y*y
spec=np.sort([x**4,x*x*y*y,x*x*y*y,y**4])[::-1]; r1=np.array([z*z,0,0,0])
print('sum spec',spec.sum(),'z^2',z*z,' partial sums',np.cumsum(spec),'<=',np.cumsum(r1))
# MAC Casimirs
def c2_sun(N,kind):
    return {'fund':(N*N-1)/(2*N),'sym':(N-1)*(N+2)/N,'anti':(N+1)*(N-2)/N,'sing':0.0}[kind]
for N,lab in [(4,'SU(4)'),(2,'SU(2)_R')]:
    f=c2_sun(N,'fund')
    print(lab,'attraction 2C2(f)-C2(sym)=',2*f-c2_sun(N,'sym'),' 2C2(f)-C2(anti)=',2*f-c2_sun(N,'anti'))
