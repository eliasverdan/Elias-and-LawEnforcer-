# explicit X-charged invariants (R^4, L^4, R^2 L^2): gauge invariance check and parity behaviour
import numpy as np
import model as m
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
tau = [s @ m.EPS/np.sqrt(2) for s in sig]
def vec(H): return [np.einsum('ij,aibj->ab', t.conj(), H) for t in tau]
def c22(A, B): return (np.linalg.det(A+B)+np.linalg.det(A-B))/2-np.linalg.det(A)-np.linalg.det(B)
def J4(H):
    R = vec(H); return sum(np.linalg.det(r) for r in R)+sum(c22(R[a], R[b]) for a in range(3) for b in range(a+1, 3))/3
def J22(HR, HL):
    R = vec(HR); L = vec(HL); return sum(c22(r, l) for r in R for l in L)
def allJ(x):
    HR, HL, Ph = m.fields(x); return np.array([J4(HR), J4(HL), J22(HR, HL)])
rng = np.random.default_rng(0); x = rng.normal(size=m.NX)
from scipy.linalg import expm
worst = 0
for th in m.THETAS:
    xg = expm(0.7*th) @ x
    worst = max(worst, np.max(np.abs(allJ(xg)-allJ(x))/np.abs(allJ(x))))
print("values:", allJ(x)); print("max relative change under finite gauge transformations exp(0.7 theta_A):", worst)
print("under P (R<->L, Phi->Phi^dag):", allJ(m.PMAT @ x), " -> J_R4 <-> J_L4, J_RRLL -> J_RRLL")
# X-charge check: phase rotation of R and L by e^{ia}: J -> e^{4ia} J
HR, HL, Ph = m.fields(x); a = 0.3
print("phase check:", J4(np.exp(1j*a)*HR)/J4(HR), np.exp(4j*a))
print("=> the 6 real X-charged invariants are Re/Im of J_R4, J_L4, J_RRLL; P-even: Re,Im(J_R4+J_L4), Re,Im J_RRLL = 4; P-odd 2")
print("=> gauge + P: 21 + 4 = 25 P-even real quartic invariants out of 43")
