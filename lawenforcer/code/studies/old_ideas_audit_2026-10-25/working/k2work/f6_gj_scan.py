"""F6: can a PS Clebsch pattern ((1,2,2) -> 1, (15,2,2) -> -3 per entry) keep th_l^L ~ th_d^R (the reactor relation)
while giving m_mu/m_e ~ 9-10 m_s/m_d?  Down 2x2 block M_d=[[0,a],[b,c]] fixed by th_d^L = th_C and m_d/m_s = 1/19.95.
Lepton M_l = (K o M_d)^T with Clebsch K_ij in {1,-3} entrywise (8 patterns for the 3 nonzero entries)."""
import numpy as np, itertools, math
sC=0.2250; thC=math.asin(sC); r=1/19.95
def angles(M):
    U,s,Vh=np.linalg.svd(M)       # M = U diag(s) Vh ; s descending
    thL=math.atan2(abs(U[1,1]),abs(U[0,1]))   # 2nd-gen admixture of the light left state
    V=Vh.conj().T; thR=math.atan2(abs(V[1,1]),abs(V[0,1]))
    return thL,thR,s[1]/s[0]
# solve for a,b (c=1): th_L=thC, s1/s2 = r
from scipy.optimize import fsolve
def eq(p):
    a,b=p; thL,thR,rat=angles(np.array([[0,a],[b,1.0]])); return [thL-thC, rat-r]
a,b=fsolve(eq,[0.22,0.22])
Md=np.array([[0,a],[b,1.0]]); thL,thR,rat=angles(Md)
print('down block a=%.4f b=%.4f c=1: thL=%.3f deg (thC=%.3f) thR=%.3f deg m_d/m_s=%.4f'%(a,b,math.degrees(thL),math.degrees(thC),math.degrees(thR),rat))
print('pattern K(12,21,22) | lepton thL (deg) | sin^2 th13=(1/2)sin^2 thL | m_mu/m_e | (m_mu/m_e)/(m_s/m_d)')
for K in itertools.product((1,-3),repeat=3):
    Ml=np.array([[0,K[0]*a],[K[1]*b,K[2]*1.0]]).T
    tl,tr_,rl=angles(Ml)
    print('  %-12s | %7.3f | %.5f | %7.1f | %5.2f'%(K,math.degrees(tl),0.5*math.sin(tl)**2,1/rl,(1/rl)*r))
print('observed: sin^2 th13 ~ 0.0220, m_mu/m_e = 206.8, ratio to m_s/m_d = %.2f'%(206.77*r))
