# Conformal-factor operator from Polchinski/Maldacena, normalised so Ric=(D-1)g:
#   O_h = -Lap - 2(D-1)   (prefactor negative -> rotate h->i h; negative eigenvalues of O_h after rotation give factors of i)
# Modes with Laplacian eigenvalue lam < 2(D-1) are negative, = 2(D-1) are zero.
from math import comb
def sphere_modes(D, lmax=4, parity=None):
    out=[]
    for l in range(lmax+1):
        if parity=='even' and l%2: continue
        lam=l*(l+D-1)
        deg=comb(l+D,D)-comb(l+D-2,D) if l>=2 else (1 if l==0 else D+1)
        out.append((l,lam,deg))
    return out
for D in (2,3,4,5,6):
    thr=2*(D-1)
    for name,par in (('S^%d'%D,None),('RP^%d'%D,'even')):
        neg=sum(d for l,lam,d in sphere_modes(D,6,par) if lam<thr)
        zero=sum(d for l,lam,d in sphere_modes(D,6,par) if lam==thr)
        print(f"{name:6s} threshold {thr:2d}: negative modes {neg} (phase i^{neg}), zero modes {zero}")
# D=4 non-round Einstein spaces, Ric=3g
print("CP2 (Ric=3g): lambda1 = 6, multiplicity 8 -> zero modes of O_h: 8; threshold 6")
print("S2xS2 (Ric=3g, r^2=1/3): lambda1 = 2/r^2 = 6, multiplicity 3+3=6 -> zero modes: 6")
print("RP4: first nonzero eigenvalue (l=2) =", 2*(4+1), "> 6 -> no zero modes")
