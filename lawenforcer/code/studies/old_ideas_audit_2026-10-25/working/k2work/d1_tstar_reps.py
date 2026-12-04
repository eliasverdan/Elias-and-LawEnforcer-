"""D1 checks with T* characters (built from the 24 unit Hurwitz quaternions).
(1) rho_3 = Ind_{Q8}^{T*}(chi_i): its value on the centre -1; restriction to Q8.
(2) KK content: multiplicity of each T* irrep in SU(2) spin-j restricted to T* (j = l/2), first appearances.
(3) On S^3/T* a field with holonomy in a 1-dim (Z3) character chi keeps only harmonics in the irrep chi^*:
    so rho_2-type and rho_3-type harmonics never survive for abelian (Z3) holonomy, PS singlets (trivial holonomy) included.
(4) Which irreps are odd under the centre (-1)?"""
import itertools, math, cmath
import numpy as np
def qmul(a,b):
    a0,a1,a2,a3=a; b0,b1,b2,b3=b
    return (a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0)
els=set()
for s in itertools.product((1,-1),repeat=4): els.add(tuple(0.5*x for x in s))
for i in range(4):
    for s in (1,-1):
        v=[0,0,0,0]; v[i]=s; els.add(tuple(float(x) for x in v))
T=sorted(els); assert len(T)==24
def key(q): return tuple(round(x,6) for x in q)
idx={key(q):n for n,q in enumerate(T)}
def tr(q): return 2*q[0]
Q8=[q for q in T if sum(1 for x in q if abs(x)>1e-9)==1]
assert len(Q8)==8
a=(0.5,0.5,0.5,0.5)
def z3(q):
    an=(1,0,0,0)
    for n in range(3):
        inv=(an[0],-an[1],-an[2],-an[3]); r=qmul(q,inv)
        if key(r) in {key(x) for x in Q8}: return n
        an=qmul(an,a)
w=cmath.exp(2j*math.pi/3)
# SU(2) spin-j character at a unit quaternion with angle: tr = 2cos(t)
def chi_j(q,j):
    t=math.acos(max(-1,min(1,q[0])))
    if abs(math.sin(t))<1e-12:
        return (2*j+1)*(1 if q[0]>0 else (-1)**int(round(2*j)))
    return math.sin((2*j+1)*t)/math.sin(t)
# irreps: 1-dim chi_n(q)=w^(n z3(q)); 2-dim rho2 = defining (tr), rho2'=rho2 x chi_1, rho2''=rho2 x chi_2; 3-dim = spin-1 restricted
irreps={}
for n in range(3): irreps['1^%d'%n]=lambda q,n=n: w**(n*z3(q))
irreps['2']=lambda q: tr(q)
irreps["2'"]=lambda q: tr(q)*w**z3(q)
irreps["2''"]=lambda q: tr(q)*w**(2*z3(q))
irreps['3']=lambda q: chi_j(q,1)
def ip(f,g): return sum(f(q)*np.conj(g(q)) for q in T)/24
for k,f in irreps.items():
    assert abs(ip(f,f)-1)<1e-9, k
print('irreps orthonormal: OK; dims sum of squares =',sum(abs(f((1,0,0,0)))**2 for f in irreps.values()))
mone=(-1.0,0,0,0)
for k,f in irreps.items(): print('  %-4s value at -1: %+.0f (dim %d)'%(k,f(mone).real,round(abs(f((1,0,0,0))))))
# Ind_{Q8}^{T*} chi_i : chi_i on Q8 = +1 on +-1,+-i ; -1 on +-j,+-k
def chi_i_Q8(q):
    if abs(abs(q[0])-1)<1e-9: return 1
    if abs(abs(q[1])-1)<1e-9: return 1
    return -1
cos=[(1,0,0,0),a,qmul(a,a)]
def ind(q):
    s=0
    for c in cos:
        cinv=(c[0],-c[1],-c[2],-c[3])
        r=qmul(qmul(cinv,q),c)
        if key(r) in {key(x) for x in Q8}: s+=chi_i_Q8(r)
    return s
print('Ind_{Q8}^{T*}(chi_i) = rho_3 ?', abs(ip(ind,irreps['3'])-1)<1e-9, '; value at -1:', ind(mone))
# KK first appearances
print('first spin-j (l=2j) at which each irrep appears in SU(2)_L spin-j restricted to T*:')
for k,f in irreps.items():
    for l in range(0,13):
        m=ip(lambda q: chi_j(q,l/2), f)
        if abs(m)>1e-6: print('  %-4s first at l=%d (mult %.0f)'%(k,l,m.real)); break
print('(3) on S^3/T*, a field with holonomy chi_n (n=0: PS singlet) keeps only harmonics in irrep chi_{-n}: 1-dim only.')
print('    => rho_2- and rho_3-type modes are projected out for every field whose holonomy factors through Z3.')
