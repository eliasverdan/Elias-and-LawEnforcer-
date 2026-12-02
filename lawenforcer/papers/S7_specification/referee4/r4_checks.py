# Referee 4 checks for S7 (16 Nov 2026). Run: py -3.11 r4_checks.py
import itertools, random
from fractions import Fraction as Fr
import numpy as np, sympy as sp
random.seed(4); np.random.seed(4)
out=[]
def P(*a):
    s=' '.join(str(x) for x in a); print(s); out.append(s)

# ---------- 1. Proposition "Three families" from the channel vectors of Table tab:vectors
dec=(9,0,8,12); s10=(5,0,0,4); s126=(5,0,0,20); smean=(5,0,0,12); s613=(5,0,8,12)
d1_10=(0,3,3,6); d15_126=(8,3,3,14); d1_120=(0,3,3,18); d15_120=(8,3,3,10)
dot=lambda w,c: sum(x*y for x,y in zip(w,c))
def rnd_a():
    a=[random.choice([Fr(0),Fr(0),Fr(random.randint(1,999),1000),Fr(random.randint(1,4999),1000),Fr(random.randint(0,4))]) for _ in range(4)]
    return a
mis={'a_lightest':0,'a_both':0,'b_iv':0,'b_two':0,'b_one':0,'rank1':0,'613':0,'ap_nonzero':0}
N=300000
for _ in range(N):
    a=rnd_a(); w=[-x for x in a]; a6,aL,aR,ap=a
    m={k:dot(w,v) for k,v in dict(d1_10=d1_10,d15_126=d15_126,d1_120=d1_120,d15_120=d15_120).items()}
    # (a) whole multiplets
    iv_a=None
    for k in ('d1_10','d1_120'):
        if m[k]<m['d15_126'] and m[k]<m['d15_120'] and m[k]<=min(m.values()): iv_a=k
    if iv_a=='d1_10' and not (m['d1_10']==m['d1_120']): mis['a_lightest']+=1   # must be the 120 one (ties aside)
    iv_strict = (m['d1_120']<m['d15_126'] and m['d1_120']<m['d15_120'])
    order2 = dot(w,dec)<dot(w,s10) and dot(w,dec)<dot(w,s126)
    if (iv_strict and order2)!=(2*a6<ap<aR+a6/2): mis['a_both']+=1
    if iv_strict and order2 and ap==0: mis['ap_nonzero']+=1
    # (b) fixed matrices
    al1=random.choice([Fr(0),Fr(1),Fr(1,2),Fr(random.randint(0,1000),1000)]); al15=random.choice([Fr(0),Fr(1),Fr(1,2),Fr(random.randint(0,1000),1000)])
    c1=(0,3,3,6+12*al1); c15=(8,3,3,14-4*al15); kap=12*al1+4*al15-8
    iv_b = dot(w,c15)>dot(w,c1)
    if iv_b!=(kap>0 and ap*kap>8*a6): mis['b_iv']+=1
    if (iv_b and order2)!=(kap>0 and ap*kap>8*a6 and ap<aR+a6/2): mis['b_two']+=1
    order1 = dot(w,dec)<dot(w,smean)
    if (iv_b and order1)!=(kap>0 and ap*kap>8*a6 and (a6>0 or aR>0)): mis['b_one']+=1
    # rank one light doublet: alpha_1<=1/2
    al1r=Fr(random.randint(0,500),1000); kr=12*al1r+4*al15-8
    if kr>0 and ap*kr>8*a6 and not (al15>Fr(1,2) and ap>4*a6): mis['rank1']+=1
    if (dot(w,dec)<dot(w,s613))!=(a6>0): mis['613']+=1
P('1. Prop three, random w<=0 in exact rationals (zeros, integers and boundary values included), N =',N,'mismatches:',mis)
# gauge loops + b
def test_b(s,b,kap,two):
    w=(s*1,s*.5,s*.5,b)
    o = dot(w,dec)<dot(w,s10) and dot(w,dec)<dot(w,s126) if two else dot(w,dec)<dot(w,smean)
    iv = 8*w[0]+w[3]*(-kap)>0     # 8 w6 + wp(8-4a15-12a1) = 8w6 - wp*kappa
    return o and iv
def test_b_whole(s,b):
    w=(s*1,s*.5,s*.5,b)
    o = dot(w,dec)<dot(w,s10) and dot(w,dec)<dot(w,s126)
    m1,m2,m3,m4=dot(w,d1_10),dot(w,d1_120),dot(w,d15_126),dot(w,d15_120)
    iv = (m1<m3 and m1<m4) or (m2<m3 and m2<m4)
    return o,iv
bs=np.arange(-12,12.0001,0.005); kaps=[-8,-6,-4,-1,0.5,2,4,8]
P('   s=+1, any b, both contents, any kappa: passes =',sum(test_b(+1,b,k,t) for b in bs for k in kaps for t in (0,1)))
P('   s=-1, both sextets, fixed matrices: passes =',sum(test_b(-1,b,k,1) for b in bs for k in kaps))
ow=[test_b_whole(-1,b) for b in bs]
P('   s=-1 whole multiplets: ordering b-range (%.3f,%.3f); (iv) holds only for |b|> %.3f; both: %d'%(
   min(b for b,(o,i) in zip(bs,ow) if o),max(b for b,(o,i) in zip(bs,ow) if o),min(abs(b) for b,(o,i) in zip(bs,ow) if i),sum(o and i for o,i in ow)))
for k in kaps:
    ok=[b for b in bs if test_b(-1,b,k,0)]
    P('   s=-1, one sextet, kappa=%5.1f: passing b %s ; -8/kappa=%.3f'%(k,('[%.3f,%.3f]'%(min(ok),max(ok))) if ok else 'none',-8/k))
P('   SO(10) direction -(1,.5,.5,1): (a) ap>2a6?',1>2,' (b) max kappa=8: ap*kappa>8a6?',8>8)

# ---------- 2. Part (c'): Sym^2(S x V), S = C^2 (Weyl), V = C^4 x C^2
# count dimensions by projectors on index-exchange symmetry
def sym(n,sgn):
    Pm=np.zeros((n*n,n*n))
    for i in range(n):
        for j in range(n):
            Pm[i*n+j,i*n+j]+=.5; Pm[i*n+j,j*n+i]+=.5*sgn
    return Pm
PS={+1:sym(2,1),-1:sym(2,-1)}; P4={+1:sym(4,1),-1:sym(4,-1)}; P2={+1:sym(2,1),-1:sym(2,-1)}
# total exchange on (alpha,i,a)x(beta,j,b) = product of the three exchanges; symmetric part needs product of signs = +1
tab={}
for sS,s4,s2 in itertools.product((1,-1),repeat=3):
    d=int(round(np.trace(PS[sS])*np.trace(P4[s4])*np.trace(P2[s2])))
    tab[(sS,s4,s2)]=(d, sS*s4*s2==1)
name={(1,1):'(10,.,3)',(-1,-1):'(6,.,1)',(1,-1):'(10,.,1)',(-1,1):'(6,.,3)'}
for k,(d,ins) in sorted(tab.items()):
    P('   Lorentz %s x PS %s : dim %3d  in Sym^2(SxV): %s'%('Sym2S(1,0)' if k[0]==1 else 'Lam2S scalar',name[(k[1],k[2])],d,ins))
P('2. dim Sym^2(S x V) =',sum(d for d,i in tab.values() if i),'(expect 16*17/2 = 136)')
P('   (6,1,1) with Lorentz scalar inside Sym^2:',tab[(-1,-1,-1)][1],'; (6,1,1) with Sym^2 S inside Sym^2:',tab[(1,-1,-1)][1],'dim',tab[(1,-1,-1)][0])
P('   Lorentz-scalar brackets: (6,1,3) %s, (10,1,1) %s'%(tab[(-1,-1,1)][1],tab[(-1,1,-1)][1]))
# Sym^2 of (1/2,0) is spin (1,0): check with sl(2) weights
P('   Sym^2 S weights (J3):',sorted({a+b for a in (.5,-.5) for b in (.5,-.5)}),'-> spin 1 of the first sl(2), i.e. (1,0), three-dimensional = self-dual two-forms')
# general half-integer spin j: scalar of (j)x(j) is antisymmetric iff 2j odd
for tj in range(1,8):
    j=sp.Rational(tj,2); n=tj+1
    # Sym^2 of spin j contains spins 2j,2j-2,...; scalar in Sym^2 iff 2j even
    P('   spin %s: scalar lies in %s'%(j,'Sym^2' if tj%2==0 else 'Lambda^2'))

# ---------- 3. Koszul numbers
t=sp.symbols('t')
HA=sum((n+1)*sp.binomial(n+3,3)*t**n for n in range(8))
dual=sp.series(1/HA.subs(t,-t),t,0,5).removeO()
ust=sp.series((1+t)**8/(1-t**2)**6,t,0,5).removeO()
P('3. Hilbert series of C[z]/I:',[ (n+1)*sp.binomial(n+3,3) for n in range(5)])
P('   1/H_A(-t):',sp.Poly(dual,t).all_coeffs()[::-1],' super-translation envelope:',sp.Poly(ust,t).all_coeffs()[::-1])

# ---------- 4. R6: (1+n lam)/(1+lam)=B/A from "A*G_lam - (A P2 + B P0s) has rank one in the spin-0 sector"
A,B,lam,n=sp.symbols('A B lambda n')
M=sp.Matrix([[A*(1+(n-1)*lam)-B, A*sp.sqrt(n-1)*lam],[A*sp.sqrt(n-1)*lam, A*(1+lam)]])
sol=sp.solve(sp.Eq(sp.simplify(M.det()),0),B)
P('4. rank-one condition gives B/A =',sp.simplify(sol[0]/A),'; at n=4:',sp.simplify((sol[0]/A).subs(n,4)))
r=lambda l: sp.Rational(1)*(1+4*l)/(1+l)
P('   lambda=-1/2 ->',r(sp.Rational(-1,2)),'; B=0 -> lambda =',sp.solve(1+4*lam,lam),'; A=0 -> lambda =',sp.solve(1+lam,lam))
a,b=sp.symbols('a b')
P('   a Ric^2 + b R^2: A=a/4, B=a+3b; B/A=-2 ->',sp.solve(sp.Eq((a+3*b)/(a/4),-2),b))
# ---------- 5. J3 transmutation numbers
Bc=0.044**2/(32*0.027)
P('5. B = %.3e ; k_B^2/(32 B d) at 0.226, 0.027 = %.1f ; d needed = %.2f'%(Bc,0.226**2/(32*Bc*0.027),0.226**2/(32*Bc)))
P('   J7: 2.4e34/3.6e30 = %.2e'%(2.4e34/3.6e30))
open(__file__.replace('.py','_out.txt'),'w').write('\n'.join(out)+'\n')
