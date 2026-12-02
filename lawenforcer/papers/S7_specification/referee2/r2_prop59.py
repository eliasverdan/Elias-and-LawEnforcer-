# Referee 2, S7 Prop 5.9: every inequality against direct evaluation of the linear rule m^2 = w.c.
import numpy as np
rng=np.random.default_rng(7)
dec=np.array([9,0,8,12.]); s10=np.array([5,0,0,4.]); s126=np.array([5,0,0,20.]); smean=np.array([5,0,0,12.])
A=np.array([0,3,3,6.]); B=np.array([0,3,3,18.]); C=np.array([8,3,3,14.]); D=np.array([8,3,3,10.])
def iv_a(w):   # lightest Dirac multiplet is a (1,2,2) strictly below both (15,2,2)
    m=min(w@A,w@B); return m<w@C and m<w@D
def ord2(w): return w@dec<w@s10 and w@dec<w@s126
def ord1(w): return w@dec<w@smean
def iv_b(w,a1,a15):
    c1=(1-a1)*A+a1*B; c15=(1-a15)*C+a15*D
    return w@c15>w@c1
N=400000; bad=dict(a=0,b2=0,b1=0,light=0,sign=0); cnt=dict(a=0,b2=0,b1=0)
strict4=[]; 
for n in range(N):
    a=rng.exponential(size=4)*(rng.random(4)<0.85)      # zeros included
    if rng.random()<0.2: a=np.round(a*2)/2              # boundaries included
    w=-a; a6,aL,aR,ap=a
    # (a)
    lhs=iv_a(w) and ord2(w); rhs=(2*a6<ap<aR+0.5*a6)
    bad['a']+= lhs!=rhs; cnt['a']+=lhs
    if iv_a(w): bad['light']+= not (w@B<=w@A and w@B<w@C and w@B<w@D)
    a1,a15=rng.random(2)
    if rng.random()<0.1: a1,a15=rng.choice([0,1/3,0.5,2/3,1],2)
    k=12*a1+4*a15-8
    f=iv_b(w,a1,a15); g=(k>0 and ap*k>8*a6)
    if abs(ap*k-8*a6)>1e-9: bad['b2']+= (f!=g)
    lhs=f and ord2(w); cnt['b2']+=lhs
    if abs(ap*k-8*a6)>1e-9: bad['b2']+= lhs!=(g and ap<aR+0.5*a6)
    lhs=f and ord1(w); cnt['b1']+=lhs
    if abs(ap*k-8*a6)>1e-9: bad['b1']+= lhs!=(g and (a6>0 or aR>0))
    for ok in (iv_a(w) and ord2(w), f and ord2(w), f and ord1(w)):
        if ok: bad['sign']+= not (ap>0 and (a6>0 or aL>0 or aR>0))
    if f and a1<=0.5:
        strict4.append(ap-4*a6)
        assert a15>0.5
print("samples",N,"feasible counts",cnt,"mismatches",bad)
print("rank-one light doublet (alpha_1<=1/2), (iv) right: min of a_p-4a_6 =",min(strict4)," (>0 strictly:",min(strict4)>0,")")
# w>=0 never orders (both sextets, or one sextet at the mean)
print("w>=0: ordering ever right?",any(ord2(a) or ord1(a) for a in rng.exponential(size=(100000,4))))
# rank-one antisymmetric fraction
mx=0
for n in range(20000):
    u=rng.normal(size=3)+1j*rng.normal(size=3); v=rng.normal(size=3)+1j*rng.normal(size=3)
    u/=np.linalg.norm(u); v/=np.linalg.norm(v); Y=np.outer(u,v)
    fr=np.linalg.norm(0.5*(Y-Y.T))**2/np.linalg.norm(Y)**2
    assert abs(fr-0.5*(1-abs(np.vdot(u,v))**2))<1e-12; mx=max(mx,fr)
print("rank-one antisymmetric fraction = (1-|<u,v>|^2)/2 (Hermitian product) verified; max seen",mx)
# antisymmetric 3x3: singular values (s,s,0)
Y=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)); Y=Y-Y.T; print("sv of antisymmetric 3x3:",np.linalg.svd(Y,compute_uv=False))
# gauge loops + boost weight b, any real b, s=+-1
bs=np.linspace(-12,12,4801)
for s in (1,-1):
    r_o2=[b for b in bs if ord2(s*np.array([1,.5,.5,0])+b*np.array([0,0,0,1.]))]
    r_o1=[b for b in bs if ord1(s*np.array([1,.5,.5,0])+b*np.array([0,0,0,1.]))]
    r_iva=[b for b in bs if iv_a(s*np.array([1,.5,.5,0])+b*np.array([0,0,0,1.]))]
    print("s=%+d: ordering(both sextets) b in"%s,(min(r_o2),max(r_o2)) if r_o2 else None,"; ordering(mean) for",len(r_o1),"of",len(bs),
          "; (iv) whole multiplets for |b|>",min(abs(b) for b in r_iva) if r_iva else None,
          " signs of b:",sorted(set(np.sign(r_iva))) if r_iva else None)
print("s=-1, fixed matrices, (iv) and single sextet: scan kappa")
for a1,a15 in ((1,1),(0.5,1),(0.5,0.75),(0,0),(0,0.5),(0.25,0.25)):
    k=12*a1+4*a15-8; w0=-np.array([1,.5,.5,0])
    ok=[b for b in bs if iv_b(w0+b*np.array([0,0,0,1.]),a1,a15) and ord1(w0+b*np.array([0,0,0,1.]))]
    neg=[b for b in ok if b<0]; pos=[b for b in ok if b>0]
    print("  alpha1=%.2f alpha15=%.2f kappa=%+.1f: b<0 solutions up to %s (pred -8/kappa=%s); b>0 solutions from %s (pred 8/|kappa|=%s)"%(
        a1,a15,k, max(neg) if neg else None, (-8/k if k>0 else None), min(pos) if pos else None,(8/abs(k) if k<0 else None)))
    ok2=[b for b in bs if iv_b(w0+b*np.array([0,0,0,1.]),a1,a15) and ord2(w0+b*np.array([0,0,0,1.]))]
    print("     with both sextets: solutions",len(ok2))
# SO(10)-symmetric direction
for s in (1,-1):
    w=s*np.array([1,.5,.5,1.])
    print("SO(10) direction s=%+d: ord2 %s ord1 %s iv_a %s ; iv_b ever: %s ; dec-s126 = %g"%(s,ord2(w),ord1(w),iv_a(w),
          any(iv_b(w,x,y) for x in np.linspace(0,1,101) for y in np.linspace(0,1,101)), w@(dec-s126)))
# L120 extra Majorana multiplets of 120 x Lambda^2: (6,1,3) (5,0,8,12), (10,1,1) (9,0,0,12)
print("dec-(6,1,3)_120 =",dec-np.array([5,0,8,12.]),"  dec-(10,1,1)_120 =",dec-np.array([9,0,0,12.]))
