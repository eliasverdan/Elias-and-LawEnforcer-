import math, itertools
mR=4.4e13; MbPl=2.435e18
inv4=1/0.57**2; invL=1/0.54**2
F=(4.0,4.0) # 3 families
# matter-only (b4,bL) of parity-symmetric units; complex scalar (1/3)T, real (1/6)T, Weyl (2/3)T
units={
 'bidoublet(1,2,2)c':(0,1/3),
 'Dpair(10,1,3)+(10,3,1)c':(6,20/3),
 'Xpair(4,1,2)+(4,2,1)c':(1/3,1/3*2),  # (4,2,1): SU4 T=1/2*2=1 ->1/3 ; SU2L: 4 doublets T=2 ->2/3 ; (4,1,2): SU4 1/3
 'Tpair(1,1,3)+(1,3,1)r':(0,1/3),
 '(15,2,2)c':(16/3,5),
 '(15,1,1)r':(2/3,0),
 '(6,1,1)c':(1/3,0),
 'VL16':(8/3,8/3),
 'gold(6,2,2)r':(2/3,1),
}
# fix: Xpair SU4: (4,1,2) complex T=1/2*2=1 ->1/3; (4,2,1) complex T=1 ->1/3 ; total 2/3
units['Xpair(4,1,2)+(4,2,1)c']=(2/3,2/3)
def lc(b,inv): return math.log10(mR*math.exp(8*math.pi**2*inv/b)) if b>0 else float('inf')
names=list(units)
hits=[]; total=0
for mult in itertools.product(range(0,4),repeat=len(names)):
    if sum(mult)>7: continue
    b4=F[0]+sum(m*units[n][0] for m,n in zip(mult,names))
    bL=F[1]+sum(m*units[n][1] for m,n in zip(mult,names))
    total+=1
    l4,lL=lc(b4,inv4),lc(bL,invL)
    if abs(l4-lL)<0.1 and 16.12<=0.5*(l4+lL)<=math.log10(MbPl)+0.05:
        hits.append((sum(mult),round(l4,2),round(lL,2),{n:m for m,n in zip(mult,names) if m}))
print('combos',total,'hits',len(hits))
hits.sort(key=lambda h:h[0])
for h in hits[:25]: print(h)
# the LD x3 case
b4=4+3*6; bL=4+1/3+3*20/3+1/3
print('LD with 3 D-pairs: b=',b4,bL,'Lc=',lc(b4,inv4),lc(bL,invL),'full b',b4-44/3,bL-22/3,'full Lc',lc(b4-44/3,inv4),lc(bL-22/3,invL))
