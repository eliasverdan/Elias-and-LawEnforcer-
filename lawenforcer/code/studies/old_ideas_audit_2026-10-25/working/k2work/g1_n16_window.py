"""G1 re-check: on the actual S^3/T* quotient with gate-232 kernels (e_s=7/9, e_v=-2/9),
committed orientation V9 = 7F + 2G, F = n16*tw16 + n45*tw45.  For which (n16,n45) is the
monolith SM class B-I-w the strict minimum among NON-TRIVIAL sectors?  Also textbook sign, and B-I-I.
Weight bookkeeping copied from TR working/topo_tstar_orientation.py (which reproduces 527/536)."""
from fractions import Fraction as Fr
SU4 = {'A': (0,0,0,0), 'B': (1,1,1,0), 'C': (1,1,2,2), 'D': (0,0,1,2)}
SU2 = {'I': 0, 'w': 1}
def ph(x): return x % 3
def weights16(a,l,r):
    out=[]
    for i in range(4):
        for s in (1,-1):
            out.append(a[i]+s*l); out.append(-a[i]+s*r)
    return out
def weights45(a,l,r):
    out=[a[i]-a[j] for i in range(4) for j in range(4) if i!=j]+[0,0,0]
    out+=[2*l,0,-2*l,2*r,0,-2*r]
    for i in range(4):
        for j in range(i+1,4):
            for sl in (1,-1):
                for sr in (1,-1):
                    out.append(a[i]+a[j]+sl*l+sr*r)
    return out
def gauge(a,l,r):
    return [a[i]-a[j] for i in range(4) for j in range(4) if i!=j]+[0,0,0,2*l,0,-2*l,2*r,0,-2*r]
def tw(ws): return sum(1 for x in ws if ph(x)!=0)
rows={}
for n4,a in SU4.items():
    for nl,l in SU2.items():
        for nr,r in SU2.items():
            rows[n4+'-'+nl+'-'+nr]=(tw(weights16(a,l,r)),tw(weights45(a,l,r)),tw(gauge(a,l,r)))
assert rows['B-I-w']==(11,20,8) and rows['A-I-w']==(8,26,2)
print("committed orientation (V9=7F+2G), minimum among non-trivial sectors:")
for n45 in range(0,5):
    line=[]
    for n16 in range(1,8):
        V={k:7*(n16*t16+n45*t45)+2*G for k,(t16,t45,G) in rows.items() if k!='A-I-I'}
        m=min(V.values()); winners=sorted(k for k,v in V.items() if v==m)
        sm = 'SM' if winners in (['B-I-w','B-w-I'],) else '/'.join(winners)
        line.append('n16=%d:%s'%(n16,sm))
    print(' n45=%d  '%n45+'  '.join(line))
print("\nexplicit n45=2:")
for n16 in range(1,6):
    V={k:7*(n16*t16+2*t45)+2*G for k,(t16,t45,G) in rows.items() if k!='A-I-I'}
    s=sorted(V.items(),key=lambda kv:kv[1])[:5]
    print(' n16=%d'%n16, s)
print("\nB-I-I (the only nu_R-compatible Z3 class, TR) rank among non-trivial, committed, n45=2:")
for n16 in range(1,6):
    V={k:7*(n16*t16+2*t45)+2*G for k,(t16,t45,G) in rows.items() if k!='A-I-I'}
    order=sorted(V,key=V.get); print(' n16=%d rank %d of %d'%(n16,order.index('B-I-I')+1,len(order)))
