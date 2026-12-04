import sympy as sp
w=sp.exp(2*sp.pi*sp.I/3)
def eta(q,a,c):
    p=3;tot=0
    for t in (1,2):
        d=1
        for qj in q:
            z=w**(qj*t); h=w**(2*qj*t)  # sqrt via (p+1)/2=2
            d*=1/(h-1/h)
        tot+=w**(a*t)*d
    return sp.nsimplify(sp.simplify(sp.expand_complex(c*tot/p)))
for c in (1,-1,sp.I,-sp.I):
    print('c',c,'L31',[eta((1,-1),a,c) for a in range(3)],'S5',[eta((1,1,1),a,c) for a in range(3)])
