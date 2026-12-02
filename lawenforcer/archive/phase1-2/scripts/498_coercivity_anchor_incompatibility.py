from fractions import Fraction as F

def conv(t1,t2,t3):
    # t1 R^2 + t2 |Ric|^2 + t3 |Riem|^2  ->  a R^2 + b |E|^2 + g |W|^2
    return (t1 + F(t2,1)/4 + F(t3,1)/6, t2 + 2*t3, t3)

def anomaly(t1,t2,t3):
    # -> A C^2 + B E_4 + gamma R^2
    A = F(t2,1)/2 + 2*t3
    B = t3 - A
    gam = t1 - (A/3 + B)
    return A,B,gam

def triple(Ecoef, trOm):
    t1 = F(5) + 60*Ecoef + 180*Ecoef**2
    t2 = F(-2)
    t3 = F(2) + 30*trOm
    return t1,t2,t3

print("=== committed (erroneous) E=+R/4, trOmega^2 ignored ===")
t = (F(125,4), F(-2), F(2)); print(" (t1,t2,t3)=",t," -> (a,b,g)=",conv(*t))

print("\n=== corrected: E=-R/4, trOmega^2 = -(1/8)|Riem|^2 ===")
t = triple(F(-1,4), F(-1,8)); print(" (t1,t2,t3)=",t)
a,b,g = conv(*t); print(" (a,b,g)   =",(a,b,g), " definite?", all(x>0 for x in (a,b,g)))
A,B,gam = anomaly(*t); print(" anomaly (A,B,gamma)=",(A,B,gam))
print(" Dirac charges x4:  C^2 ->",A*4,"  E_4 ->",B*4,"   (textbook: -18, 11)")

print("\n=== can ANY trOmega^2 coefficient make it definite? ===")
print(" need g = t3 = 2 + 30*c > 0  ->  c > -1/15 = %.4f" % (-1/15))
print(" spin bundle value c = -1/8 = %.4f  -> g<0" % (-1/8))
print(" and b = t2 + 2 t3 = -2 + 2 t3 > 0 requires t3 > 1, i.e. c > -1/30")
print("\n at c = -1/8 (forced by the spin bundle):")
for name,c in [("spin -1/8",F(-1,8)),("c=-1/30",F(-1,30)),("c=0",F(0))]:
    tt = triple(F(-1,4), c); aa,bb,gg = conv(*tt); AA,BB,_ = anomaly(*tt)
    print("  %-10s (a,b,g)=(%s,%s,%s) definite=%s | Dirac C^2x4=%s (need -18)"
          % (name, aa,bb,gg, all(x>0 for x in (aa,bb,gg)), AA*4))
