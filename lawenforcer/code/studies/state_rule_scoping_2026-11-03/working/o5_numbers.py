import math
th=2*math.pi/3; g2=0.3
pref=27*math.pi**2/2*th**4/g2**4
print("B = %.3g * kappa^2/c^3"%pref)
for c in (1,0.1):
    print("c=",c,"kappa_min(B=540)=%.3g"%math.sqrt(540*c**3/pref), "thin-wall ratio c/(kappa/g2) at threshold=%.2g"%(c/(math.sqrt(540*c**3/pref)/g2)))
for k,c in ((1,1),(20,1),(1,0.1),(20,0.1)): print(k,c,"B=%.2g"%(pref*k*k/c**3))
H0=1.44e-42
print("M_c for 4ln=540: %.2g GeV"%(H0*math.exp(135)))
