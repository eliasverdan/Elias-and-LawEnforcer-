import math, cmath, numpy as np
KQ=1/math.sqrt(12); HB=np.array([0.87130,0.000535,0.013644,-0.490564])
# analytic response: det M_d = -a_d^2 b_d, a_d = h2 aP + KQ h3 aS -> d theta/d phase(h2) = 2 Re(h2 aP/a_d) + Re(h2 bP/b_d)
for seed in (1,2,3,20261130):
    rng=np.random.default_rng(seed); n=300 if seed==20261130 else 20000
    aP,bP,aS,bS=rng.normal(size=(4,n))
    x=2*HB[2]*aP/(HB[2]*aP+KQ*HB[3]*aS)+HB[2]*bP/(HB[2]*bP+KQ*HB[3]*bS)
    print(seed,n,'median |d theta/d phase h2| =',round(float(np.median(np.abs(x))),3),' median |3-x| =',round(float(np.median(np.abs(3-x))),3))
