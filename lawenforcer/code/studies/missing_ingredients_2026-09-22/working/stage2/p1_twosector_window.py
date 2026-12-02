# Q(t) = -(1,-4,4) + t (33,-88,64): boson-weighted single trace plus fermion-weighted vector-type (tr M_V^4-shape) invariant.
# Conditions on the cone, d in [0, z^2/4]: bounded & positive (alpha>0 and value at d=z^2/4 > 0), rank one global min at fixed z:
# eta>0 and eta + kappa/4 > 0.
import numpy as np
ts = np.linspace(0, 0.1, 100001)
a = -1 + 33*ts; e = 4 - 88*ts; k = -4 + 64*ts
ok = (a > 0) & (a + e/4 + k/16 > 0) & (e > 0) & (e + k/4 > 0)
print("window t in [%.5f, %.5f]" % (ts[ok].min(), ts[ok].max()), " (hand: 1/33 = %.5f, 1/24 = %.5f)" % (1/33, 1/24))
