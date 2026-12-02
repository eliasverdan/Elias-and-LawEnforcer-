"""RR4: check, in the R4 conventions, the Boyle-Farnsworth claim (arXiv:1401.5083, NJP 16 (2014) 123027, p.4) that
associativity of B = A + H implies, besides order zero and order one, the 'second-order' constraint
[[D, a], [D, b°]] = 0, whose branch (i) removes exactly the 7 charge-violating Majorana parameters (b, c, d) given the SM
algebra -- and test whether the same constraint does anything for D5 when the algebra is A_PS or the vacuum's own E_Z."""
from rr_common import *
rng = np.random.default_rng(3)
f = np.eye(2); e = np.eye(4)
nuR, eR = vec(f[0], e[3]), vec(f[1], e[3]); uR = [vec(f[0], e[c]) for c in range(3)]
def sym(x, y): return np.outer(x, y) + np.outer(y, x)
def second_order(Dop, alg):
    opp = [Jconj(b) for b in alg]
    DA = [Dop @ a - a @ Dop for a in alg]; DB = [Dop @ b - b @ Dop for b in opp]
    return np.sqrt(sum(np.linalg.norm(x @ y - y @ x)**2 for x in DA for y in DB))
def order_one(Dop, alg):
    opp = [Jconj(b) for b in alg]
    return np.sqrt(sum(np.linalg.norm((Dop @ a - a @ Dop) @ bo - bo @ (Dop @ a - a @ Dop))**2 for a in alg for bo in opp))
k = rng.normal(size=4) + 1j*rng.normal(size=4)
def ccm(ku, kd, kn, ke): return np.diag([ku, ku, ku, kn, kd, kd, kd, ke]).astype(complex)
PhiG = ccm(*k)
Phi_noNuCol = PhiG.copy(); Phi_noNuCol[:, idx(0, 3)] = 0      # BF branch (iii): lepton Yukawa column of nu_R set to zero
b, c = 0.4, 0.3
cases = [
    ("nu nu, CCM Yukawas", sq(nuR), PhiG),
    ("nu nu + b nu e, CCM Yukawas", sq(nuR) + b*sym(nuR, eR), PhiG),
    ("nu nu + c u^1 nu, CCM Yukawas", sq(nuR) + c*sym(uR[0], nuR), PhiG),
    ("nu nu + b nu e, nu_R Dirac column = 0 (BF iii)", sq(nuR) + b*sym(nuR, eR), Phi_noNuCol),
    ("nu nu + b nu e, no Dirac block", sq(nuR) + b*sym(nuR, eR), None),
]
print("algebra A_SM (the D5 equalizer):")
for nm, H, Phi in cases:
    Dop = D(H, Phi)
    print("  %-48s order-one %.1e   second-order %.1e   C_F %.1e" % (nm, order_one(Dop, BSM), second_order(Dop, BSM),
          sum(np.linalg.norm(Dop @ x - x @ Dop) for x in BCF)))
print("\nvacuum's own algebra E_Z for an entangled line (does the BF constraint see D5?):")
z = np.cos(0.5)*nuR + np.sin(0.5)*vec(f[1], e[0]); Hz = sq(z)
# E_Z basis: null space of the commutant map in A_PS
cols = np.array([rv(D(Hz) @ bb - bb @ D(Hz)) for bb in BPS]).T
u, s, vt = np.linalg.svd(cols); r = int(np.sum(s > 1e-9*s[0])); EZ = [sum(v[i]*BPS[i] for i in range(40)) for v in vt[r:]]
print("  dim E_Z =", len(EZ))
Dz = D(Hz)
print("  Majorana only:  order-one %.1e   second-order %.1e" % (order_one(Dz, EZ), second_order(Dz, EZ)))
print("\nalgebra A_PS with the D5 vacuum: order-one %.1e (order one w.r.t. A_PS forbids every Majorana block)" % order_one(D(sq(nuR)), BPS))
