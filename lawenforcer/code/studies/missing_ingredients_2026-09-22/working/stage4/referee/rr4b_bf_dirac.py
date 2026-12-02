"""RR4b: does the Boyle-Farnsworth second-order constraint (w.r.t. A_SM) see Dirac-block charge misalignment (E4-2's 19)?"""
from rr4_boyle_farnsworth import *
uL = rand_SU2(rng); Pq = np.diag([1, 1, 1, 0.]); Pl = np.diag([0, 0, 0, 1.])
mis = (np.kron(uL, Pq) + np.kron(I2, Pl)) @ PhiG
rot = np.kron(uL, I4) @ PhiG
for nm, Phi in (("CCM", PhiG), ("CCM rotated by common SU(2)_L", rot), ("quark block rotated vs leptons (misaligned)", mis)):
    Dop = D(sq(nuR), Phi)
    print("  %-46s order-one %.1e  second-order %.1e  commutant %d" % (nm, order_one(Dop, BSM), second_order(Dop, BSM), commutant_dim(Dop)))
