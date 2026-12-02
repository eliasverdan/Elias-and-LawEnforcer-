"""r3_check.py -- inline spot check of the DV3 case R3 (quasi-degenerate F, M_1 = 1, e^-u cos 2u); output r3_check_output.txt."""
import sys, json; sys.dont_write_bytecode = True
import numpy as np, l3f_lib as L, a3_common as A
C = [c for c in A.named_cutoffs() if c.label.startswith("N12")][0]
F = L.F_matrices()[2][1]; Ms = A.family_norms(F, 1.0); mSM = np.r_[Ms, np.zeros(21)]
d = [x for x in json.load(open("a3r_marginal.json")) if x["H"].startswith("R3") and x["F"].startswith("quasi") and x["M1"] == 1.0 and x["cut"].startswith("N12")][0]
print("R3 record:", d["m"], "d =", d["d"], "status", d["status"])
m_r3 = np.array(d["m"] + [0.0] * 20) * Ms.sum()
m_r3 = np.r_[m_r3[:3] / m_r3[:3].sum() * Ms.sum(), np.zeros(21)]
print("cutoff", C.desc())
print("V(m_SM)-V(R3): Ft %+.6e  kernel %+.6e" % (L.dV_direct(C, mSM, m_r3), L.dV_kernel(C, mSM, m_r3)))
print("min pi_f on [0,4M_1] = %+.5e at q = %.4f ; pi_f(0) = %.4f" % (*C.min_pi(4 * Ms[0]), C.pi([0.0])[0]))
print("tail-dominated:", L.tail_dominated(m_r3, mSM), " majorised by m_SM:", L.majorises(mSM, m_r3))
