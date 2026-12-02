"""r108_check.py -- inline spot check of the A3c case R108 (quasi-degenerate F, M_1 = 1); output r108_check_output.txt."""
import sys; sys.dont_write_bytecode = True
import numpy as np, l3f_lib as L, a3_common as A
cuts = A.all_cutoffs()
C = [c for c in cuts if c.label.startswith("R108")][0]
print("R108 atoms:", C.desc())
F = L.F_matrices()[2][1]; Ms = A.family_norms(F, 1.0); Mt = Ms.sum()
mSM = np.r_[Ms, np.zeros(21)]; conc = np.r_[Mt, np.zeros(23)]; uni = np.full(24, Mt / 24)
fact = np.concatenate([np.full(8, M / 8) for M in Ms])
for lab, v in [("m_SM", mSM), ("concentrated", conc), ("uniform24", uni), ("fact", fact), ("conc per-block spread", np.r_[np.full(8, Mt / 8), np.zeros(16)])]:
    print("  V_t(%s) = %+.6e" % (lab, L.V_t(C, v)))
print("  kernel V(conc)-V(m_SM) = %+.6e ; V(conc)-V(conc spread over 8) = %+.6e" % (L.dV_kernel(C, conc, mSM), L.dV_kernel(C, conc, np.r_[np.full(8, Mt / 8), np.zeros(16)])))
for Q in (4 * Ms[0], 4 * Mt):
    print("  min pi_f on [0, %.2f] = %+.4e at q = %.4f" % (Q, *C.min_pi(Q)))
