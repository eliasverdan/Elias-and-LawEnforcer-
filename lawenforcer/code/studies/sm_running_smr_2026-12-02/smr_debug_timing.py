"""Pre-freeze timing/debug probe (disclosed in SMR_FREEZE_WITNESS.txt): one post-inflation run and one Floquet call at a
configuration outside the scored plan (IH fixed-order matching, xi = 1/6 exactly, H_* = 0.30 m_R, h0 = 1e10 GeV)."""
import sys, time, math
sys.dont_write_bytecode = True
import smr as S
MR = S.sm_setup(); S.jsplines()
M = S.matchings(); m = M['IH_fixed']
pr = S.profile(m, 1/6); fl = S.flat_barrier(pr)
PV = S.PostV(pr)
He = 0.5 * 0.30 * MR
t = time.time()
r = S.run_post(PV, He, 1/6, 1e10, 5.617e8, fl)
print('run_post', r['status'], r['N_end'], f'{time.time()-t:.1f} s', 'clamped', PV.clamped)
t = time.time()
print(S.floquet(1/6, He, 2*0.30*MR, ks=(0.0,)), f'{time.time()-t:.1f} s')
