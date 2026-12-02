# development run of the controls K1-K7 only (no test-set computation)
import time
import spsf_run as RUN
t0 = time.time()
RUN.k1_sm(); print('t', round(time.time() - t0), flush=True)
RUN.k2_sps0(); print('t', round(time.time() - t0), flush=True)
RUN.k3_b(); print('t', round(time.time() - t0), flush=True)
k4, nl, k5 = RUN.k4_k5(); print('t', round(time.time() - t0), flush=True)
RUN.k6_rules(nl); print('t', round(time.time() - t0), flush=True)
RUN.k7_lp()
print('FAILS:', RUN.FAILS, 'time', round(time.time() - t0))
