# GL-JN S0 (before the freeze): the Lambda_b loop of the reading E1 at point A's own Majorana setting. Stub.
import importlib, gljn_common, gljn_eng, gljn_s2, gljn_jobs
for m in (gljn_common, gljn_eng, gljn_s2, gljn_jobs):
    importlib.reload(m)
print('sha256:', {n: gljn_common.sha256_file(HERE / n) for n in ('gljn_common.py', 'gljn_eng.py', 'gljn_s2.py', 'gljn_jobs.py')})
gljn_jobs.control_e1(R, CTX, log, RUN)
