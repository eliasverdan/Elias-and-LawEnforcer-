# GL-JN S0 (before the freeze): engine controls. Stub: reloads the modules and calls gljn_jobs.control_engine.
import importlib, gljn_common, gljn_eng, gljn_jobs
for m in (gljn_common, gljn_eng, gljn_jobs):
    importlib.reload(m)
print('sha256:', {n: gljn_common.sha256_file(HERE / n) for n in gljn_jobs.PINS})
gljn_jobs.control_engine(R, CTX, log, RUN)
