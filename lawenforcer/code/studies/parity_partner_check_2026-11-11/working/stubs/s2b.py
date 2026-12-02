import importlib, re, pp_lib, pp_diag
importlib.reload(pp_lib); importlib.reload(pp_diag)
_p = re.search(r'_s2b_([A-Z0-9]+)_', JOBNAME + '_').group(1)
pp_diag.s2b_job(R, CTX, log, RUN, _p)
