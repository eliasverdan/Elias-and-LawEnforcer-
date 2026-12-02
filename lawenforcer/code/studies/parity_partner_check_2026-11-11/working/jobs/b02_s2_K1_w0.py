import importlib, re, pp_lib
importlib.reload(pp_lib)
_p = re.search(r'_s2_([A-Z0-9]+)_', JOBNAME + '_').group(1)
pp_lib.s2_job(R, CTX, log, RUN, _p)
