import importlib, re, pp_lib
importlib.reload(pp_lib)
_p = re.search(r'_c0_([A-Z0-9]+)_', JOBNAME + '_').group(1)
pp_lib.c0_job(R, CTX, log, RUN, _p)
