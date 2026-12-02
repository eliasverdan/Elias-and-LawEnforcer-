import importlib, re, pp_lib
importlib.reload(pp_lib)
_p, _w = re.search(r'_rg_([A-Z0-9]+)_([a-z]+)_', JOBNAME + '_').groups()
pp_lib.rg_job(R, CTX, log, RUN, _p, which=_w)
