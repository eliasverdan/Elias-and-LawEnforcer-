import importlib, re, pp_lib, pp_diag
importlib.reload(pp_lib); importlib.reload(pp_diag)
_p = re.search(r'_scan_([A-Z0-9]+)_', JOBNAME + '_').group(1)
pp_diag.scan_job(R, CTX, log, RUN, _p)
