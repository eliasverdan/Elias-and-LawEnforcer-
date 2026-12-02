import importlib, re, gljn3_common, gljn3_eng
for m in (gljn3_common, gljn3_eng):
    importlib.reload(m)
_c, _i = (int(x) for x in re.search(r'_fine_c(\d+)_it(\d+)_', JOBNAME + '_').groups())
gljn3_eng.fine_job(R, CTX, log, RUN, _c, _i)
