import importlib, re, gljn2_common, gljn2_eng
for m in (gljn2_common, gljn2_eng):
    importlib.reload(m)
_c, _i = (int(x) for x in re.search(r'_c(\d+)_it(\d+)_', JOBNAME + '_').groups())
gljn2_eng.margin_job(R, CTX, log, RUN, _c, _i)
