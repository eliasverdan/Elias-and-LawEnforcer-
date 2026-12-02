import importlib, re, gljn3_common, gljn3_eng
for m in (gljn3_common, gljn3_eng):
    importlib.reload(m)
_c, _i, _k, _n = (int(x) for x in re.search(r'_order_c(\d+)_it(\d+)_p(\d+)of(\d+)_', JOBNAME + '_').groups())
gljn3_eng.order_job(R, CTX, log, RUN, _c, _i, _k, _n)
