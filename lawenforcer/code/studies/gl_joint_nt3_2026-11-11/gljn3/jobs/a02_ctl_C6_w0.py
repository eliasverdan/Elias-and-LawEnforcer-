import importlib, re, gljn3_common, gljn3_eng
for m in (gljn3_common, gljn3_eng):
    importlib.reload(m)
_n = re.search(r'_ctl_(C1|C3|C2C4|C6)_', JOBNAME + '_').group(1)
getattr(gljn3_eng, 'control_' + _n)(R, CTX, log, RUN)
