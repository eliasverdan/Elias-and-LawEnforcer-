import importlib, re, gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra
for m in (gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra):
    importlib.reload(m)
log("code", gljn4_common.code_hashes())
_c, _i = (int(x) for x in re.search(r"_s2_c(\d+)_it(\d+)_", JOBNAME + "_").groups())
gljn4_eng.s2(R, CTX, log, RUN, _c, _i)
