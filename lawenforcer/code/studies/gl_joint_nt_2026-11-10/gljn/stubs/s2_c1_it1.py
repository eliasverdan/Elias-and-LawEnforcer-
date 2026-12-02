import importlib, gljn_common, gljn_eng, gljn_s2
for m in (gljn_common, gljn_eng, gljn_s2):
    importlib.reload(m)
gljn_s2.s2(R, CTX, log, RUN, 1, 1)
