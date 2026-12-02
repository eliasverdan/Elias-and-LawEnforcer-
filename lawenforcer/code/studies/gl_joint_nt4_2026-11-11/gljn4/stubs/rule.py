import importlib, re, gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra
for m in (gljn4_common, gljn4_eng, gljn4_rule, gljn4_extra):
    importlib.reload(m)
log("code", gljn4_common.code_hashes())
_s = re.search(r"_rule_(tied|opp)_", JOBNAME + "_").group(1)
gljn4_rule.rule_job(R, CTX, log, RUN, 1.0 if _s == "tied" else -1.0)
