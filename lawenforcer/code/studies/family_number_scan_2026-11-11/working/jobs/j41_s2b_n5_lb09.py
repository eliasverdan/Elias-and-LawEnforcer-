import importlib, fns_sm, fns_eng, fns_jobs
for m in (fns_sm, fns_eng, fns_jobs):
    importlib.reload(m)
assert CTX.get("control_ok"), "control did not pass"
fns_jobs.s2b(R, 5, 9.0e14, log, OUT, order=False, ntrials=6, tag="_s2b_lb09_noorder")
