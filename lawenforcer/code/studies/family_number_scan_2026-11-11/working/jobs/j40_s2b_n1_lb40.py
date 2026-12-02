import importlib, fns_sm, fns_eng, fns_jobs
for m in (fns_sm, fns_eng, fns_jobs):
    importlib.reload(m)
assert CTX.get("control_ok"), "control did not pass"
fns_jobs.s2b(R, 1, 4.0e15, log, OUT, order=False, ntrials=5, tag="_s2b_lb40_noorder")
