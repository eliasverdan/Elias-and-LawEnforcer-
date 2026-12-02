import importlib, fns_sm, fns_eng, fns_jobs
for m in (fns_sm, fns_eng, fns_jobs):
    importlib.reload(m)
assert CTX.get("control_ok"), "control did not pass"
fns_jobs.s2b(R, 4, 1.25e15, log, OUT, order=True, tag="_s2b_lb125")
