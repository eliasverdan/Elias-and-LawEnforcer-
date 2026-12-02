import importlib, fns_sm, fns_eng, fns_jobs
for m in (fns_sm, fns_eng, fns_jobs):
    importlib.reload(m)
assert CTX.get("control_ok"), "control did not pass"
fns_jobs.lbscan(R, 3, log, OUT, lnfac=(-1.0, -0.5, 0.5, 1.0))
