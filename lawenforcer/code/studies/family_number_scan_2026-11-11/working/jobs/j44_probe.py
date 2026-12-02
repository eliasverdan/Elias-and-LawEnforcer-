import importlib, fns_sm, fns_eng, fns_jobs
for m in (fns_sm, fns_eng, fns_jobs):
    importlib.reload(m)
fns_jobs.probe(R, 5, 9.0e14, (0.97, 0.96, 0.952), dict(a=0.852414, y=0.358408, s=0.009018), log, OUT)
fns_jobs.probe(R, 1, 4.0e15, (1.02, 1.03, 1.045, 1.06), dict(a=0.662763, y=0.644236, s=0.005312), log, OUT)
