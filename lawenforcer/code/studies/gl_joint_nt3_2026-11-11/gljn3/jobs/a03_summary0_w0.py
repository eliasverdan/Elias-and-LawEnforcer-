# pre-freeze smoke run of the summary script (no candidate output exists): out/summary_run0.json
import importlib, gljn3_common, gljn3_summary
importlib.reload(gljn3_common); importlib.reload(gljn3_summary)
gljn3_summary.LINES.clear()
gljn3_summary.main(0)
