# the verdict rule applied mechanically (gljn4_summary.py, pinned), run inside a worker; the run number is the first
# free one (0 = the pre-freeze smoke run with no candidate output)
import importlib, gljn4_common, gljn4_summary
importlib.reload(gljn4_common); importlib.reload(gljn4_summary)
gljn4_summary.LINES.clear()
_n = 0
while (gljn4_common.OUT / ("summary_run%d.json" % _n)).exists():
    _n += 1
gljn4_summary.main(_n)
