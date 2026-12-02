# the verdict rule applied mechanically (gljn3_summary.py, pinned), run inside worker w0
import importlib, gljn3_common, gljn3_summary
importlib.reload(gljn3_common); importlib.reload(gljn3_summary)
gljn3_summary.LINES.clear()
gljn3_summary.main(1)
