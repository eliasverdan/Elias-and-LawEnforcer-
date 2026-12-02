"""cen_run672.py -- SO(10) 672 = (0,0,0,0,3): multistart only (no LP), written to cen_log_672.txt."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cen_case import run_case
run_case('D', 5, (0, 0, 0, 0, 3), 'SO10 672 nolp', nstart=12, do_lp=False, save=False)
