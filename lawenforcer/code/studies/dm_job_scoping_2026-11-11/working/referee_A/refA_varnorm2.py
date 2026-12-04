# Referee A: variable-norm global check of the extended-criterion gamma = 0 points of refA_search4 (Lambda/w = 10).
import sys
sys.stdout.reconfigure(encoding="utf-8")
from refA_varnorm import varnorm
varnorm("X1 gamma=0 L/w=10 fl=1 (search4)", (0.017, -2.28, 1.201, -5.086), 1.0, 10.0, 0.0, nstart=50, seed=21)
varnorm("X2 gamma=0 L/w=10 fl=2 (search4)", (-0.006, 2.356, -1.223, -5.199), 2.0, 10.0, 0.0, nstart=50, seed=22)
