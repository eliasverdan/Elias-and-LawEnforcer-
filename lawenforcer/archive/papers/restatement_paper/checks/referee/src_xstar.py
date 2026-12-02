_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq
def phi2(x):
    y = x/2
    # e^{-x/2} I_n(x/2) = ive(n, y)
    return 0.25*(2*ive(0,y) - 2*ive(1,y) - ive(1,y)/y) - np.exp(-x)
xs = brentq(phi2, 1.0, 10.0, xtol=1e-14)
print("x* =", xs)
print("phi'' at 1,3,3.8,3.81,5:", [phi2(t) for t in (1,3,3.8,3.81,5)])
# subadditivity spot check phi(a+b) <= phi(a)+phi(b)
phi = lambda x: ive(0,x/2) - np.exp(-x)
rng = np.random.default_rng(1)
worst = max(phi(a+b) - phi(a) - phi(b) for a,b in rng.uniform(0,50,(20000,2)))
print("max phi(a+b)-phi(a)-phi(b):", worst)
