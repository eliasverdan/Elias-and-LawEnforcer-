_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.special import iv
rng = np.random.default_rng(20260922)
M = 0.3
v = np.linspace(0, 60, 600001)
nsc = 0; kinds=[]
for trial in range(40):
    if trial % 2 == 0:
        A = rng.uniform(0.5, 6.0); c = rng.uniform(0.0, M); w = rng.uniform(0.02, 0.3)
        f = np.exp(-v) - A*np.exp(-((v-c)/w)**2); kind='dip'
    else:
        A = rng.uniform(0.5, 3.0); k = rng.uniform(2.0, 40.0)
        f = np.exp(-v)*(1 + A*np.cos(k*v)); kind='osc'
    sc = f.min() < 0
    nsc += sc; kinds.append((kind, round(A,3), sc))
print("sign-changing among 40:", nsc)
print([k for k in kinds if not k[2]])
# x* for phi(x) = e^{-x/2} I0(x/2) - e^{-x}
x = np.linspace(1e-6, 10, 2000001)
phi = np.exp(-x/2)*iv(0, x/2) - np.exp(-x)
d2 = np.gradient(np.gradient(phi, x), x)
idx = np.where(np.diff(np.sign(d2)) != 0)[0]
print("phi'' sign changes at x =", x[idx][:5])
