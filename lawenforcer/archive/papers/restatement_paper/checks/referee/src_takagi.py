_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np, itertools
rng = np.random.default_rng(3)
worst = 0
for trial in range(200):
    X = rng.normal(size=(4,2)) + 1j*rng.normal(size=(4,2))
    H = np.zeros((4,2,4,2), complex)
    for I,a,J,b in itertools.product(range(4),range(2),range(4),range(2)):
        H[I,a,J,b] = X[J,a]*X[I,b]
    H = H.reshape(8,8)
    assert np.allclose(H, H.T)
    s = np.sort(np.linalg.svd(H, compute_uv=False))[::-1]
    x, y = np.linalg.svd(X, compute_uv=False)
    pred = np.sort(np.array([x*x, y*y, x*y, x*y, 0,0,0,0]))[::-1]
    worst = max(worst, np.max(np.abs(s - pred))/s[0])
print("max rel deviation Takagi(H(X)) vs (x^2,y^2,xy,xy,0^4):", worst)
