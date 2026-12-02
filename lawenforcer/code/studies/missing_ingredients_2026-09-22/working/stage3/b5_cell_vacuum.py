"""B2/B4: can bulk + boundary select a finite-radius rank-one Majorana vacuum? Functional per unit boundary area
V = r * [4 (4pi)^-2 sum_j G(m_j)] + (4pi)^-3/2 sum_j B(m_j),   r = Lambda * Vol/Area  (cell size in cutoff units)
(all-active / chi_- boundary on the pure-Majorana cone; flat faces; asymptotic L*bulk + area*boundary form, valid for
r not << 1). Scan over the cone: rank-one ray, a spread ray and random directions; minimise over the norm.
Cutoffs: heat kernel (total collapses to (c_V - c_A) sum e^-m: no finite vacuum for any r) and a smooth step.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from math import gamma, pi
from scipy.integrate import quad
from scipy.interpolate import interp1d
from b_common import *

rng = np.random.default_rng(3)
def make_tables(F, mmax=6.0, n=1200):
    ms = np.linspace(0, mmax, n)
    G = np.array([quad(lambda u: u*F(u+m), 0, np.inf, limit=300)[0] for m in ms])
    B = np.array([quad(lambda u: u**0.5*(F(u) - F(u+m)), 0, np.inf, limit=300)[0]/gamma(1.5) for m in ms])
    return interp1d(ms, G, kind='cubic'), interp1d(ms, B, kind='cubic'), mmax
def spec_unit(X):
    ev = np.linalg.eigvalsh(DE(np.zeros((2, 2)), composite(X)))
    m = ev**2; return m/np.sum(m)          # unit total sum m_j
Xr = np.zeros((4, 2), complex); Xr[3, 0] = 1
Xs = np.zeros((4, 2), complex); Xs[0, 0] = Xs[1, 1] = 1
dirs = {'rank-one (SM)': spec_unit(Xr), 'spread 2x2': spec_unit(Xs)}
for k in range(4):
    dirs[f'random {k}'] = spec_unit(rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)))
F_step = lambda x: 1.0/(1.0 + np.exp(np.clip((x-1)/0.08, -200, 200)))
F_heat = lambda x: np.exp(-x)
for cname, F in (('smooth step (width 0.08)', F_step), ('heat kernel', F_heat)):
    Gi, Bi, mmax = make_tables(F)
    print(f"\n=== cutoff: {cname} ===")
    print("   r = Lambda Vol/Area | direction: argmin total norm Mtot, V_min      (V(0) = 0 reference)")
    for r in (0.3, 0.6, 0.9, 1.2, 2.0, 4.0):
        cV, cA = r*4*(4*pi)**-2, (4*pi)**-1.5
        rows = []
        for nm, mu in dirs.items():
            Ms = np.linspace(0, mmax/np.max(mu)*0.999, 800)
            V = np.array([cV*np.sum(Gi(M*mu)) + cA*np.sum(Bi(M*mu)) for M in Ms])
            V0 = cV*np.sum(Gi(0*mu)) + cA*np.sum(Bi(0*mu))
            i = np.argmin(V); rows.append((nm, Ms[i], V[i]-V0, i == len(Ms)-1))
        best = min(rows, key=lambda x: x[2])
        s = "; ".join(f"{nm}: M*={M:.2f}{'(edge)' if edge else ''} dV={v:+.2e}" for nm, M, v, edge in rows[:3])
        print(f"   r={r:4.1f}  {s}  || global best: {best[0]}")
