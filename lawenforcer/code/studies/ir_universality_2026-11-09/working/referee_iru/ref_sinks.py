"""Referee check 3: a flow search for attractors of the angular scalar flow (beyond the frozen protocol's root search).
The one-loop scalar flow is a gradient flow (ref_basic.py: a definite metric M with M.Gm totally symmetric exists), so
every trajectory of the angular flow ends on a fixed ray, and a generic one ends on a stable ray: infrared-free
(alpha = c^.beta(c^) > 0) or runaway (alpha < 0). Random starts on the unit sphere of W (two measures: Euclidean in c,
and Euclidean in the scaled coordinates y), flow projected onto W at every step to stop round-off leaving it.
Usage: python ref_sinks.py <W> <nstarts>"""
import sys, json, time, math
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from ref_common import Ref, A0, HERE
sys.stdout.reconfigure(encoding='utf-8')
W = sys.argv[1]; N = int(sys.argv[2])
u = Ref(); Q = u.Q[W]; d = Q.shape[1]
GW = np.einsum('mkl,mi,kj,lh->ijh', u.Gm, Q, Q, Q, optimize=True); GW = 0.5 * (GW + GW.transpose(0, 2, 1))
def rhs(tau, x):
    b = 0.5 * (GW @ x) @ x; a = x @ b
    return -(b - a * x) / A0
def jac(tau, x):
    Gx = GW @ x; b = 0.5 * Gx @ x; a = x @ b
    return -(Gx - a * np.eye(d) - np.outer(x, b + Gx.T @ x)) / A0
rng = np.random.default_rng(271828 + {'E0': 0, 'E': 1, 'F': 2}[W])
sinks = []; rows = []; t0 = time.time()
for k in range(N):
    if k % 2 == 0:
        x0 = rng.normal(size=d)
    else:                                   # uniform direction in scaled coordinates y = S c
        y = rng.normal(size=u.K) ; c = (1.0 / u.s) * y; x0 = Q.T @ c
    x0 /= np.linalg.norm(x0)
    x = x0; tau = 0.0; conv = False
    for stage in range(8):
        T1 = 200.0 * 4**stage
        sol = solve_ivp(rhs, (0, T1), x, method='LSODA', jac=jac, rtol=1e-10, atol=1e-13)
        x = sol.y[:, -1]; x /= np.linalg.norm(x); tau += T1
        rate = np.linalg.norm(rhs(0, x))
        if rate < 1e-11:
            conv = True; break
    b = 0.5 * (GW @ x) @ x; alpha = float(x @ b)
    # stability of the sink within W: eigenvalues m of G(c*)/272 at c* = 272 x / alpha
    cs = A0 * x / alpha
    ev = np.linalg.eigvals((GW @ cs) / A0); ev = np.sort(ev.real)
    i2 = int(np.argmin(np.abs(ev - 2.0))); tr = np.delete(ev, i2)
    j = None
    for jj, s in enumerate(sinks):
        if np.linalg.norm(s['x'] - x) < 1e-6:
            j = jj; break
    if j is None:
        sinks.append(dict(x=x, alpha=alpha, hits=0, norm_over_cN=float(np.linalg.norm(cs) / np.linalg.norm(u.cN)), conv=conv,
                          m_min=float(tr.min()), m_max=float(tr.max()), n_marg=int((np.abs(tr - 1) < 1e-6).sum()), rate=float(rate)))
        j = len(sinks) - 1
    sinks[j]['hits'] += 1
    rows.append(dict(k=k, measure=('c' if k % 2 == 0 else 'y'), sink=j, alpha=alpha, conv=conv, tau=tau, rate=float(rate)))
print(f'{W}: dim {d}, starts {N}, sec {time.time() - t0:.0f}; converged {sum(r["conv"] for r in rows)}; distinct end points {len(sinks)}')
print('end points with alpha > 0 (infrared-free):', sum(s['alpha'] > 0 for s in sinks), ' hits', sum(s['hits'] for s in sinks if s['alpha'] > 0))
for s in sorted(sinks, key=lambda s: -s['hits'])[:40]:
    print('  hits %4d  alpha %+9.4f  |c*|/|cN| %.4f  branch %s  transverse m in [%.4f, %.4f]  marginal %d  conv %s rate %.1e' % (
        s['hits'], s['alpha'], s['norm_over_cN'], 'free' if s['alpha'] > 0 else 'runaway', s['m_min'], s['m_max'], s['n_marg'], s['conv'], s['rate']))
for s in sinks:
    s['c'] = (Q @ s['x']).tolist(); s['x'] = s['x'].tolist()
json.dump(dict(W=W, N=N, sinks=sinks, rows=rows), open(HERE / f'ref_sinks_{W}.json', 'w'))
