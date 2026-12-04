"""Referee check 3: two partner-stable, ghost-free (on p <= 2 m_R) cutoffs from ref_check2: full 16-dim X block at the
lowest radial minimum, pi_f over a wide momentum range, and the linear-arena count. Reuses ref_check1's own model.
"""
import pathlib, sys, io, contextlib
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / 'ref_check1.py').read_text(encoding='utf-8')
defs = src.split("# ---------------- 0. fidelity")[0]
exec(defs)          # own model only (comp, p6, Cut, Vcone, metric_cone, hessR, geneig, x0, gauge_tangents)

out2 = []
def say2(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out2.append(s)
xg, wg = np.polynomial.legendre.leggauss(400); xi = 0.5*(xg+1); wi = 0.5*wg
def pif(f, q):
    q = np.atleast_1d(q)[:, None]; k = xi*(1-xi); return 4*np.sum(wi*k*f(k*q), axis=1)

basis = []
for i in range(8):
    for j in range(i, 8):
        for ph in (1, 1j):
            E = np.zeros((8, 8), complex); E[i, j] = ph; E[j, i] = ph; basis.append(E)
BAS = np.array(basis)
Gl = 2*np.array([[np.real(np.vdot(a, b)) for b in basis] for a in basis])
E0 = np.zeros((8, 8), complex); E0[6, 6] = 1

for pc, yB, c in (((0.7348991849373976, 0.1800486435181322, 1.7358568440481648, -3.5634814855364114), 1.5, 3.0),
                  ((0.6127585906631324, -0.18029648625294226, 2.0832653199593834, -4.249387382183812), 1.5, 3.0)):
    g = Cut(pc); t = 1.0
    h = lambda r: g.gp(r**4) + t*yB**2*g.gp(yB**2*r**4)
    rr = np.linspace(0.02, 3, 3001); hv = np.array([h(x) for x in rr])
    rs = [brentq(h, rr[k], rr[k+1], xtol=1e-15) for k in range(len(rr)-1) if hv[k] < 0 <= hv[k+1]]
    V = Vcone(g, [(t, yB, c)]); r = min(rs, key=lambda x: V(x0(x))); q = x0(r)
    say2('p=%s yB=%g c=%g: f0=%.4f f2=%.4f; radial minima %s; r=%.6f (m_R/Lambda = r^2 = %.4f)' % (
        [round(v, 4) for v in pc], yB, c, g.f(0), g.p(0), np.round(rs, 5), r, r*r))
    lam = geneig(hessR(V, q, 2e-3), metric_cone(q)[0])
    say2('  16 X-block:', np.round(lam, 6))
    qs = np.linspace(0, 200, 4001); pv = pif(g.f, qs)
    say2('  pi_f min on [0,4r^4]=%.4f, on [0,4yB^2r^4]=%.4f, on [0,200]=%.4f (at q=%.2f)' % (
        pif(g.f, np.linspace(0, 4*r**4, 400)).min(), pif(g.f, np.linspace(0, 4*yB**2*r**4, 400)).min(), pv.min(), qs[pv.argmin()]))
    def Vl(v):
        H = np.tensordot(v, BAS, 1) + r*r*E0
        val = np.sum(g.g(np.clip(np.linalg.eigvalsh(H @ H.conj().T), 0, None)))
        MB = yB*(H - c*p6(H)); val += t*np.sum(g.g(np.clip(np.linalg.eigvalsh(MB @ MB.conj().T), 0, None)))
        return val
    ll = geneig(hessR(Vl, np.zeros(72), 2e-3), Gl); sc = abs(ll).max()
    say2('  linear arena: neg %d zero %d pos %d; distinct %s' % (np.sum(ll < -1e-5*sc), np.sum(abs(ll) <= 1e-5*sc),
         np.sum(ll > 1e-5*sc), np.unique(np.round(ll, 4))))
(HERE / 'ref_check3_ghostfree.out.txt').write_text('\n'.join(out2) + '\n', encoding='utf-8')
