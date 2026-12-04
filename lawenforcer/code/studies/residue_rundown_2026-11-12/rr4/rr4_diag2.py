"""rr4_diag2.py - which part of the resummation puts D5 first when there is NO stage 1 (light mode only, t_H = 0).

rr4_sens.py shows D5 first at x <= 0.05 even with the heavy partner at M_s. The record's leading log (rc6f) has
"never" there. This script walks from one to the other on the light theory alone (chi; no singlet loop):
  LL    frozen slopes at t = 0, no anomalous-dimension term (the record's treatment: K11b, rc6f)
  LLg   frozen slopes at t = 0, with the anomalous-dimension term
  RGq   the engine's flow of the five quartics with g4, gR, f FROZEN at their M_s values
  RG    the engine's full one-loop flow (quartics, g4, gR, f)
Post-freeze diagnostic. Usage: python -B rr4_diag2.py > rr4_diag2_runK_output.txt
"""
import numpy as np
import rr4_engine as E
import rr4_scan as R

S = R.Setup(verbose=False)
F = S.F0
L = float(np.log((5e17 / R.MR_GEV) ** 2))


class FrozenFlow(E.Flow):
    def rhs(self, t, y):
        d = super().rhs(t, y)
        d[self.K:] = 0.0
        return d


def crossings(c5fun, t_end):
    T = np.linspace(0, t_end, 8001)
    C = c5fun(T)
    out = {}
    for n in ('D5', 'LK'):
        lam = C @ F[n]
        idx = np.where(lam <= 0)[0]
        if len(idx) == 0:
            out[n] = None
        else:
            i = idx[0]
            out[n] = float(T[i - 1] + (T[i] - T[i - 1]) * lam[i - 1] / (lam[i - 1] - lam[i])) if i > 0 else 0.0
    mp = (C @ np.array(S.pool_F).T).min(axis=1)
    idx = np.where(mp <= 0)[0]
    first = None
    if len(idx):
        cq = C[idx[0]]
        order = np.argsort(np.array(S.pool_F) @ cq)[:8]
        val, v = S.sm.minimise(cq, starts=[S.pool_V[i] for i in order], nrand=24)
        Fv = E.fvec(v)
        first = 'D5' if Fv[E.I_CARTAN] >= 1 - 1e-6 else f'not D5 (V_D {E.dterm(v):.3f}, stab {E.stabiliser_dim(v)})'
    return out, first


def run(x, yg, fg, nf, mode, g2=0.5):
    g = np.sqrt(g2); f = fg * g; y2 = (yg * g) ** 2
    cos2 = 0.5 * (1 + np.sqrt(x))
    M = S.ML0
    c0 = (E.light_map(S.MF.B, M.B, cos2) @ E.boundary_full(S.MF.B, g2, y2, 0.0))[:5]
    fl = f * np.sqrt(cos2)
    if mode in ('LL', 'LLg'):
        sc, ga, fe, an = E.beta_parts(M, c0, {'4': g, 'R': g}, nf, fl)
        b = 0.5 * (sc + ga + fe + (an if mode == 'LLg' else 0)) / E.PI16
        return crossings(lambda T: c0[None, :] - np.atleast_1d(T)[:, None] * b[None, :], L)
    flow = (FrozenFlow if mode == 'RGq' else E.Flow)(M, nf)
    sol = R.integrate(flow, 0.0, L, np.concatenate([c0, [g, g, fl]]), 1e-9, 1e-11)
    return crossings(lambda T: sol.sol(np.atleast_1d(T))[:5].T, float(sol.t[-1]))


print('rr4_diag2: light mode only (no stage 1, no singlet loop), g^2 = 0.5, w20 = 0. Crossing times of D5 and LK and the')
print('first direction over the sphere, by treatment.')
for fg, nf in ((1.0, 3), (1.633, 3)):
    for x in (0.1, 0.05, 0.02):
        for yg in (0.75, 1.07, 2.0):
            line = f"f/g {fg} x {x:4.2f} |y|/g {yg:4.2f}: "
            for mode in ('LL', 'LLg', 'RGq', 'RG'):
                ct, first = run(x, yg, fg, nf, mode)
                fm = lambda a: 'none ' if a is None else f"{a:6.3f}"
                line += f"| {mode:3s} D5 {fm(ct['D5'])} LK {fm(ct['LK'])} -> {first if first == 'D5' else 'not D5':6s} "
            print(line, flush=True)
print('rr4_diag2 DONE')
