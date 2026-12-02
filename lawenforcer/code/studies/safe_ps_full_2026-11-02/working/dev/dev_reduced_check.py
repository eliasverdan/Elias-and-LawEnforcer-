# development check: democratic reduced form against the family RGE with explicit rho x rho matrices (closure, K5-type)
import numpy as np, time
import spsf_groups as G, spsf_rge as R
rng = np.random.default_rng(9)
def Emat(e, rho):
    if e == 'I': return np.eye(rho)
    h = rho // 2; J = np.zeros((rho, rho)); J[:h, h:] = np.eye(h); J[h:, :h] = -np.eye(h); return J
for base, mult in [('B0', {}), ('BSc', {}), ('B0', {'V3': 2}), ('B0', {'V6': 2}), ('BSr', {'V1': 2})]:
    t0 = time.time()
    c = G.Content(base, mult); S = G.structures(c)
    for rho in (1, 2, 3, 4):
        act = [k for k, st in enumerate(S) if c.N[st['r']] >= rho and c.N[st['s']] >= rho and not (st['sym'] == -1 and rho % 2)]
        Sa = [S[k] for k in act]
        if not Sa: continue
        fr = R.FamilyRGE(c, Sa)
        E = ['J' if st['sym'] == -1 else 'I' for st in Sa]
        red = R.Reduced(fr, E, rho)
        worst, wclos = 0, 0
        for trial in range(3):
            y = rng.normal(size=len(Sa)) + 1j * rng.normal(size=len(Sa)); a = rng.uniform(0.1, 1, 3)
            F = [yk * Emat(e, rho) for yk, e in zip(y, E)]
            dF = fr.beta(F, dict(zip('4LR', a)))
            b_fam = np.array([np.trace(Emat(e, rho).T @ d) / np.trace(Emat(e, rho).T @ Emat(e, rho)) for e, d in zip(E, dF)])
            resid = max(np.abs(d - bk * Emat(e, rho)).max() for d, bk, e in zip(dF, b_fam, E))
            b_red = red.beta(y, a)
            worst = max(worst, np.abs(b_red - b_fam).max() / np.abs(b_fam).max())
            wclos = max(wclos, resid / np.abs(b_fam).max(), np.abs(red.other(y)).max() / np.abs(b_fam).max())
        print(f"{c.label} rho={rho}: active {len(Sa)}/{len(S)}, reduced vs family {worst:.1e}, closure {wclos:.1e}", flush=True)
    print('  time', round(time.time() - t0, 1))
