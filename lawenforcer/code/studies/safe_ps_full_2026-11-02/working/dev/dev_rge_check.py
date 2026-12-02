# development check: family-matrix RGEs against the explicit engine (K5-type) and the contraction identity (K4-type)
import numpy as np, time
import spsf_groups as G, spsf_engine as E, spsf_rge as R
rng = np.random.default_rng(5)
def randF(content, structs, Ncop):
    F = []
    for st in structs:
        Nr, Ns = Ncop[st['r']], Ncop[st['s']]
        M = (rng.normal(size=(Nr, Ns)) + 1j * rng.normal(size=(Nr, Ns))) / np.sqrt(2)
        if st['r'] == st['s']:
            M = 0.5 * (M + st['sym'] * M.T)
        F.append(M)
    return F
for label, base, mult in [('B0', 'B0', {}), ('BSr', 'BSr', {}), ('BSc', 'BSc', {}), ('B0+V1x2', 'B0', {'V1': 2})]:
    t0 = time.time()
    c = G.Content(base, mult)
    S = G.structures(c)
    X = E.Explicit(c)
    fr = R.FamilyRGE(c, S)
    t1 = time.time()
    F = randF(c, S, X.Ncop)
    alpha = {'4': 0.3, 'L': 0.5, 'R': 0.2}
    Y = X.assemble(S, F)
    B = E.beta_Y(Y, alpha, X.gauge)
    dFx = X.project(B, S)
    dFf = fr.beta(F, alpha)
    err = max(np.abs(a - b).max() / max(1e-30, np.abs(a).max()) for a, b in zip(dFx, dFf))
    # contraction identity per multiplet (explicit) and family lemma pieces
    pieces, Y2F = X.lemma_pieces(Y, alpha)
    lem = fr.lemma(F, alpha)
    worst_id, worst_cmp = 0, 0
    for s, (p, q) in enumerate(zip(pieces, lem)):
        rhs = p['TrY2Y2s'] + sum(p['V'].values()) + p['Y2Snorm2'] - p['gauge6']
        worst_id = max(worst_id, abs(p['contraction'] - rhs) / max(1, abs(p['contraction'])))
        worst_cmp = max(worst_cmp, abs(p['TrY2Y2s'] - q['TrY2Y2s']) / abs(p['TrY2Y2s']), abs(sum(p['V'].values()) - q['V']) / max(1, abs(q['V'])),
                        abs(p['Y2Snorm2'] - q['Y2Snorm2']) / max(1e-30, p['Y2Snorm2']), abs(p['gauge6'] - q['lhs']) / abs(p['gauge6']))
    print(f"{label}: structs {len(S)} chains {len(fr.chains)} prop_dev {fr.prop_dev:.1e} | family vs explicit beta rel err {err:.2e} | "
          f"contraction identity {worst_id:.2e} | family lemma vs explicit {worst_cmp:.2e} | build {t1 - t0:.1f}s total {time.time() - t0:.1f}s", flush=True)
