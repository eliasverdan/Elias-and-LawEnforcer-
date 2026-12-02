"""
Agent QA quick checks (Scoping DT, 15 Nov 2026). numpy only (no scipy in this runtime).

(1) Item 1 / H1: G's proxy P1, V = -c(|mu_su4|^2 + |mu_su2R|^2), with the record's convex fermion term restored:
    S(H) = b tr(G^2) - c(|mu4|^2 + |muR|^2),  G = H H^dag,  on the unit sphere of Sym^2(C^8).
    b tr G^2 is the spectral Majorana quartic b Tr(M^dag M)^2 on the Majorana block (Schur-convex: rank one at its
    fixed-norm MAXIMUM, the lock). Global minimisation by multistart Riemannian gradient descent.
    Question: is D5 the global minimum "for any negative weights" (G), or only above a threshold c/b (record AS E4)?
(2) Item 2 / H1, H3: channel arithmetic with G's Casimirs. Weights (w4, wL, wR, wb) = (b-a, b-a, b-a, a+b):
    exact dependence of (iv) and of the decuplet-over-sextet ordering on a and b; Krein-signed Casimir C_K;
    gauge-vector pattern (g^2, g^2, g^2, -gb^2) in both readings.
(3) A6: supertrace check. tr M_V^4 (PS vectors) and tr G^2 on D5, E, spread, sextets; the coupling ratio at which
    STr M^4 = 3 tr M_V^4 - 2 Y tr G^2 vanishes for each orbit; sign of F = STr at the D5-tuned ratio elsewhere.
Normalisation as in G's g_orbit_channels.py (tr T_a T_b = delta_ab / 2 on fundamentals).
"""
import numpy as np

rng = np.random.default_rng(20261115)
np.set_printoptions(precision=4, suppress=True)


def su_n_generators(n):
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; gens.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1.0
        m[k, k] = -k
        m *= 1.0 / np.sqrt(2 * k * (k + 1))
        gens.append(m)
    return gens


T4 = [np.kron(t, np.eye(2)) for t in su_n_generators(4)]   # su(4) on C^8 = C^4 (x) C^2_R
TR = [np.kron(np.eye(4), t) for t in su_n_generators(2)]   # su(2)_R on C^8
TPS = T4 + TR


def act(T, H):
    return T @ H + H @ T.T


def normalise(H):
    return H / np.sqrt(np.vdot(H, H).real)


def mus(H):
    m4 = np.array([np.vdot(H, act(T, H)).real for T in T4])
    mR = np.array([np.vdot(H, act(T, H)).real for T in TR])
    return m4, mR


def S_val(H, b, c4, cR):
    G = H @ H.conj().T
    m4, mR = mus(H)
    return b * np.trace(G @ G).real - c4 * (m4 @ m4) - cR * (mR @ mR)


def S_grad(H, b, c4, cR):
    # Wirtinger gradient d/dHbar, then projected on the tangent space of the unit sphere (real inner product)
    m4, mR = mus(H)
    g = 2 * b * (H @ H.conj().T @ H)
    for w, T in zip(m4, T4):
        g = g - 2 * c4 * w * act(T, H)
    for w, T in zip(mR, TR):
        g = g - 2 * cR * w * act(T, H)
    g = 0.5 * (g + g.T)                      # stay in Sym^2
    g = g - np.vdot(H, g).real * H
    return g


def descend(H, b, c4, cR, iters=3000):
    H = normalise(0.5 * (H + H.T))
    f = S_val(H, b, c4, cR)
    step = 0.1
    for _ in range(iters):
        g = S_grad(H, b, c4, cR)
        gn = np.sqrt(np.vdot(g, g).real)
        if gn < 1e-10:
            break
        while True:
            Hn = normalise(H - step * g)
            fn = S_val(Hn, b, c4, cR)
            if fn < f - 1e-4 * step * gn * gn or step < 1e-12:
                break
            step *= 0.5
        H, f = Hn, fn
        step = min(step * 1.5, 1.0)
    return H, f


def stats(H):
    H = normalise(H)
    G = H @ H.conj().T
    ev = np.sort(np.linalg.eigvalsh(G))[::-1]
    m4, mR = mus(H)
    Hr = H.reshape(4, 2, 4, 2)
    sext = 0.5 * (Hr - Hr.transpose(2, 1, 0, 3))
    return dict(rank=int((ev > 1e-6).sum()), trG2=float((ev ** 2).sum()), mu4=float(m4 @ m4), muR=float(mR @ mR),
                sext=float(np.vdot(sext, sext).real), spec=ev)


e = np.eye(4); u = np.eye(2)
def vec(cc, r):
    return np.kron(e[cc], u[r])

d5v = vec(3, 0); D5 = np.outer(d5v, d5v).astype(complex)
Ev = (vec(3, 0) + vec(2, 1)) / np.sqrt(2); E = np.outer(Ev, Ev).astype(complex)
SPREAD = np.eye(8, dtype=complex) / np.sqrt(8)
A = np.outer(e[0], e[1]) - np.outer(e[1], e[0]); eps = np.array([[0, 1], [-1, 0]])
CSEXT = normalise(np.einsum('ij,ab->iajb', A, eps).reshape(8, 8).astype(complex))
A2 = A + (np.outer(e[2], e[3]) - np.outer(e[3], e[2]))
RSEXT = normalise(np.einsum('ij,ab->iajb', A2, eps).reshape(8, 8).astype(complex))
RANK4DEC = normalise(np.kron(np.eye(4), np.outer(u[0], u[0])).astype(complex))
REF = {'D5': D5, 'E': E, 'spread': SPREAD, 'coh. sextet': CSEXT, 'real sextet': RSEXT, 'rank-4 decuplet': RANK4DEC}

print("=" * 110)
print("(1) S = b tr G^2 - c(|mu4|^2+|muR|^2) on the unit sphere of Sym^2(C^8); multistart descent (24 starts)")
print("=" * 110)
for k, H in REF.items():
    s = stats(H)
    print(f"   {k:16s} rank {s['rank']}  trG2 {s['trG2']:.4f}  |mu4|^2 {s['mu4']:.4f}  |muR|^2 {s['muR']:.4f}  sextet {s['sext']:.3f}")
cases = [(0.0, 1.0), (1.0, 0.0), (1.0, 0.30), (1.0, 0.40), (1.0, 0.45), (1.0, 0.49), (1.0, 0.51), (1.0, 0.60),
         (1.0, 1.0), (1.0, 3.0)]
for b, c in cases:
    best = None
    for trial in range(24):
        H0 = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
        H, f = descend(H0, b, c, c)
        if best is None or f < best[1]:
            best = (H, f)
    H, f = best
    s = stats(H)
    fD5 = S_val(D5, b, c, c)
    tag = "D5 IS the global min" if abs(f - fD5) < 1e-6 else ("below D5: D5 NOT the global min" if f < fD5 - 1e-6 else "?")
    print(f" b={b:.2f} c={c:.2f}: min found {f:+.5f} (D5 {fD5:+.5f}) -> {tag}; minimiser rank {s['rank']}, trG2 {s['trG2']:.4f},"
          f" |mu4|^2 {s['mu4']:.4f}, |muR|^2 {s['muR']:.4f}, sextet {s['sext']:.3f}")
print(" Analytic family (colour-spread decuplets, rank r, fixed C^2_R line): S_r = (b - 2c)/r - c/2;"
      " all tie at c = b/2, D5 (r = 1) lowest only for c > b/2.")
print(" Radial boundedness along D5 without a double trace needs S(D5) = b - 2.5c > 0, i.e. c < 0.4 b: incompatible with c > b/2,"
      " so a declared positive double trace (Li's l2) is needed as well.")

print()
print("=" * 110)
print("(2) Channel arithmetic, G's Casimirs (C_su4, C_L, C_R, C_so10); C_b = C_so10 - C_compact")
print("=" * 110)
reps = {'(1,2,2)_10': (0, 0.75, 0.75, 4.5), '(15,2,2)_126': (4, 0.75, 0.75, 12.5),
        '(6,1,1)_126': (2.5, 0, 0, 12.5), '(6,1,1)_RRavg': (2.5, 0, 0, 8.5), '(10,1,3)_126': (4.5, 0, 2, 12.5)}
def chvec(r):
    c4, cL, cR, cs = reps[r]
    return np.array([c4, cL, cR, cs - c4 - cL - cR])
for r in reps:
    v = chvec(r)
    CK = v[:3].sum() - v[3]
    print(f"   {r:15s} channel Casimirs (su4, L, R, boost) = {v}   C_K = C_compact - C_boost = {CK:+.2f}")
iv = chvec('(15,2,2)_126') - chvec('(1,2,2)_10')
o126 = chvec('(6,1,1)_126') - chvec('(10,1,3)_126')
oavg = chvec('(6,1,1)_RRavg') - chvec('(10,1,3)_126')
print(f"   margin vectors: (iv) {iv}, ordering(126 sextet) {o126}, ordering(RR-avg sextet) {oavg}")
Mab = np.array([[-1, 1], [-1, 1], [-1, 1], [1, 1]])   # w = M @ (a, b): (b-a, b-a, b-a, a+b)
print(f"   with w = (b-a, b-a, b-a, a+b): (iv) = {iv @ Mab} . (a, b);  ordering126 = {o126 @ Mab} . (a, b);"
      f"  orderingRRavg = {oavg @ Mab} . (a, b)")
for name, w in [('gauge vectors, positive-cutoff reading, boosts negative residue (g^2=1, gb^2=t)', None)]:
    print(f"   {name}:")
    for t in [0.5, 1.0, 2.0]:
        for sgn, lab in [(+1, 'cutoff reading'), (-1, 'flipped reading')]:
            w = sgn * np.array([1.0, 1.0, 1.0, -t])
            print(f"      gb^2/g^2 = {t:.1f}, {lab:15s}: (iv) {iv @ w:+.2f}  ordering126 {o126 @ w:+.2f}  orderingRRavg {oavg @ w:+.2f}")

print()
print("=" * 110)
print("(3) A6: STr M^4 = 3 tr M_V^4 - 2 Y tr G^2 (g = 1, Y = (y/g)^4; scalar masses omitted)")
print("=" * 110)
def trMV4(H):
    H = normalise(H)
    V = [act(T, H) for T in TPS]
    M = np.array([[2 * np.vdot(Va, Vb).real for Vb in V] for Va in V])
    ev = np.linalg.eigvalsh(M)
    return float((ev ** 2).sum())
vals = {}
for k, H in REF.items():
    s = stats(H)
    tv = trMV4(H)
    vals[k] = (tv, s['trG2'])
    print(f"   {k:16s} tr M_V^4 = {tv:8.4f}   tr G^2 = {s['trG2']:.4f}   STr = 0 at Y = {3 * tv / (2 * s['trG2']):8.4f}")
print(f"   ratio tr M_V^4 D5 : E = {vals['D5'][0] / vals['E'][0]:.4f} (record: 33/15 = {33 / 15:.4f})")
Ystar = 3 * vals['D5'][0] / (2 * vals['D5'][1])
print(f"   tune Y = Y* = {Ystar:.4f} so that STr(D5) = 0; then STr elsewhere:")
for k, (tv, tg) in vals.items():
    print(f"      {k:16s} STr = {3 * tv - 2 * Ystar * tg:+.4f}")
pos = neg = 0
for _ in range(4000):
    H = normalise(rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)))
    H = normalise(0.5 * (H + H.T))
    F = 3 * trMV4(H) - 2 * Ystar * stats(H)['trG2']
    pos += F > 0; neg += F < 0
print(f"   4000 random unit H at Y*: STr > 0 in {pos}, < 0 in {neg} -> the zero set at Y* is a hypersurface through"
      f" many orbits, not the D5 orbit alone" if (pos and neg) else f"   random: pos {pos} neg {neg}")
