"""Referee recomputation for Scoping GF (18 Nov 2026). Independent of gf_urbantke.py / gf_fermion.py.
Run: py -3.11 ref_gf.py > ref_gf_output.txt
"""
import itertools
import numpy as np

rng = np.random.default_rng(7)


def lc(n):
    e = np.zeros((n,) * n)
    for p in itertools.permutations(range(n)):
        inv = sum(1 for i in range(n) for j in range(i + 1, n) if p[i] > p[j])
        e[p] = (-1) ** inv
    return e


E4, E3 = lc(4), lc(3)


def sigma(lor):
    S = np.zeros((3, 4, 4), dtype=complex)
    f = 1j if lor else 1.0
    for i in range(3):
        S[i, 0, i + 1] = f
        S[i, i + 1, 0] = -f
        S[i, 1:, 1:] += E3[i]
    return S


def urb3(A, B, C):
    return np.einsum('ijk,abcd,ima,jbc,kdn->mn', E3, E4, A, B, C)


def durb(S, dB):  # exact linearisation by multilinearity
    return urb3(dB, S, S) + urb3(S, dB, S) + urb3(S, S, dB)


def symvec(h):
    return np.array([h[m, n] for m in range(4) for n in range(m, 4)])


def Q(B1, B2):
    return np.einsum('abcd,iab,icd->', E4, B1, B2)


print("=== (a) Urbantke U1-U3 (Euclidean, exact linearisation)")
S = sigma(False).real
g0 = urb3(S, S, S)
print("U1 g0 = c*delta, c =", g0[0, 0], " max offdiag", np.abs(g0 - g0[0, 0] * np.eye(4)).max())
# self-duality check
dual = 0.5 * np.einsum('abcd,icd->iab', E4, S)
print("   Sigma self-dual:", np.allclose(dual, S))
basis = []
for i in range(3):
    for m in range(4):
        for n in range(m + 1, 4):
            B = np.zeros((3, 4, 4)); B[i, m, n] = 1; B[i, n, m] = -1
            basis.append(B)
J = np.array([symvec(durb(S, B)) for B in basis]).T
asym = max(np.abs(durb(S, B) - durb(S, B).T).max() for B in basis)
print("U2 rank dB->dg:", np.linalg.matrix_rank(J, tol=1e-9), " max antisymmetric part of dg:", asym)
for t in range(3):
    k = rng.normal(size=4)
    cols = []
    for i in range(3):
        for m in range(4):
            a = np.zeros((3, 4)); a[i, m] = 1
            dB = np.einsum('m,in->imn', k, a) - np.einsum('n,im->imn', k, a)
            cols.append(symvec(durb(S, dB)))
    Jk = np.array(cols).T
    xi = rng.normal(size=4)
    a = np.einsum('n,inm->im', xi, S)
    dB = np.einsum('m,in->imn', k, a) - np.einsum('n,im->imn', k, a)
    h = durb(S, dB)
    tgt = 12 * (np.outer(k, xi) + np.outer(xi, k) + (k @ xi) * np.eye(4))
    # kernel: a = k * lambda^i (pure internal gauge)
    kern = []
    for i in range(3):
        a2 = np.zeros((3, 4)); a2[i] = k
        dB2 = np.einsum('m,in->imn', k, a2) - np.einsum('n,im->imn', k, a2)
        kern.append(np.abs(dB2).max())
    print("U3 trial", t, "rank a->dg:", np.linalg.matrix_rank(Jk, tol=1e-9),
          " |dg - 12(k.xi sym + (k.xi) delta)| =", np.abs(h - tgt).max(), " (a=k lambda gives dB=0:", max(kern), ")")
# is rank 9 = all of the 10 minus what? which direction of Sym^2 is missed at fixed k
k = rng.normal(size=4)
cols = []
for i in range(3):
    for m in range(4):
        a = np.zeros((3, 4)); a[i, m] = 1
        dB = np.einsum('m,in->imn', k, a) - np.einsum('n,im->imn', k, a)
        cols.append(symvec(durb(S, dB)))
Jk = np.array(cols).T
u, s, vt = np.linalg.svd(Jk)
miss = u[:, 9]
M = np.zeros((4, 4)); idx = 0
for m in range(4):
    for n in range(m, 4):
        M[m, n] = M[n, m] = miss[idx] * (1 if m == n else 0.5); idx += 1
print("   missed covector on Sym^2 (as matrix, pairing with dg):\n", np.round(M / np.abs(M).max(), 4))
print("   compare k k^T / |k|^2-normalised:\n", np.round(np.outer(k, k) / np.abs(np.outer(k, k)).max(), 4))

print("\n=== (b) wedge form signature")
G = np.array([[Q(x, y) for y in basis] for x in basis])
ev = np.linalg.eigvalsh(G)
print("su(2), real B, kappa=delta: (+,-,0) =", (ev > 1e-9).sum(), (ev < -1e-9).sum(), (abs(ev) < 1e-9).sum())
W = G[:6, :6]
for (r, s) in [(3, 0), (2, 1), (8, 0), (4, 4), (21, 0), (45, 0), (30, 15)]:
    kap = np.diag([1.0] * r + [-1.0] * s)
    ev = np.linalg.eigvalsh(np.kron(kap, W))
    print("  kappa signature (%d,%d): Q signature (%d,%d)" % (r, s, (ev > 1e-9).sum(), (ev < -1e-9).sum()))
# complex theory: Q is a complex bilinear form on C^18; real slices on which Q is real can have any signature
# example slice: B^i = x^i_SD (real self-dual coefficient) + i y^i_ASD (imaginary anti-self-dual coefficient)
Sp = sigma(False).real
Sm = Sp.copy(); Sm[:, 0, :] *= -1; Sm[:, :, 0] *= -1  # anti-self-dual basis
sl = []
for i in range(3):
    for j in range(3):
        B = np.zeros((3, 4, 4), dtype=complex); B[i] = Sp[j]; sl.append(B)
        B = np.zeros((3, 4, 4), dtype=complex); B[i] = 1j * Sm[j]; sl.append(B)
Gs = np.array([[Q(x, y) for y in sl] for x in sl])
print("  complex theory, slice {SD real + i ASD}: max |Im Q| = %.1e, signature (%d,%d)"
      % (np.abs(Gs.imag).max(), (np.linalg.eigvalsh(Gs.real) > 1e-9).sum(), (np.linalg.eigvalsh(Gs.real) < -1e-9).sum()))
# Lorentzian: complex self-dual two-forms; Q on tangent of the Lorentzian slice at Sigma_L (metric variations + sl(2,C) rotations)
SL = sigma(True)
eta = np.diag([-1.0, 1, 1, 1])


def dS(Sg, et, h, gauge='sym'):
    hm = h @ et  # h_mu^c
    if gauge == 'tri':  # tetrad perturbation m with m + m^T-type = h, upper triangular (in mixed index form)
        full = h.copy()
        m = np.triu(full, 1) * 2 + np.diag(np.diag(full))
        m = 0.5 * m  # m_{mu c} + m_{c mu} = h_{mu c}
        hm = 2 * (m @ et)
    return 0.5 * (np.einsum('mc,icn->imn', hm, Sg) + np.einsum('nc,imc->imn', hm, Sg))


tang = []
for m in range(4):
    for n in range(m, 4):
        h = np.zeros((4, 4)); h[m, n] = h[n, m] = 1
        tang.append(dS(SL, eta, h))
for j in range(3):
    th = np.zeros(3); th[j] = 1
    tang.append(np.einsum('ijk,j,kmn->imn', E3, th, SL))
    tang.append(1j * np.einsum('ijk,j,kmn->imn', E3, th, SL))
Gt = np.array([[Q(x, y) for y in tang] for x in tang])
print("  Lorentzian tangent slice (10 metric + 6 real sl(2,C) rotation): max|Re Q| on metric block %.1e, max|Im| %.1e"
      % (np.abs(Gt[:10, :10].real).max(), np.abs(Gt[:10, :10].imag).max()))
evi = np.linalg.eigvalsh(Gt[:10, :10].imag)
print("     Im Q on metric block signature (%d,%d)" % ((evi > 1e-9).sum(), (evi < -1e-9).sum()))
evr = np.linalg.eigvalsh((Gt.real + Gt.real.T) / 2); evi = np.linalg.eigvalsh((Gt.imag + Gt.imag.T) / 2)
print("     full 16-dim slice: Re Q signature (%d,%d,0:%d); Im Q signature (%d,%d,0:%d)"
      % ((evr > 1e-9).sum(), (evr < -1e-9).sum(), (abs(evr) < 1e-9).sum(), (evi > 1e-9).sum(), (evi < -1e-9).sum(), (abs(evi) < 1e-9).sum()))

print("\n=== (c) DeWitt member")
for lor in (False, True):
    Sg = sigma(lor); et = eta if lor else np.eye(4)
    for gauge in ('sym', 'tri'):
        rows, vals = [], []
        for _ in range(60):
            h = rng.normal(size=(4, 4)); h = h + h.T
            hm = h @ et
            rows.append([np.trace(hm @ hm), np.trace(hm) ** 2])
            d = dS(Sg, et, h, gauge)
            vals.append(Q(d, d))
        rows = np.array(rows, dtype=complex); vals = np.array(vals)
        c, *_ = np.linalg.lstsq(rows, vals, rcond=None)
        res = np.linalg.norm(rows @ c - vals) / np.linalg.norm(vals)
        print("  %s, tetrad gauge %s: a=%s b=%s lambda=%s fit residual %.1e"
              % ("Lor" if lor else "Euc", gauge, np.round(c[0], 6), np.round(c[1], 6), np.round(c[1] / c[0], 6), res))
    # densitised variable ht = h + (1/2) tr h g  (Urbantke's gt = sqrt(g) g)
    rows, vals = [], []
    for _ in range(60):
        h = rng.normal(size=(4, 4)); h = h + h.T
        hm = h @ et
        htm = hm + 0.5 * np.trace(hm) * np.eye(4)
        rows.append([np.trace(htm @ htm), np.trace(htm) ** 2])
        d = dS(Sg, et, h)
        vals.append(Q(d, d))
    rows = np.array(rows, dtype=complex); vals = np.array(vals)
    c, *_ = np.linalg.lstsq(rows, vals, rcond=None)
    print("  %s, in the densitised variable delta(sqrt g g): lambda~ = %s" % ("Lor" if lor else "Euc", np.round(c[1] / c[0], 6)))
    # the true diffeomorphism symbol on two-forms: dSigma = k ^ iota_xi Sigma  (Lie derivative, dSigma=0)
    worst_full, worst_sym, worst_dec = 0, 0, 0
    for _ in range(20):
        if lor:
            kv = rng.normal(size=3); k = np.concatenate([[np.linalg.norm(kv)], kv])  # null covector
            assert abs(k @ et @ k) < 1e-12
        else:
            k = rng.normal(size=4)
        xi_up = rng.normal(size=4)
        xi_dn = et @ xi_up
        a = np.einsum('n,inm->im', xi_up, Sg)
        full = np.einsum('m,in->imn', k, a) - np.einsum('n,im->imn', k, a)
        h = np.outer(k, xi_dn) + np.outer(xi_dn, k)
        symp = dS(Sg, et, h)
        rest = full - symp
        # is rest an internal rotation of Sigma?
        R = np.array([np.einsum('ijk,kmn->imn', E3[:, j, :][:, None, :] * 0 + E3[:, [j], :], Sg).reshape(-1) for j in range(3)]).T
        cc, *_ = np.linalg.lstsq(R, rest.reshape(-1), rcond=None)
        worst_dec = max(worst_dec, np.abs(R @ cc - rest.reshape(-1)).max())
        worst_full = max(worst_full, abs(Q(full, full)))
        worst_sym = max(worst_sym, abs(Q(symp, symp)))
    print("  %s%s: |Q| on the full symbol k^iota_xi Sigma: %.1e ; on its symmetric-gauge (metric) part: up to %.2f ;"
          " full - metric part is an internal rotation (residual %.1e)" % ("Lor" if lor else "Euc", " (null k)" if lor else "", worst_full, worst_sym, worst_dec))
# (P) by formula
k = np.array([1.0, 1, 0, 0]); xi = rng.normal(size=4)
h = np.outer(k, xi) + np.outer(xi, k); hm = h @ eta
kxi = k @ eta @ xi
for lam in (-1.0, -0.5, -1 / 3):
    print("  null k: G_lambda(k.xi) at lambda=%.3f : %.4f  ; 2(1+2lambda)(k.xi)^2 = %.4f"
          % (lam, np.trace(hm @ hm) + lam * np.trace(hm) ** 2, 2 * (1 + 2 * lam) * kxi ** 2))
# signature of the DeWitt form on Sym^2 (Lorentzian) at -1 and -1/2
for lam in (-1.0, -0.5):
    bs = []
    for m in range(4):
        for n in range(m, 4):
            h = np.zeros((4, 4)); h[m, n] = h[n, m] = 1; bs.append(h)
    Gd = np.array([[np.trace(x @ eta @ y @ eta) + lam * np.trace(x @ eta) * np.trace(y @ eta) for y in bs] for x in bs])
    e = np.linalg.eigvalsh(Gd)
    print("  DeWitt lambda=%.1f on Lorentzian Sym^2: signature (%d,%d)" % (lam, (e > 1e-9).sum(), (e < -1e-9).sum()))

print("\n=== (d) branchings by explicit Clifford algebra")


def gammas(n):
    sx = np.array([[0, 1], [1, 0]], dtype=complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1])
    m = n // 2
    gs = []
    for j in range(m):
        for s in (sx, sy):
            mats = [sz] * j + [s] + [np.eye(2)] * (m - j - 1)
            g = mats[0]
            for x in mats[1:]:
                g = np.kron(g, x)
            gs.append(g)
    if n % 2:
        g = sz
        for _ in range(m - 1):
            g = np.kron(g, sz)
        gs.append(g)
    return gs


def gen(gs, a, b):
    return 0.25 * (gs[a] @ gs[b] - gs[b] @ gs[a])


def joint_count(ops, proj=None):
    # simultaneous eigenvalues of commuting Hermitian ops
    N = ops[0].shape[0]
    Mx = sum((np.pi ** i) * op for i, op in enumerate(ops))
    w, v = np.linalg.eigh(Mx)
    out = {}
    for i in range(N):
        vec = v[:, i]
        if proj is not None and np.linalg.norm(proj @ vec) < 0.5:
            continue
        key = tuple(round(float(np.real(vec.conj() @ op @ vec)), 4) for op in ops)
        out[key] = out.get(key, 0) + 1
    return out


gs = gammas(13)
assert all(np.allclose(gs[a] @ gs[b] + gs[b] @ gs[a], 2 * (a == b) * np.eye(64)) for a in range(13) for b in range(13))
chi10 = np.eye(64, dtype=complex)
for a in range(10):
    chi10 = chi10 @ gs[a]
chi10 = chi10 * (1j ** 5) if not np.allclose(chi10 @ chi10, np.eye(64)) else chi10
assert np.allclose(chi10 @ chi10, np.eye(64))
cas3 = -sum(gen(gs, a, b) @ gen(gs, a, b) for a in range(10, 13) for b in range(a + 1, 13))
cas10 = -sum(gen(gs, a, b) @ gen(gs, a, b) for a in range(10) for b in range(a + 1, 10))
comm = max(np.abs(chi10 @ gen(gs, a, b) - gen(gs, a, b) @ chi10).max() for a in range(13) for b in range(a + 1, 13) if (a < 10) == (b < 10))
print("so(13) spinor 64: chi10 commutes with so(10)+so(3): %.1e ; (chi10, C2[so(3)], C2[so(10)]) -> multiplicity:" % comm)
for key, v in sorted(joint_count([chi10.real if np.allclose(chi10.imag, 0) else chi10, cas3, cas10]).items()):
    print("   ", key, v)
gs = gammas(14)
chi14 = np.eye(128, dtype=complex)
for a in range(14):
    chi14 = chi14 @ gs[a]
if not np.allclose(chi14 @ chi14, np.eye(128)):
    chi14 = 1j * chi14
chi10 = np.eye(128, dtype=complex)
for a in range(10):
    chi10 = chi10 @ gs[a]
if not np.allclose(chi10 @ chi10, np.eye(128)):
    chi10 = 1j * chi10
L = lambda a, b: gen(gs, 10 + a, 10 + b)
Ja = [0.5 * (L(1, 2) + L(0, 3)), 0.5 * (L(2, 0) + L(1, 3)), 0.5 * (L(0, 1) + L(2, 3))]
Jb = [0.5 * (L(1, 2) - L(0, 3)), 0.5 * (L(2, 0) - L(1, 3)), 0.5 * (L(0, 1) - L(2, 3))]
ca = -sum(x @ x for x in Ja); cb = -sum(x @ x for x in Jb)
print("so(14): (chi14, chi10, C2[su(2)_a], C2[su(2)_b]) -> multiplicity:")
for key, v in sorted(joint_count([chi14, chi10, ca, cb]).items()):
    print("   ", key, v)

print("\n=== (e) free-limit signature (6+3b+c, 4+b)")
for name, b in (("PS", 21), ("SO(10)", 45), ("SU(5)", 24), ("SM", 12), ("G(3,2,2,1)", 15), ("SU(4)xSU(2)xU(1)", 19)):
    q = 4 + b
    ok = [c for c in range(0, 21) if q % 2 == 0 and (6 + 3 * b + c) % 2 == 0 and (((6 + 3 * b + c) % 4 == 2) != (q % 4 == 2))]
    print("  %-18s b=%2d q=%2d p=%d+c complex at c in %s ; half-spin dim at c=0: 2^%s" % (name, b, q, 6 + 3 * b, ok or "none", (10 + 4 * b) // 2 - 1))
print("  so(13) model WITH the (2,0) multiplet in the 10 (section 3 says it is present; 5 complex comps each):")
print("   field space gains 10 x 5 (complex) or more components of unknown sign; the formula (6+3b+c, 4+b) omits them.")
print("   if they add (r,s): q = 49 + s; s odd would make q even. The parity conclusion needs the sign of that sector.")

print("\n=== section 3 counts")
print("  dim so(13)=%d ; 3+45+30=%d" % (13 * 12 // 2, 3 + 45 + 30))
print("  so(7)+so(6): so(7)=so(3)+so(4)+(3,4): %d = %d ; centraliser so(4)+so(6) dim %d (PS=21), off-diag (3;2,2,1) -> scalar bidoublet only, NO sextet"
      % (21, 3 + 6 + 12, 6 + 15))
print("  so(9)+so(4): so(9)=so(3)+so(6)+(3,6): %d = %d ; centraliser so(6)+so(4), off-diag (3;6) -> scalar sextet only, no bidoublet" % (36, 3 + 15 + 18))
print("  su(3) with su(2) as 2+1: 8 = 3 + 1 + 2 + 2: off-diagonal part is two DOUBLETS; (1 x 1/2) - 1/2 = spin 3/2: 2 x 4 = 8 components")
print("  (3,V): (1 x 1) - 1 = 0 + 2: 6 components per element of V")
