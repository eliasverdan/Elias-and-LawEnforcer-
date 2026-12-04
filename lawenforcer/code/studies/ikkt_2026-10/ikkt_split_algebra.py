"""C1 of the IKKT kill test (NOTE.md in this folder; 9 Oct 2026): which symmetry is left on the fermions when four of
the ten directions become spacetime?

For every signature (p,q), p + q = 10, and every choice of four spacetime directions (k of positive square, 4 - k of
negative square), compute with explicit 32 x 32 gamma matrices:
  - the centraliser of the spacetime spin algebra inside spin(p,q): its dimension, and how much of it is compact;
  - whether the spacetime signature is Lorentzian (k = 1 or 3);
  - how the chiral 16 decomposes: on each spacetime-chirality half (8 states), the dimension of the irreducible
    internal block and of the spacetime block (from commutant dimensions).
Cross-check: the same for the programme's own Cl(6,4) gamma matrices (scripts/fst_check2.py, read with ast exactly as
../e_series_2026-10/ke10_common.programme_gammas does), plus the Pati-Salam decomposition of its 16 when all ten
directions are internal.
"""
import ast
import itertools
import pathlib
import sys

import numpy as np

sys.stdout.reconfigure(newline="\n")
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[1] / "scripts"

s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)
TOL = 1e-9


def kr(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def euclid_gammas10():
    """Ten Hermitian, mutually anticommuting 32 x 32 matrices squaring to 1 (Jordan-Wigner on five qubits)."""
    out = []
    for j in range(5):
        pre = [s3] * j
        post = [I2] * (4 - j)
        out.append(kr(*pre, s1, *post))
        out.append(kr(*pre, s2, *post))
    return out


def signature_gammas(p, q):
    """Directions 0..p-1 square to +1 (Hermitian); p..9 square to -1 (i times Hermitian)."""
    E = euclid_gammas10()
    return [E[a] if a < p else 1j * E[a] for a in range(10)], np.array([1] * p + [-1] * q)


def programme_gammas():
    """g6, g4 exactly as declared in scripts/fst_check2.py; Gamma and gamma_F as in ke10_common.programme_gammas."""
    ctx = dict(np=np, kr=kr, s1=s1, s2=s2, s3=s3, I2=I2)
    src = (SCRIPTS / "fst_check2.py").read_text(encoding="utf-8-sig")
    found = []
    for node in ast.parse(src).body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id in ("g6", "g4") for t in node.targets):
            exec(compile(ast.Module(body=[node], type_ignores=[]), "fst_check2_declarations", "exec"), ctx)
            found.append(node.targets[0].id)
    assert sorted(found) == ["g4", "g6"], found
    g6 = [np.array(g, complex) for g in ctx["g6"]]
    g4 = [np.array(g, complex) for g in ctx["g4"]]
    chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
    chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
    Gam = [np.kron(g, np.eye(4)) for g in g6] + [np.kron(chi6, g) for g in g4]
    gF = np.kron(chi6, np.eye(4)) @ np.kron(np.eye(8), chi4)
    return Gam, np.array([1] * 6 + [-1] * 4), gF


def chirality(Gs):
    """c * product of the given gammas, with c chosen so that the result squares to 1."""
    P = np.eye(Gs[0].shape[0], dtype=complex)
    for g in Gs:
        P = P @ g
    for c in (1, 1j, -1, -1j):
        if np.allclose((c * P) @ (c * P), np.eye(P.shape[0]), atol=TOL):
            return c * P
    raise RuntimeError("no phase makes the product square to 1")


def eig_basis(M, val):
    w, V = np.linalg.eig(M)
    idx = np.where(np.abs(w - val) < 1e-7)[0]
    B, _ = np.linalg.qr(V[:, idx])
    return B


def null_dim_real(cols, tol=1e-8):
    """Dimension of the real solution space of sum_i c_i cols_i = 0 (cols complex vectors), c real."""
    A = np.vstack([np.real(cols), np.imag(cols)])
    sv = np.linalg.svd(A, compute_uv=False)
    return A.shape[1] - int(np.sum(sv > tol * max(1.0, sv[0])))


def centraliser_dim(all_gens, st_gens):
    """Real dimension of {X in span_R(all_gens) : [X, S] = 0 for all S in st_gens}."""
    cols = []
    for X in all_gens:
        cols.append(np.concatenate([(X @ S - S @ X).ravel() for S in st_gens]))
    return null_dim_real(np.array(cols).T)


def commutant_dim(mats, n):
    """Complex dimension of {Y in M_n(C) : [Y, X] = 0 for all X in mats}."""
    rows = []
    I = np.eye(n)
    for X in mats:
        rows.append(np.kron(X, I) - np.kron(I, X.T))   # vec(XY - YX) in row-major vec convention
    A = np.vstack(rows)
    sv = np.linalg.svd(A, compute_uv=False)
    return n * n - int(np.sum(sv > 1e-8 * max(1.0, sv[0])))


def analyse(Gam, eta, st, label):
    n_all = list(range(10))
    it = [a for a in n_all if a not in st]
    gens = {(a, b): 0.5 * Gam[a] @ Gam[b] for a, b in itertools.combinations(n_all, 2)}
    st_gens = [gens[(a, b)] for a, b in itertools.combinations(st, 2)]
    in_gens = [gens[(a, b)] for a, b in itertools.combinations(it, 2)]
    cdim = centraliser_dim(list(gens.values()), st_gens)
    # the internal rotations span the centraliser? (rank of centraliser + internal = centraliser)
    compact = sum(1 for a, b in itertools.combinations(it, 2) if eta[a] == eta[b])
    kpos = int(sum(1 for a in st if eta[a] > 0))
    lor = kpos in (1, 3)
    p_in, q_in = int(sum(1 for a in it if eta[a] > 0)), int(sum(1 for a in it if eta[a] < 0))
    G10 = chirality(Gam)
    B16 = eig_basis(G10, 1.0)
    GS = chirality([Gam[a] for a in st])
    R = lambda X: B16.conj().T @ X @ B16  # noqa: E731  (restriction to the invariant 16)
    halves = []
    for v in (1.0, -1.0):
        H = eig_basis(R(GS), v)
        Rh = lambda X: H.conj().T @ R(X) @ H  # noqa: E731
        n = H.shape[1]
        ci = commutant_dim([Rh(X) for X in in_gens], n)
        cs = commutant_dim([Rh(X) for X in st_gens], n)
        cb = commutant_dim([Rh(X) for X in in_gens + st_gens], n)
        # internal irrep dim d_i with multiplicity m: commutant of (rho_i (x) 1_m) is M_m -> ci = m^2, d_i = n / m
        m_i = int(round(np.sqrt(ci)))
        m_s = int(round(np.sqrt(cs)))
        halves.append((n, n // m_i if m_i else 0, m_i, n // m_s if m_s else 0, m_s, cb))
    ps_possible = cdim >= 21
    print(f"  {label:30s} st sig ({kpos},{4 - kpos}) {'Lorentzian' if lor else 'Euclidean '} | internal so({p_in},{q_in}): "
          f"centraliser dim {cdim:2d} (compact {compact:2d}, {'compact' if compact == cdim else 'NON-compact'}) | "
          + " ; ".join(f"half {i + 1}: {h[0]} = internal {h[1]} x {h[2]}, spacetime {h[3]} x {h[4]}, joint commutant {h[5]}"
                       for i, h in enumerate(halves))
          + f" | PS fits: {ps_possible}")
    return dict(cdim=cdim, compact=compact, lor=lor, halves=halves, p_in=p_in, q_in=q_in)


print("=" * 118)
print("C1a  Clifford checks of the constructed gammas")
for p in range(11):
    Gam, eta = signature_gammas(p, 10 - p)
    err = max(np.max(np.abs(Gam[a] @ Gam[b] + Gam[b] @ Gam[a] - 2 * eta[a] * (a == b) * np.eye(32)))
              for a in range(10) for b in range(10))
    assert err < 1e-12, (p, err)
print("  {Gamma_a, Gamma_b} = 2 eta_ab for all eleven signatures: max residual < 1e-12")

print("=" * 118)
print("C1b  every signature (p,q) and every spacetime choice (k positive, 4-k negative directions)")
summary = []
for p in range(11):
    q = 10 - p
    Gam, eta = signature_gammas(p, q)
    pos, neg = list(range(p)), list(range(p, 10))
    for k in range(max(0, 4 - q), min(4, p) + 1):
        st = pos[:k] + neg[:4 - k]
        r = analyse(Gam, eta, st, f"({p},{q}), k={k}")
        summary.append(((p, q), k, r))

print("=" * 118)
print("C1c  the programme's own Cl(6,4) gammas (scripts/fst_check2.py)")
GamP, etaP, gF = programme_gammas()
err = max(np.max(np.abs(GamP[a] @ GamP[b] + GamP[b] @ GamP[a] - 2 * etaP[a] * (a == b) * np.eye(32)))
          for a in range(10) for b in range(10))
print(f"  Clifford relations, G = diag(+1 x6, -1 x4): max residual {err:.1e}")
G10P = chirality(GamP)
print(f"  gamma_F equals the ten-gamma chirality up to sign: "
      f"{np.allclose(G10P, gF, atol=1e-9) or np.allclose(G10P, -gF, atol=1e-9)}")
pos, neg = list(range(6)), list(range(6, 10))
for k in range(0, 5):
    analyse(GamP, etaP, pos[:k] + neg[:4 - k], f"programme (6,4), k={k}")

print("  all ten directions internal (no spacetime among them): the 16 under so(6) + so(4)")
B16 = eig_basis(gF, 1.0)
R = lambda X: B16.conj().T @ X @ B16  # noqa: E731
so6 = [R(0.5 * GamP[a] @ GamP[b]) for a, b in itertools.combinations(range(6), 2)]
so4 = [R(0.5 * GamP[a] @ GamP[b]) for a, b in itertools.combinations(range(6, 10), 2)]
print(f"    commutant of so(6)+so(4) on the 16: {commutant_dim(so6 + so4, 16)} "
      f"(2 = two inequivalent irreducible pieces, (4,2,1) + (4bar,1,2))")
cp = B16.conj().T @ chirality(GamP[:6]) @ B16
cm = B16.conj().T @ chirality(GamP[6:]) @ B16
for v6 in (1, -1):
    for v4 in (1, -1):
        Pp = (np.eye(16) + v6 * cp) / 2 @ ((np.eye(16) + v4 * cm) / 2)
        d = int(round(np.real(np.trace(Pp))))
        if d:
            print(f"    states with so(6)-chirality {v6:+d} and so(4)-chirality {v4:+d}: {d}"
                  f"  (a 4 or 4bar of su(4) times a (2,1) or (1,2) of su(2) x su(2))")

print("=" * 118)
print("C1d  summary")
lor_compact = [(pq, k) for pq, k, r in summary if r["lor"] and r["compact"] == r["cdim"]]
print(f"  centraliser dimensions found: {sorted(set(r['cdim'] for _, _, r in summary))} (Pati-Salam needs 21)")
print(f"  Lorentzian spacetime with a compact internal group: {lor_compact}")
print(f"  for the fibre's (6,4): " + ", ".join(
    f"k={k}: {'Lorentzian' if r['lor'] else 'Euclidean'}, internal so({r['p_in']},{r['q_in']}) "
    f"{'compact' if r['compact'] == r['cdim'] else 'non-compact'}" for pq, k, r in summary if pq == (6, 4)))
halves = sorted(set((h[1], h[2], h[3], h[4]) for _, _, r in summary for h in r["halves"]))
print(f"  every half of the 16 is (internal irrep dim, multiplicity, spacetime irrep dim, multiplicity) in {halves}")
print("  => after four directions become spacetime, the fermions are 4 Weyl fermions in a 4-dimensional internal irrep;")
print("     never 16 Weyl fermions in (4,2,1) + (4bar,1,2) of an internal su(4) + su(2) + su(2).")
