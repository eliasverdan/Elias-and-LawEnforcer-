"""Referee check for ITER_05 sec. 3.1-3.2 (vacuum-bit loop, iteration 5). Independent construction:
  - the 16 as the even-occupation Fock space of five fermionic modes (creation/annihilation operators,
    Jordan-Wigner), modes 1-3 = V6 (Gamma_1..Gamma_6), modes 4-5 = V4 (Gamma_7..Gamma_10);
  - End(16) = 1 + 45 + 210 by the eigenspaces of the so(10) Casimir of the ADJOINT action on End(16) (no grade spans);
  - Herm(R) = (1,1) + (15,1) + (1,3) + (15,3) by the su(4) and su(2)_R adjoint Casimirs on Herm(R) (no products of
    generators, no partial traces);
  - R with its explicit tensor basis C^4 (x) C^2 read off the Fock states, so rank-one points h h^dagger have an exact
    Schmidt decomposition;
  - the whole computation repeated after a random U(32) conjugation of the gamma matrices (basis independence).
Also: the (6,4) statement (only theta-even elements overlap 0_L (+) G; the SO(6,4)-invariant form is +1 on them) and the
C8 statement (the theta-odd components of SO(6,4)-covariant 45 and 210 multiplets, by PS content, have negative norm).
Run from file; output to ref5_clifford_runN_output.txt.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import itertools
import os
import sys
import time

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np  # noqa: E402

rng = np.random.default_rng(5171017)
T0 = time.time()
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


# ---------------------------------------------------------------- Fock space and gamma matrices
I2 = np.eye(2, dtype=complex)
Z = np.diag([1.0, -1.0]).astype(complex)
sm = np.array([[0, 1], [0, 0]], dtype=complex)   # |1> -> |0>  (occupation basis |0>, |1>)


def kron_list(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


a = [kron_list([Z] * j + [sm] + [I2] * (4 - j)) for j in range(5)]      # annihilation operators a_1..a_5
ok = all(np.allclose(a[j] @ a[k].conj().T + a[k].conj().T @ a[j], (j == k) * np.eye(32)) and
         np.allclose(a[j] @ a[k] + a[k] @ a[j], 0) for j in range(5) for k in range(5))
check("F0 canonical anticommutation relations of the five Fock modes", ok)
Gam0 = []
for j in range(5):
    Gam0.append(a[j] + a[j].conj().T)
    Gam0.append(1j * (a[j] - a[j].conj().T))
ok = all(np.allclose(Gam0[p] @ Gam0[q] + Gam0[q] @ Gam0[p], 2 * (p == q) * np.eye(32)) for p in range(10) for q in range(10))
check("F1 Gamma_{2j-1} = a_j + a_j^dag, Gamma_{2j} = i(a_j - a_j^dag): Hermitian Clifford generators", ok and
      all(np.allclose(g, g.conj().T) for g in Gam0))

occ = np.array([[(idx >> (4 - j)) & 1 for j in range(5)] for idx in range(32)])     # occupation of mode j in state idx
Ntot = occ.sum(1)
even = np.where(Ntot % 2 == 0)[0]
parity = np.diag((-1.0) ** Ntot).astype(complex)
check("F2 (-1)^N anticommutes with every Gamma (chirality)", all(np.allclose(parity @ g + g @ parity, 0) for g in Gam0))

# R inside the 16: colour states with N_c even (|000>, |110>, |101>, |011>) times weak states with N_w even (|00>, |11>)
col_states = [(0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)]
weak_states = [(0, 0), (1, 1)]


def fock_index(bits):
    return int(sum(b << (4 - j) for j, b in enumerate(bits)))


ER32 = np.zeros((32, 8), dtype=complex)          # columns: e_(I,a), index p = 2I + a
for I, cs in enumerate(col_states):
    for aa, ws in enumerate(weak_states):
        ER32[fock_index(cs + ws), 2 * I + aa] = 1.0


def run_frame(Gam, label, ER):
    """Everything in one frame. Gam: 10 gamma matrices (32x32); ER: 32x8 isometry onto R (columns = tensor basis)."""
    print(f"\n=== frame: {label}", flush=True)
    G11 = np.linalg.multi_dot(Gam) * (-1j) ** 5
    w, U = np.linalg.eigh((G11 + G11.conj().T) / 2)
    # choose the chirality half that contains R
    Pplus = U[:, w > 0] @ U[:, w > 0].conj().T
    if np.linalg.norm(Pplus @ ER - ER) < 1e-9:
        U16 = U[:, w > 0]
    else:
        U16 = U[:, w < 0]
    check(f"{label}: R lies in one chirality half (the 16)", np.linalg.norm(U16 @ U16.conj().T @ ER - ER) < 1e-9)
    r16 = lambda M: U16.conj().T @ M @ U16
    ER16 = U16.conj().T @ ER                           # 16 x 8 isometry
    Sg = {(p, q): r16(0.5j * Gam[p] @ Gam[q]) for p in range(10) for q in range(p + 1, 10)}   # Hermitian so(10)
    # ---- so(10) Casimir of the adjoint action on End(16) (256 x 256 superoperator on vec(X), row-major)
    n = 16
    Id = np.eye(n)
    C10 = np.zeros((n * n, n * n), dtype=complex)
    for T in Sg.values():
        adT = np.kron(T, Id) - np.kron(Id, T.T)        # vec(T X - X T) for row-major vec
        C10 += adT @ adT
    ev, EV = np.linalg.eigh((C10 + C10.conj().T) / 2)
    vals = np.round(ev, 6)
    uniq = sorted(set(vals))
    mult = {u: int(np.sum(vals == u)) for u in uniq}
    print(f"   so(10) adjoint Casimir on End(16): eigenvalues {mult}")
    check(f"{label}: End(16) = 1 + 45 + 210 by the adjoint Casimir (multiplicities 1, 45, 210)",
          sorted(mult.values()) == [1, 45, 210])
    proj = {}
    for u in uniq:
        V = EV[:, vals == u]
        proj[mult[u]] = V @ V.conj().T
    P1, P45, P210 = proj[1], proj[45], proj[210]
    # ---- PS Casimirs on Herm(R) (8 x 8): su(4) from V6 generators, su(2)_R from V4 generators restricted to R
    rR = lambda M: ER16.conj().T @ M @ ER16
    T6 = [rR(Sg[(p, q)]) for p in range(6) for q in range(p + 1, 6)]
    T4 = [rR(Sg[(p, q)]) for p in range(6, 10) for q in range(p + 1, 10)]
    # does R carry su(2)_R as the nontrivial part of so(4)? (the other su(2) acts trivially on R)
    m = 8
    Idm = np.eye(m)
    C4 = sum((np.kron(T, Idm) - np.kron(Idm, T.T)) @ (np.kron(T, Idm) - np.kron(Idm, T.T)) for T in T6)
    C2 = sum((np.kron(T, Idm) - np.kron(Idm, T.T)) @ (np.kron(T, Idm) - np.kron(Idm, T.T)) for T in T4)
    check(f"{label}: the su(4) and so(4) adjoint Casimirs on End(R) commute",
          np.allclose(C4 @ C2, C2 @ C4, atol=1e-10))
    Cmix = C4 + np.pi * C2
    ev2, EV2 = np.linalg.eigh((Cmix + Cmix.conj().T) / 2)
    ev4 = np.real(np.einsum('ij,jk,ki->i', EV2.conj().T, C4, EV2))
    ev2b = np.real(np.einsum('ij,jk,ki->i', EV2.conj().T, C2, EV2))
    cls = {}
    for i in range(m * m):
        key = (round(ev4[i], 6), round(ev2b[i], 6))
        cls.setdefault(key, []).append(i)
    dims = {k: len(v) for k, v in cls.items()}
    print(f"   PS classes on End(R) (su4 Casimir, so4 Casimir): {dims}")
    names = {}
    for k, v in cls.items():
        z4, z2 = abs(k[0]) < 1e-6, abs(k[1]) < 1e-6
        names[('(1,1)' if z4 and z2 else '(15,1)' if (not z4) and z2 else '(1,3)' if z4 else '(15,3)')] = v
    check(f"{label}: End(R) = (1,1) + (15,1) + (1,3) + (15,3) with dimensions 1, 15, 3, 45",
          {k: len(v) for k, v in names.items()} == {'(1,1)': 1, '(15,1)': 15, '(1,3)': 3, '(15,3)': 45})
    Ppiece = {k: EV2[:, v] @ EV2[:, v].conj().T for k, v in names.items()}

    def vecR(X):
        return X.reshape(-1)

    def unvec(v, d):
        return v.reshape(d, d)

    def emb(G):
        return ER16 @ G @ ER16.conj().T                 # X = 0_L (+) G on the 16

    nrm = lambda X: float(np.real(np.vdot(X, X)))
    # shares of each PS piece of G in 1, 45, 210
    pred = {'(1,1)': (0.5, 0.0, 0.5), '(15,1)': (0.0, 0.5, 0.5), '(1,3)': (0.0, 1.0, 0.0), '(15,3)': (0.0, 0.0, 1.0)}
    worst = 0.0
    print("   shares of |G_piece|^2 in (1, 45, 210):")
    for k in ('(1,1)', '(15,1)', '(1,3)', '(15,3)'):
        for trial in range(6):
            Xr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
            Gh = Xr + Xr.conj().T
            Gp = unvec(Ppiece[k] @ vecR(Gh), 8)
            Gp = (Gp + Gp.conj().T) / 2
            X = emb(Gp)
            sh = tuple(nrm(unvec(P @ vecR(X), 16)) / nrm(Gp) for P in (P1, P45, P210))
            worst = max(worst, max(abs(x - y) for x, y in zip(sh, pred[k])))
        print(f"      {k:7s}  {sh[0]:.6f}  {sh[1]:.6f}  {sh[2]:.6f}")
    check(f"{label}: shares (1,1) 1/2,0,1/2; (15,1) 0,1/2,1/2; (1,3) 0,1,0; (15,3) 0,0,1", worst < 1e-10, f"{worst:.1e}")
    # rank-one points with exact Schmidt decomposition in the tensor basis of R
    worst7 = 0.0
    for trial in range(40):
        th = rng.uniform(0, np.pi / 2)
        x_, y_ = np.cos(th), np.sin(th)
        Uc, _ = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))
        Uw, _ = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
        Mh = x_ * np.outer(Uc[:, 0], Uw[:, 0]) + y_ * np.outer(Uc[:, 1], Uw[:, 1])
        h = Mh.reshape(8)                                 # h[2I + a]
        delta = x_ ** 2 * y_ ** 2
        G = np.outer(h, h.conj())
        X = emb(G)
        got = [nrm(unvec(P @ vecR(X), 16)) for P in (P1, P45, P210)]
        exp = [1 / 16, 5 / 16 - delta, 10 / 16 + delta]
        pieces = {k: nrm(unvec(Ppiece[k] @ vecR(G), 8)) for k in Ppiece}
        exp_p = {'(1,1)': 1 / 8, '(15,1)': 3 / 8 - delta, '(1,3)': 1 / 8 - delta / 2, '(15,3)': 3 / 8 + 1.5 * delta}
        worst7 = max(worst7, max(abs(g_ - e_) for g_, e_ in zip(got, exp)), max(abs(pieces[k] - exp_p[k]) for k in exp_p))
    check(f"{label}: rank-one h h^dag (exact Schmidt delta): |P1 X|^2 = 1/16, |P45 X|^2 = 5/16 - delta, "
          f"|P210 X|^2 = 10/16 + delta; pieces 1/8, 3/8 - delta, 1/8 - delta/2, 3/8 + 3 delta/2", worst7 < 1e-10,
          f"{worst7:.1e}")
    # eta_eff for one coupling per grade: slope of -(c45|P45X|^2 + c210|P210X|^2) in delta is c45 - c210
    for c45, c210 in ((1.0, 0.7), (0.8, 1.3)):
        ds, Es = [], []
        for th in np.linspace(0, np.pi / 4, 9):
            Mh = np.cos(th) * np.outer(np.eye(4)[3], np.eye(2)[0]) + np.sin(th) * np.outer(np.eye(4)[0], np.eye(2)[1])
            h = Mh.reshape(8)
            X = emb(np.outer(h, h.conj()))
            ds.append(np.cos(th) ** 2 * np.sin(th) ** 2)
            Es.append(-(c45 * nrm(unvec(P45 @ vecR(X), 16)) + c210 * nrm(unvec(P210 @ vecR(X), 16))))
        slope = np.polyfit(ds, Es, 1)[0]
        check(f"{label}: exchange on the rank-one orbit = const + (c45 - c210) delta at (c45, c210) = ({c45}, {c210})",
              abs(slope - (c45 - c210)) < 1e-10, f"slope {slope:.12f}")
    # the induced identities: F1 couplings c1 = (c45 + c210)/2, c3 = c45, c13 = c210, d = c210/16
    worst8 = 0.0
    for trial in range(20):
        Hm = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
        Hm = Hm + Hm.T
        G = Hm @ Hm.conj().T
        X = emb(G)
        t = np.trace(G).real
        pc = {k: nrm(unvec(Ppiece[k] @ vecR(G), 8)) for k in Ppiece}
        c45, c210 = rng.uniform(0.3, 2.0, size=2)
        lhs = c45 * nrm(unvec(P45 @ vecR(X), 16)) + c210 * nrm(unvec(P210 @ vecR(X), 16))
        rhs = (c45 + c210) / 2 * pc['(15,1)'] + c45 * pc['(1,3)'] + c210 * pc['(15,3)'] + c210 * t ** 2 / 16
        worst8 = max(worst8, abs(lhs - rhs) / abs(lhs))
    check(f"{label}: general H: c45|P45X|^2 + c210|P210X|^2 = (c45+c210)/2 |G151|^2 + c45 |G13|^2 + c210 |G153|^2 "
          f"+ c210 t^2/16", worst8 < 1e-10, f"{worst8:.1e}")
    # ---- (6,4): Gamma'_a = Gamma_a (a in V6), i Gamma_a (a in V4)
    Gp_ = [Gam[p] if p < 6 else 1j * Gam[p] for p in range(10)]
    eta = [1] * 6 + [-1] * 4
    Gh = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    Xg = emb(Gh + Gh.conj().T)
    over, normsign = {}, {}
    elems = {}
    for k in (2, 4):
        for A in itertools.combinations(range(10), k):
            eA = r16(np.linalg.multi_dot([Gp_[p] for p in A]))
            eArev = r16(np.linalg.multi_dot([Gp_[p] for p in reversed(A)]))
            n4 = sum(p >= 6 for p in A)
            over.setdefault((k, n4), []).append(abs(np.trace(eA.conj().T @ Xg)))
            B = np.trace(eArev @ eA) / 16                          # the reversal form B(e_A, e_A)
            normsign.setdefault((k, n4), []).append(B)
            elems[A] = (eA, eArev)
    ok_ov, ok_sign = True, True
    for key in sorted(over):
        mx = max(over[key])
        sg = np.array(normsign[key])
        print(f"   grade {key[0]} n4 = {key[1]}: max |overlap with 0 (+) G| {mx:.3e};  B(e_A,e_A) in "
              f"[{sg.real.min():+.3f}, {sg.real.max():+.3f}] (imag {np.abs(sg.imag).max():.1e})")
        if key[1] % 2 == 1:
            ok_ov &= mx < 1e-10
        ok_sign &= np.allclose(sg, (-1) ** key[1])
    check(f"{label}: only theta-even (n4 even) elements overlap 0_L (+) G", ok_ov)
    check(f"{label}: the reversal form B(e_A, e_A) = (-1)^n4 (+1 on every theta-even element)", ok_sign)
    # invariance of B under so(6,4) boosts: B([S,A],C) + B(A,[S,C]) = 0 for random A, C in Lambda^2 + Lambda^4
    worstinv = 0.0
    keys = list(elems.keys())
    for trial in range(30):
        i6, a4 = rng.integers(0, 6), rng.integers(6, 10)
        S_ = r16(0.5 * Gp_[i6] @ Gp_[a4])
        A = keys[rng.integers(len(keys))]
        C = keys[rng.integers(len(keys))]
        eA, eArev = elems[A]
        eC, eCrev = elems[C]
        comA = S_ @ eA - eA @ S_
        comC = S_ @ eC - eC @ S_
        # (S A - A S)^rev = A^rev S^rev - S^rev A^rev, with S^rev = -S
        comArev = eArev @ (-S_) - (-S_) @ eArev
        val = np.trace(comArev @ eC) + np.trace(eArev @ comC)
        worstinv = max(worstinv, abs(val))
    check(f"{label}: the reversal form is invariant under so(6,4) boosts (mixed V6-V4 generators)", worstinv < 1e-9,
          f"{worstinv:.1e}")
    # ---- C8: PS content of the theta-odd (negative-norm) components of Lambda^2 and Lambda^4
    so6 = [r16(0.5j * Gam[p] @ Gam[q]) for p in range(6) for q in range(p + 1, 6)]
    so4 = [r16(0.5j * Gam[p] @ Gam[q]) for p in range(6, 10) for q in range(p + 1, 10)]

    def cas_on_span(mats, gens):
        """Casimir of the adjoint action restricted to span(mats): eigenvalue multiset."""
        V = np.array([mm.reshape(-1) for mm in mats]).T
        Q, _ = np.linalg.qr(V)
        Cm = np.zeros((Q.shape[1], Q.shape[1]), dtype=complex)
        for T in gens:
            ad = np.kron(T, np.eye(16)) - np.kron(np.eye(16), T.T)
            Cm += Q.conj().T @ ad @ ad @ Q
        return np.round(np.linalg.eigvalsh((Cm + Cm.conj().T) / 2), 5)

    for k in (2, 4):
        odd = [elems[A][0] for A in elems if len(A) == k and sum(p >= 6 for p in A) % 2 == 1]
        c6 = cas_on_span(odd, so6)
        c4 = cas_on_span(odd, so4)
        print(f"   grade {k}, theta-odd span: dim {len(odd)}; so(6) Casimir values {dict(zip(*np.unique(c6, return_counts=True)))}; "
              f"so(4) Casimir values {dict(zip(*np.unique(c4, return_counts=True)))}")
    return P1, P45, P210


P = run_frame(Gam0, "Fock basis", ER32)
# random U(32) conjugation of the gamma matrices; R's tensor basis is carried along (Gamma -> U Gamma U^dag)
Ur, _ = np.linalg.qr(rng.normal(size=(32, 32)) + 1j * rng.normal(size=(32, 32)))
GamU = [Ur @ g @ Ur.conj().T for g in Gam0]
run_frame(GamU, "random U(32) frame", Ur @ ER32)
print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")
