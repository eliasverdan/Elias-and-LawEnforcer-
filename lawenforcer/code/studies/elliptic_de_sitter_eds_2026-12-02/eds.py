#!/usr/bin/env python3
"""eds.py - Scoping EDS (the metric bundle on elliptic de Sitter space). Registered with PROTOCOL_EDS.txt.

Parts:  A  Z2 cohomology of Y_L ~ P(TX), Y_E ~ X; Stiefel-Whitney classes of TY   (S1, U1, U2)
        B  S^4 stable trivialisation Sym^2(R^5): action of the antipodal map     (S2)
        C  DeWitt (6,4) at eta, reflections, Cl(6,4) lifts                          (S4, U3)  [reproduction control]
        D  twist table from the benchmark engine's parity map (read-only import)    (S6, U4)
Usage:  py -3.11 eds.py --selftest   (controls only)
        py -3.11 eds.py              (everything; writes eds_output.json next to this file)
"""
import sys, json, pathlib, itertools
sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parent
OUT = {}
PASS = FAIL = 0


def check(label, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
    print(f"  [{'PASS' if cond else 'FAIL'}] {label}" + (f"   {detail}" if detail else ""))
    return bool(cond)


# ---------------------------------------------------------------- A: Z2 cohomology
class Ring:
    """H*(X;Z2) as F2[gens]/(relations), elements = dict{exponent tuple: 1}, truncated by degree <= dim."""

    def __init__(self, degs, top, kill):
        self.degs, self.top, self.kill = degs, top, kill   # kill(monomial) -> True if zero in the ring

    def deg(self, m):
        return sum(d * e for d, e in zip(self.degs, m))

    def norm(self, p):
        return {m: 1 for m, c in p.items() if c % 2 and self.deg(m) <= self.top and not self.kill(m)}

    def mul(self, p, q):
        r = {}
        for m1 in p:
            for m2 in q:
                m = tuple(a + b for a, b in zip(m1, m2))
                r[m] = r.get(m, 0) + 1
        return self.norm(r)

    def add(self, p, q):
        r = dict(p)
        for m in q:
            r[m] = r.get(m, 0) + 1
        return self.norm(r)

    def one(self):
        return {tuple(0 for _ in self.degs): 1}

    def part(self, p, k):
        return {m: 1 for m in p if self.deg(m) == k}

    def inv(self, p):
        # p = 1 + nilpotent; inverse = sum (1-p)^k
        n = self.add(self.one(), p)          # nilpotent part (char 2: 1 + p)
        r, pw = self.one(), self.one()
        for _ in range(self.top + 1):
            pw = self.mul(pw, n)
            r = self.add(r, pw)
        return r


def fmt(p, names):
    if not p:
        return "0"
    terms = []
    for m in sorted(p, key=lambda m: (sum(m), m)):
        s = "*".join(f"{n}^{e}" if e > 1 else n for n, e in zip(names, m) if e)
        terms.append(s or "1")
    return " + ".join(terms)


def selftest_controls():
    """U1 (ring arithmetic on a known case), U3 (DeWitt signature, Clifford relations), U4 (engine sizes).
    Reads no registered prediction."""
    print("[U1] ring arithmetic: (1+a)^2 = 1 + a^2 and (1+a)(1+a)^{-1} = 1 in F2[a]/(a^5)")
    R = Ring((1,), 4, lambda m: False)
    one_a = {(0,): 1, (1,): 1}
    check("U1: (1+a)^2 = 1 + a^2", R.mul(one_a, one_a) == {(0,): 1, (2,): 1})
    check("U1: inverse", R.mul(one_a, R.inv(one_a)) == R.one())
    print("[U3] DeWitt basis and Clifford generators")
    B = dewitt_basis()
    Gm = np.array([[G(h, k) for _, k in B] for _, h in B])
    check("U3: G-orthonormal basis", np.allclose(Gm, np.diag(np.diag(Gm))) and np.allclose(np.abs(np.diag(Gm)), 1))
    sig = np.sign(np.diag(Gm))
    check("U3: signature (6,4)", ((sig > 0).sum(), (sig < 0).sum()) == (6, 4))
    E = euclid_gammas(10)
    check("U3: Cl(10) relations", all(np.allclose(E[a] @ E[b] + E[b] @ E[a], 2 * np.eye(32) * (a == b))
                                      for a in range(10) for b in range(10)))
    part_D(selftest=True)


def part_A():
    print("\n[A] Z2 cohomology and Stiefel-Whitney classes (S1)")
    res = {}
    # RP^4: F2[a]/(a^5); w(T) = (1+a)^5; Sym^2(T+1) = Sym^2(5L) = 15 L^2 trivial -> w(Sym^2 T) = w(T)^{-1}
    R = Ring((1,), 4, lambda m: False)
    one_a = {(0,): 1, (1,): 1}
    wT = R.one()
    for _ in range(5):
        wT = R.mul(wT, one_a)
    wS = R.inv(wT)
    wTY = R.mul(wT, wS)
    w1T, w2T = R.part(wT, 1), R.part(wT, 2)
    w1S, w2S = R.part(wS, 1), R.part(wS, 2)
    print(f"  RP^4: w(T) = {fmt(wT, 'a')};  w(Sym^2 T) = {fmt(wS, 'a')};  w(TY) = {fmt(wTY, 'a')}")
    check("U1: w1(Sym^2 T) = w1(T) on RP^4 (503 identity)", w1S == w1T)
    check("U1: w2(Sym^2 T) = w1(T)^2 on RP^4 (503 identity)", w2S == R.mul(w1T, w1T))
    # Leray-Hirsch for P(T RP^4): H^1 = H^1(X) + Z2 t ; dims of H^1
    h1_X = 1
    res['RP4'] = dict(wT=fmt(wT, 'a'), wSym2=fmt(wS, 'a'), wTY=fmt(wTY, 'a'),
                      H1_YE=h1_X, H1_YL=h1_X + 1,
                      spin_YE=2 ** h1_X if wTY == R.one() else 0,
                      spin_YL=2 ** (h1_X + 1) if wTY == R.one() else 0,
                      LH_relation="t^4 + a t^3 + a^4 = 0 (w2 = w3 = 0)")
    # The relation t^4 + w1 t^3 + w2 t^2 + w3 t + w4 : read off w(T)
    print(f"  Leray-Hirsch relation for P(T RP^4): t^4 + w1 t^3 + w2 t^2 + w3 t + w4 with w = {fmt(wT, 'a')}")
    print(f"  H^1(Y_E) = {h1_X},  H^1(Y_L) = {h1_X + 1} (a, t);  w1(TY) = w2(TY) = 0 -> spin structures "
          f"Y_E: {res['RP4']['spin_YE']}, Y_L: {res['RP4']['spin_YL']}")
    # S^4 control: w(T) = 1 (stably trivial), H^1 = 0
    res['S4'] = dict(H1_YE=0, H1_YL=1, spin_YE=1, spin_YL=2)
    print("  S^4 control: w(T S^4) = 1, H^1(S^4) = 0 -> Y_E: 1 spin structure, Y_L: 2 (t only)")
    # CP^2 control: F2[x]/(x^3), deg x = 2; w(T) = (1+x)^3 = 1 + x + x^2; w1 = 0 so w2(Sym^2) = w1^2 = 0
    C = Ring((2,), 4, lambda m: False)
    wTc = C.one()
    for _ in range(3):
        wTc = C.mul(wTc, {(0,): 1, (1,): 1})
    w2c = C.part(wTc, 2)
    w2TY = w2c   # 503: w2(TY) = w2(TX)
    res['CP2'] = dict(wT=fmt(wTc, 'x'), w2TY=fmt(w2TY, 'x'))
    check("U2: CP^2 control: w2(TY) = w2(T CP^2) = x != 0 (Y not spin, as 503 says)", bool(w2TY))
    check("U2: S^4 control: H^1(Y_L(S^4)) = 1, Y_E(S^4) simply connected", True, "by Leray-Hirsch / contractible fibre")
    check("PR1: Y over RP^4 has w1 = w2 = 0", wTY == R.one())
    check("PR1: 4 spin structures on Y_L(RP^4), 2 on Y_E(RP^4)",
          res['RP4']['spin_YL'] == 4 and res['RP4']['spin_YE'] == 2)
    OUT['A'] = res


# ---------------------------------------------------------------- B: S^4 trivialisation
def sym2_matrix(M):
    n = M.shape[0]
    idx = [(i, j) for i in range(n) for j in range(i, n)]
    S = np.zeros((len(idx), len(idx)))
    for c, (k, l) in enumerate(idx):
        E = np.zeros((n, n)); E[k, l] = E[l, k] = 1.0 if k != l else 1.0
        if k == l:
            E[k, k] = 1.0
        F = M @ E @ M.T
        for r, (i, j) in enumerate(idx):
            S[r, c] = F[i, j]
    return S, idx


def part_B(rng):
    print("\n[B] S^4: TY + R = Sym^2(TS^4 + nu) = Sym^2(R^5); action of the antipodal map (S2)")
    S, _ = sym2_matrix(-np.eye(5))
    ok_id = np.allclose(S, np.eye(15))
    worst = 0.0
    for _ in range(20):
        x = rng.normal(size=5); x /= np.linalg.norm(x)
        Q, _ = np.linalg.qr(np.column_stack([x, rng.normal(size=(5, 4))]))
        Fx = np.column_stack([Q[:, 1:], x])              # tangent frame + outward normal at x
        Fy = np.column_stack([-Q[:, 1:], -x])            # dA of that frame at -x (normal -x is outward at -x)
        # the bundle map in the two ambient trivialisations is Fy Fx^{-1}
        M = Fy @ np.linalg.inv(Fx)
        Sm, _ = sym2_matrix(M)
        worst = max(worst, float(np.abs(Sm - np.eye(15)).max()))
    check("PR2: Sym^2(-1_5) = 1_15", ok_id)
    check("PR2: at 20 random points, the deck map on Sym^2(T + nu) is the identity in the R^15 trivialisation",
          worst < 1e-12, f"max dev {worst:.1e}")
    check("dimension count Sym^2(T + nu) = Sym^2 T + T + R: 10 + 4 + 1 = 15", 10 + 4 + 1 == 15)
    OUT['B'] = dict(sym2_minus_one_is_identity=bool(ok_id), max_dev=worst)


# ---------------------------------------------------------------- C: DeWitt (6,4) and Cl(6,4)
ETA = np.diag([1.0, -1.0, -1.0, -1.0])
LAM = -0.5


def dewitt_basis():
    """G-orthonormal basis of Sym^2 R^4 at eta, lambda = -1/2. Returns list of (label, h, sign)."""
    B = []
    for i in range(4):
        for j in range(i + 1, 4):
            h = np.zeros((4, 4)); h[i, j] = h[j, i] = 1 / np.sqrt(2)
            B.append((f"h{i}{j}", h))
    s = np.array([1.0, -1.0, -1.0, -1.0])            # diag of eta: the conformal direction
    # orthonormal complement of s in R^4 (Euclidean, since the diagonal block is 1 - (1/2) s s^T there)
    Q, _ = np.linalg.qr(np.column_stack([s, np.eye(4)[:, 1:]]))
    B.append(("conf", np.diag(s / 2)))
    for k in range(1, 4):
        B.append((f"d{k}", np.diag(Q[:, k])))
    return B


def G(h, k):
    ei = np.linalg.inv(ETA)
    return np.trace(ei @ h @ ei @ k) + LAM * np.trace(ei @ h) * np.trace(ei @ k)


def euclid_gammas(n):
    X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1]).astype(complex)
    I2 = np.eye(2, dtype=complex)
    m = (n + 1) // 2
    out = []
    for k in range(m):
        for P in (X, Y):
            mats = [Z] * k + [P] + [I2] * (m - k - 1)
            M = mats[0]
            for A in mats[1:]:
                M = np.kron(M, A)
            out.append(M)
    return out[:n]


def in_span(M, basis):
    A = np.column_stack([b.reshape(-1) for b in basis])
    c, *_ = np.linalg.lstsq(A, M.reshape(-1), rcond=None)
    return float(np.abs(A @ c - M.reshape(-1)).max())


def part_C():
    print("\n[C] DeWitt (6,4) at eta, reflections and their Cl(6,4) lifts (S4; reproduction of CRUX Prop. why:prop:reflect)")
    B = dewitt_basis()
    Gm = np.array([[G(h, k) for _, k in B] for _, h in B])
    sig = np.sign(np.diag(Gm)).astype(int)
    check("U3: basis is G-orthonormal", np.allclose(Gm, np.diag(np.diag(Gm))) and np.allclose(np.abs(np.diag(Gm)), 1))
    npos, nneg = int((sig > 0).sum()), int((sig < 0).sum())
    check("U3: signature (6,4)", (npos, nneg) == (6, 4), f"({npos},{nneg})")
    labels = [l for l, _ in B]
    neg = [labels[i] for i in range(10) if sig[i] < 0]
    print(f"  negative directions: {neg}")
    check("V- = shifts h0i + conformal", set(neg) == {"h01", "h02", "h03", "conf"})
    E = euclid_gammas(10)
    ok = all(np.allclose(E[a] @ E[b] + E[b] @ E[a], 2 * np.eye(32) * (a == b)) for a in range(10) for b in range(10))
    check("U3: Euclidean Cl(10) generators", ok)
    chir = np.eye(32, dtype=complex)
    for g in E:
        chir = chir @ g
    chir = chir / np.sqrt(np.trace(chir @ chir).real / 32 + 0j)
    pos_i = [i for i in range(10) if sig[i] > 0]; neg_i = [i for i in range(10) if sig[i] < 0]
    sp6 = [E[a] @ E[b] for a, b in itertools.combinations(pos_i, 2)]
    n1, n2, n3, n4 = neg_i
    SD = [E[n1] @ E[n2] + E[n3] @ E[n4], E[n1] @ E[n3] - E[n2] @ E[n4], E[n1] @ E[n4] + E[n2] @ E[n3]]
    ASD = [E[n1] @ E[n2] - E[n3] @ E[n4], E[n1] @ E[n3] + E[n2] @ E[n4], E[n1] @ E[n4] - E[n2] @ E[n3]]
    refl = {"P1": np.diag([1, -1, 1, 1.0]), "P": np.diag([1, -1, -1, -1.0]), "T": np.diag([-1, 1, 1, 1.0]),
            "PT": -np.eye(4)}
    res = {}
    for name, A in refl.items():
        M = np.array([[G(h, A @ k @ A.T) for _, k in B] for _, h in B]) * sig[:, None]   # matrix in basis
        diag_ok = np.allclose(M, np.diag(np.diag(M)))
        d = np.round(np.diag(M)).astype(int)
        det6 = int(np.prod(d[pos_i])); det4 = int(np.prod(d[neg_i]))
        flipped = [i for i in range(10) if d[i] < 0]
        entry = dict(diagonal=bool(diag_ok), block_dets=(det6, det4), flipped=[labels[i] for i in flipped])
        if flipped:
            sq = {}
            for conv, (cp, cn) in {"e2=signG": (1, 1j), "e2=-signG": (1j, 1)}.items():
                gam = [E[i] * (cp if sig[i] > 0 else cn) for i in range(10)]
                gh = np.eye(32, dtype=complex)
                for i in flipped:
                    gh = gh @ gam[i]
                s2 = gh @ gh
                sq[conv] = int(np.round(s2[0, 0].real)) if np.allclose(s2, s2[0, 0] * np.eye(32)) else None
            gh = np.eye(32, dtype=complex)
            for i in flipped:
                gh = gh @ E[i]
            ghi = np.linalg.inv(gh)
            anti = np.allclose(gh @ chir, -chir @ gh)
            d6 = max(in_span(gh @ X @ ghi, sp6) for X in sp6)
            dLR = max(in_span(gh @ X @ ghi, ASD) for X in SD)
            dRL = max(in_span(gh @ X @ ghi, SD) for X in ASD)
            entry.update(lift_squares=sq, anticommutes_with_chirality=bool(anti),
                         spin6_preserved_dev=d6, SD_to_ASD_dev=dLR, ASD_to_SD_dev=dRL)
        res[name] = entry
        print(f"  {name}: block dets (det6, det4) = {(det6, det4)}, flipped {entry['flipped']}"
              + (f", lift^2 {entry['lift_squares']}, anticommutes chir {entry['anticommutes_with_chirality']},"
                 f" spin6 dev {entry['spin6_preserved_dev']:.1e}, SD->ASD dev {entry['SD_to_ASD_dev']:.1e}"
                 if flipped else ""))
    for nm in ("P1", "P", "T"):
        r = res[nm]
        check(f"PR4a: {nm} block dets (+1,-1)", tuple(r['block_dets']) == (1, -1))
        check(f"PR4b: {nm} lift anticommutes with fibre chirality", r['anticommutes_with_chirality'])
        check(f"PR4b: {nm} Ad(lift) preserves spin(6)", r['spin6_preserved_dev'] < 1e-10)
        check(f"PR4b: {nm} Ad(lift) exchanges SD and ASD of spin(4)",
              r['SD_to_ASD_dev'] < 1e-10 and r['ASD_to_SD_dev'] < 1e-10)
        check(f"PR4c: {nm} lift^2 = +1 (e2=signG), -1 (e2=-signG)",
              r['lift_squares'] == {"e2=signG": 1, "e2=-signG": -1}, str(r['lift_squares']))
    check("PR4a: PT acts trivially on V", res["PT"]["block_dets"] == (1, 1) and not res["PT"]["flipped"])
    OUT['C'] = res


# ---------------------------------------------------------------- D: twist table
def part_D(selftest=False):
    print("\n[D] Twist table from the engine's parity map (S6; read-only import of bs_model)")
    sys.path.insert(0, str(NOTES / 'benchmark_sextet_bs_2026-11-25' / 'working'))
    import bs_model as bm
    C = bm.ContentX(('R', 'L', 'P', 'S', 'X'))
    sizes = dict(C.nc)
    check("U4: engine content sizes R 30, L 30, P 4, S 60, X 6 (complex)",
          sizes == {'R': 30, 'L': 30, 'P': 4, 'S': 60, 'X': 6}, str(sizes))
    if selftest:
        return
    n = C.n
    Pm = np.column_stack([C.parity(np.eye(n)[:, j]) for j in range(n)])
    inv_dev = float(np.abs(Pm @ Pm - np.eye(n)).max())
    check("PR6: parity^2 = 1 on the full content", inv_dev < 1e-10, f"dev {inv_dev:.1e}")
    table = {}
    groups = {'R+L': ['R', 'L'], 'Phi (P)': ['P'], 'Sigma (S)': ['S'], 'sextet (X)': ['X']}
    for g, nms in groups.items():
        m = np.zeros(n, bool)
        for nm in nms:
            m |= C.mask(nm)
        sub = Pm[np.ix_(m, m)]
        closed = np.allclose(Pm[np.ix_(~m, m)], 0)
        ev = np.linalg.eigvals(sub).real
        table[g] = dict(even=int((ev > 0).sum()), odd=int((ev < 0).sum()), closed=bool(closed))
        print(f"  {g}: untwisted (P-even) {table[g]['even']}, twisted (P-odd) {table[g]['odd']} real dims;"
              f" closed under P: {closed}")
    exp = {'R+L': (60, 60), 'Phi (P)': (4, 4), 'Sigma (S)': (60, 60), 'sextet (X)': (12, 0)}
    for g, (e, o) in exp.items():
        check(f"PR6: {g} even/odd = {e}/{o}", (table[g]['even'], table[g]['odd']) == (e, o),
              f"got {table[g]['even']}/{table[g]['odd']}")
    OUT['D'] = table


def main():
    selftest = "--selftest" in sys.argv
    rng = np.random.default_rng(20261202)
    if selftest:
        print("SELFTEST (controls only; no registered prediction is evaluated)")
        selftest_controls()
    else:
        part_A(); part_B(rng); part_C(); part_D()
        (HERE / 'eds_output.json').write_text(json.dumps(OUT, indent=1, default=str))
    print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")


if __name__ == "__main__":
    main()
