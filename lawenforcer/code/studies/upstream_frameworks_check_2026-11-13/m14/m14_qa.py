"""Test M14, Q-a (M14_PROTOCOL.txt P1-P7): does S_F = (1/2) Tr psi^T C Gamma^A [X_A, psi] exist for one Weyl
(Majorana-Weyl) spinor? Output: m14_qa_output.txt (stdout is tee'd by the caller)."""
import sys

import numpy as np

from m14_common import (K_of, charge_conjugations, chirality, clifford_residual, halves, random_hermitian_int,
                        real_structures, signature_gammas, uN_basis)

sys.stdout.reconfigure(newline="\n")
SEED = 20261113
Z = lambda M: float(np.max(np.abs(M))) if M.size else 0.0  # noqa: E731


def analyse(p, q, verbose=True):
    n = p + q
    Gam, eta, (pos, neg) = signature_gammas(p, q)
    d = Gam[0].shape[0]
    res = clifford_residual(Gam, eta)
    assert res == 0.0, (p, q, res)
    Gs, c = chirality(Gam)
    ip, im = halves(Gs)
    Cs = charge_conjugations(Gam)
    RS = real_structures(Gam, Gs)
    maj = [r for r in RS if r["s"] is not None and r["BBstar"] == 1]
    mw = [r for r in maj if r["chir"] == 1]
    # C_- proportional to C_+ Gamma_*
    Cp, Cm = Cs[1]["C"], Cs[-1]["C"]
    X = Cp @ Gs
    k = np.argmax(np.abs(X))
    ratio = Cm.flat[k] / X.flat[k]
    prop = np.array_equal(Cm, ratio * X)
    rows = []
    for sgn in (1, -1):
        C = Cs[sgn]["C"]
        for hname, idx, oth in (("S+", ip, im), ("S-", im, ip)):
            pres, sym = set(), set()
            for g in Gam:
                M = C @ g
                blk = M[np.ix_(idx, idx)]
                mixed = max(Z(M[np.ix_(idx, oth)]), Z(M[np.ix_(oth, idx)]))
                pres.add(bool(Z(blk) > 0 and mixed == 0))
                if Z(blk) > 0:
                    sym.add("SYM" if np.array_equal(blk.T, blk) else ("ANTISYM" if np.array_equal(blk.T, -blk) else "NEITHER"))
                else:
                    sym.add("zero-block")
            assert len(pres) == 1 and len(sym) == 1, (p, q, sgn, hname, pres, sym)
            rows.append((sgn, Cs[sgn]["eps"], hname, pres.pop(), sym.pop()))
    if verbose:
        print(f"({p},{q})  n={n}  dim {d}  Clifford residual {res:.0f}  chirality phase c={c}  "
              f"real gammas {RS[0]['n_real']}, imaginary {RS[0]['n_imag']}")
        for r in RS:
            print(f"    {r['name']}: B Gamma^* B^-1 = {r['s']} Gamma ; B B^* = {r['BBstar']:+d} ; "
                  f"B Gamma_*^* B^-1 = {r['chir']:+d} Gamma_*")
        print(f"    Majorana: {'yes' if maj else 'no'} ; Majorana-Weyl: {'yes' if mw else 'no'} ; "
              f"C_- proportional to C_+ Gamma_*: {prop}")
        for sgn, eps, hname, pr, sy in rows:
            ex = "S_F EXISTS" if (pr and sy == "SYM") else "S_F VANISHES"
            print(f"    C_{'+' if sgn > 0 else '-'} (C^T = {eps:+d} C)  half {hname}: chirality-preserving {pr!s:5s} "
                  f"C Gamma_A on the half: {sy:10s} -> {ex} (rule P4)")
    return dict(Gam=Gam, eta=eta, Gs=Gs, ip=ip, im=im, Cs=Cs, maj=bool(maj), mw=bool(mw), rows=rows, d=d)


def grassmann_check(p, q, N, rng):
    """Protocol P5: Q = sum_A K(X^A) (x) (C Gamma_A)|half for generic Hermitian X^A; S_F = 0 iff Q - Q^T = 0."""
    a = analyse(p, q, verbose=False)
    T, _ = uN_basis(N)
    Xs = [random_hermitian_int(rng, N) for _ in a["Gam"]]
    Ks = [K_of(X, T) for X in Xs]
    out = []
    for sgn in (1, -1):
        C = a["Cs"][sgn]["C"]
        for hname, idx in (("S+", a["ip"]), ("S-", a["im"])):
            Q = sum(np.kron(K, (C @ g)[np.ix_(idx, idx)]) for K, g in zip(Ks, a["Gam"]))
            anti, symm = Z(Q - Q.T), Z(Q + Q.T)
            # doubled spinor: Q2 = eps (x) Q
            eps2 = np.array([[0, 1], [-1, 0]])
            Q2 = np.kron(eps2, Q)
            anti2 = Z(Q2 - Q2.T)
            out.append((sgn, hname, anti, symm, anti2))
            print(f"    ({p},{q}) N={N} C_{'+' if sgn > 0 else '-'} {hname}: size {Q.shape[0]:4d}  max|Q - Q^T| = {anti:8.1f}"
                  f"  max|Q + Q^T| = {symm:8.1f}  -> single spinor: {'S_F EXISTS' if anti > 0 else 'S_F = 0 identically'}"
                  f" ; doubled (eps_IJ): max|Q2 - Q2^T| = {anti2:8.1f}")
    return out


print("=" * 118)
print("Q-a.1  pattern in dimension and signature (protocol P4, P6)")
print("=" * 118)
SIGS = [(1, 1), (2, 0), (1, 3), (2, 2), (4, 0), (5, 1), (3, 3), (6, 0), (4, 4), (8, 0), (9, 1), (1, 9), (5, 5), (6, 4),
        (10, 0), (6, 6), (11, 1), (7, 7), (11, 3), (3, 11), (13, 1), (1, 13), (14, 0), (8, 8), (9, 9), (17, 1)]
table = {}
for p, q in SIGS:
    table[(p, q)] = analyse(p, q)

print("=" * 118)
print("Q-a.2  direct real Majorana-Weyl check for (7,7) (protocol P6, second way)")
print("=" * 118)
a77 = table[(7, 7)]
allreal = all(np.array_equal(g.imag, 0 * g.imag) for g in a77["Gam"])
gsreal = np.array_equal(a77["Gs"].imag, 0 * a77["Gs"].imag)
ent = sorted(set(np.unique(np.real(np.array(a77["Gam"]))).tolist()))
print(f"  all fourteen Gamma_A real: {allreal} ; entries {ent} ; Gamma_* real: {gsreal} ; "
      f"dim S+ = {len(a77['ip'])}, dim S- = {len(a77['im'])}")
inv = True
for i in range(14):
    for j in range(i + 1, 14):
        G2 = a77["Gam"][i] @ a77["Gam"][j]
        if Z(G2[np.ix_(a77["im"], a77["ip"])]) != 0 or Z(G2.imag) != 0:
            inv = False
print(f"  every Gamma_A Gamma_B is real and maps S+ to S+: {inv}  => a real Majorana-Weyl 64 exists (B = 1)")
assert allreal and gsreal and inv and len(a77["ip"]) == 64

print("=" * 118)
print("Q-a.3  direct check of the Grassmann/adjoint logic with generic (non-commuting) Hermitian X^A (protocol P5)")
print(f"       seed {SEED}")
print("=" * 118)
rng = np.random.default_rng(SEED)
gr = {}
for (p, q), Ns in (((9, 1), (2, 3)), ((1, 9), (2,)), ((5, 5), (2,)), ((10, 0), (2,)), ((5, 1), (2, 3)), ((1, 1), (2, 3)),
                   ((7, 7), (2, 3)), ((11, 3), (2,)), ((9, 9), (2,))):
    for N in Ns:
        gr[(p, q, N)] = grassmann_check(p, q, N, rng)

print("=" * 118)
print("Q-a.4  controls (protocol P7)")
print("=" * 118)


def exists_rule(key):
    return [(pr and sy == "SYM") for _, _, _, pr, sy in table[key]["rows"]]


def exists_direct(key):
    return [anti > 0 for _, _, anti, _, _ in gr[key]]


c1 = table[(9, 1)]["mw"] and all(exists_rule((9, 1))) and all(exists_direct((9, 1, 2))) and all(exists_direct((9, 1, 3)))
print(f"  CTRL-1 (9,1): Majorana-Weyl 16 exists {table[(9, 1)]['mw']}; rule P4 says S_F exists (all C, both halves) "
      f"{all(exists_rule((9, 1)))}; direct check N=2 {all(exists_direct((9, 1, 2)))}, N=3 {all(exists_direct((9, 1, 3)))}"
      f"  => {'PASS' if c1 else 'FAIL'}")
c2 = all(all(exists_rule(k)) for k in ((1, 9), (5, 5))) and all(all(exists_direct(k + (2,))) for k in ((1, 9), (5, 5)))
print(f"  CTRL-2 (1,9), (5,5): same answer as (9,1): {'PASS' if c2 else 'FAIL'}")
c3 = all(sy == "ANTISYM" for *_, sy in table[(5, 1)]["rows"]) and not any(exists_direct((5, 1, 2)))
print(f"  CTRL-3 (5,1): C Gamma_A antisymmetric on the half, single-spinor term vanishes: {'PASS' if c3 else 'FAIL'}")
agree = True
for (p, q, N), rows in gr.items():
    if exists_rule((p, q)) != [anti > 0 for _, _, anti, _, _ in rows]:
        agree = False
print(f"  rule P4 and direct check P5 agree in every case run: {agree}")
if not (c1 and c2 and c3 and agree):
    print("  A CONTROL FAILED - STOP")
    sys.exit(1)

print("=" * 118)
print("Q-a.5  summary table")
print("=" * 118)
print("  (p,q)    n  n mod 8  Majorana  Maj-Weyl  chirality-preserving  C Gamma_A on a half  single-spinor S_F")
for (p, q) in SIGS:
    t = table[(p, q)]
    pres = sorted(set(str(r[3]) for r in t["rows"]))
    sym = sorted(set(r[4] for r in t["rows"]))
    ex = sorted(set("exists" if (r[3] and r[4] == "SYM") else "vanishes" for r in t["rows"]))
    print(f"  ({p:2d},{q:2d})  {p + q:2d}  {(p + q) % 8:5d}    {'yes' if t['maj'] else 'no':8s}  {'yes' if t['mw'] else 'no':8s}  "
          f"{'/'.join(pres):20s}  {'/'.join(sym):19s}  {'/'.join(ex)}")
print("  (each entry is the set of values over both C_+ and C_- and both halves; one value = no dependence on the choice)")
t = table[(7, 7)]
print(f"  (7,7): Majorana-Weyl 64 exists {t['mw']}; cases (C, half, chirality-preserving, symmetry): "
      + "; ".join(f"C_{'+' if r[0] > 0 else '-'} {r[2]} {r[3]} {r[4]}" for r in t["rows"]))
k14a = t["mw"] and not any(exists_rule((7, 7))) and not any(exists_direct((7, 7, 2))) and not any(exists_direct((7, 7, 3)))
print(f"  K-14a (S_F vanishes identically for one Majorana-Weyl 64): {'APPLIES' if k14a else 'does not apply'}")
