"""Test 1: Bizi-Brouder-Besnard (arXiv:1611.07062) space/time dimensions (m,n) mod 8 of the
(6,4) fibre's finite geometry and of the total Cl(1,3) (x)^ Cl(6,4) = Cl(7,7) space.

Paper's relations (their eqs 2-5):  J^2 = eps,  J chi = eps'' chi J,  J eta = eps kappa eta J,
eta chi = eps'' kappa'' chi eta;  Table 1: (kappa or eps, kappa'' or eps'') = (1,1)->0, (-1,-1)->2,
(-1,1)->4, (1,-1)->6 for m (resp. n).  Fundamental symmetries (their sec. 2):
eta_+ = i^{q(q-1)/2} chi^q M_as (M_as = product of anti-self-adjoint gammas),
eta_- = i^{p(p+1)/2} chi^p M_s  (M_s  = product of self-adjoint gammas);
chi = i^{(p-q)/2} gamma_1 ... gamma_{2l}.  J_+ gamma = +gamma J_+, J_- gamma = -gamma J_-.
Tensor product (their eqs 7-9): chi = chi1 (x)^ chi2, J = J1 chi1^{|J2|} (x)^ J2 chi2^{|J1|},
eta = i^{|eta1||eta2|} eta1 chi1^{|eta2|} (x)^ eta2 chi2^{|eta1|}, with T1 (x)^ T2 = T1 chi1^{|T2|} (x) T2.
Convention kept: v^2 = +G(v,v); six Hermitian Gamma_0..5, four anti-Hermitian Gamma_6..9 (fst_check2).
"""
import json, itertools
import numpy as np
import fst_check2 as F
from fst_check import hermitian_gammas, close

np.set_printoptions(precision=4, suppress=True, linewidth=140)
Gam, chi_p, chi_m, gamF, C = F.Gam, F.chi_p, F.chi_m, F.chi, F.C
I32 = np.eye(32)
TABLE1 = {(1, 1): 0, (-1, -1): 2, (-1, 1): 4, (1, -1): 6}   # (kappa,kappa'') -> m ; (eps,eps'') -> n
out = {}

# ---------------- antilinear operators: J psi = Cmat conj(psi) ----------------
def sign_of(A, B, name):
    """+1 if A == B, -1 if A == -B, else raise."""
    if close(A, B): return +1
    if close(A, -B): return -1
    raise ValueError(f"{name}: neither equal nor opposite (max diff {np.max(np.abs(A-B)):.2e} / {np.max(np.abs(A+B)):.2e})")
def signs(Cmat, eta, chi):
    """(eps, eps'', kappa, kappa'') from the paper's relations for J = Cmat o conj."""
    n = Cmat.shape[0]
    eps = sign_of(Cmat @ np.conj(Cmat), np.eye(n), "J^2")                      # J^2 = eps
    epp = sign_of(Cmat @ np.conj(chi), chi @ Cmat, "J chi")                     # J chi = eps'' chi J
    s_eta = sign_of(Cmat @ np.conj(eta), eta @ Cmat, "J eta")                   # J eta = eps kappa eta J
    kappa = eps * s_eta
    s_chi = sign_of(eta @ chi, chi @ eta, "eta chi")                            # eta chi = eps'' kappa'' chi eta
    kpp = epp * s_chi
    return eps, epp, kappa, kpp
def mn(sg):
    eps, epp, kappa, kpp = sg
    return TABLE1[(kappa, kpp)], TABLE1[(eps, epp)]
def is_fund_sym(eta):
    return close(eta, eta.conj().T) and close(eta @ eta, np.eye(eta.shape[0]))
def krein_sign(eta, G):
    """s such that eta gamma^dag eta = s gamma for all gammas (None if not uniform)."""
    ss = set()
    for g in G:
        ss.add(sign_of(eta @ g.conj().T @ eta, g, "krein"))
    return ss.pop() if len(ss) == 1 else None
def prod(ms, n):
    P = np.eye(n, dtype=complex)
    for m in ms: P = P @ m
    return P
def paper_chi(G, p, q):
    return (1j) ** ((p - q) // 2) * prod(G, G[0].shape[0])
def paper_etas(G, p, q, chi):
    n = G[0].shape[0]
    Ms = prod([g for g in G if close(g, g.conj().T)], n)
    Mas = prod([g for g in G if close(g, -g.conj().T)], n)
    eta_p = (1j) ** (q * (q - 1) // 2) * np.linalg.matrix_power(chi, q) @ Mas
    eta_m = (1j) ** (p * (p + 1) // 2) * np.linalg.matrix_power(chi, p) @ Ms
    return eta_p, eta_m
def find_J(G):
    """J_+ (commutes with all gammas) and J_- (anticommutes) as real matrices C (J = C o conj),
    searched among (phase) * (product of imaginary gammas) * chi^{0,1}."""
    n = G[0].shape[0]
    imag = [g for g in G if close(np.conj(g), -g)]
    real = [g for g in G if close(np.conj(g), g)]
    assert len(imag) + len(real) == len(G), "gammas must be real or imaginary"
    N = prod(imag, n)
    chi = paper_chi(G, sum(close(g, g.conj().T) for g in G), sum(close(g, -g.conj().T) for g in G))
    found = {}
    for base in (N, chi @ N, prod(real, n), chi @ prod(real, n)):
        for ph in (1, 1j):
            Cc = ph * base
            if not close(np.conj(Cc), Cc):           # J must commute with complex conjugation: C real
                continue
            for eta_sign in (+1, -1):
                if all(close(Cc @ np.conj(g) @ np.linalg.inv(Cc), eta_sign * g) for g in G):
                    found.setdefault(eta_sign, Cc)
    return found

# ================= PART A: the finite space Cl(6,4) =================
print("=== PART A: finite space Cl(6,4), p=6 Hermitian, q=4 anti-Hermitian ===")
p, q = 6, 4
chi64 = paper_chi(Gam, p, q)
s_chi = sign_of(chi64, gamF, "paper chi vs gamma_F")
print(f"paper chi = i^{(p-q)//2} Gamma_0...Gamma_9 = ({s_chi:+d}) gamma_F   [gamma_F = chi_+ chi_- of fst_check2]")
Cp = C                                   # J_+ : commutes with all Gamma (fst_check2, KO-6)
Cm = gamF @ C                            # J_- := gamma_F J_+ : anticommutes with all Gamma
assert all(close(Cp @ np.conj(g) @ np.linalg.inv(Cp), g) for g in Gam)
assert all(close(Cm @ np.conj(g) @ np.linalg.inv(Cm), -g) for g in Gam)
Jf = find_J(Gam)
print("independent search: J_+ found", +1 in Jf, "; J_- found", -1 in Jf,
      "; J_+ agrees with fst_check2's C up to sign:", close(Jf[+1], Cp) or close(Jf[+1], -Cp),
      "; J_- agrees with gamma_F C up to sign:", close(Jf[-1], Cm) or close(Jf[-1], -Cm))
eta_p64, eta_m64 = paper_etas(Gam, p, q, chi64)
print("paper eta_+ (West-coast, all Gamma Krein-self-adjoint):  fund.sym.", is_fund_sym(eta_p64),
      "; Krein sign of Gammas:", krein_sign(eta_p64, Gam), "; eta_+ = (%+d) chi_-" % sign_of(eta_p64, chi_m, "eta+ vs chi_-"))
print("paper eta_- (East-coast, all Gamma Krein-anti-self-adjoint): fund.sym.", is_fund_sym(eta_m64),
      "; Krein sign of Gammas:", krein_sign(eta_m64, Gam), "; eta_- = (%+d) chi_+" % sign_of(eta_m64, chi_p, "eta- vs chi_+"))
print("(so the handoff's labels 'West-coast beta = chi_+' / 'East-coast beta = chi_-' are the reverse of the paper's eta_+/eta_-)")
print("Krein sign of the Gammas for beta = chi_+:", krein_sign(chi_p, Gam), "; for beta = chi_-:", krein_sign(chi_m, Gam))
print()
print("Four combinations (J, beta), chi = gamma_F, signs from the paper's eqs (2)-(5), (m,n) from Table 1:")
print(" J    beta      eps  eps''  kappa kappa''   (m,n)   [bare commutation signs: J.beta, beta.chi]")
finite = {}
for Jn, Cc in (("J+", Cp), ("J-", Cm)):
    for bn, eta in (("chi_+", chi_p), ("chi_-", chi_m)):
        sg = signs(Cc, eta, gamF)
        m_, n_ = mn(sg)
        bare_Jb = sign_of(Cc @ np.conj(eta), eta @ Cc, "")
        bare_bc = sign_of(eta @ gamF, gamF @ eta, "")
        finite[(Jn, bn)] = (sg, (m_, n_))
        print(f" {Jn:3s}  {bn:6s}   {sg[0]:+d}    {sg[1]:+d}     {sg[2]:+d}    {sg[3]:+d}      ({m_},{n_})    [{bare_Jb:+d}, {bare_bc:+d}]")
print("Table 2 check: West-coast (J_-, eta_+ ~ chi_-) should give (p+q, p-q) mod 8 = (%d,%d); East-coast (J_+, eta_- ~ chi_+) should give (p+q, q-p) mod 8 = (%d,%d)"
      % ((p+q) % 8, (p-q) % 8, (p+q) % 8, (q-p) % 8))
out["finite"] = {f"{k[0]},{k[1]}": {"signs": list(map(int, v[0])), "mn": list(v[1])} for k, v in finite.items()}

# ================= PART B: spacetime factor Cl(1,3), West coast =================
print("\n=== PART B: spacetime factor Cl(1,3): gamma_0 Hermitian, gamma_1,2,3 anti-Hermitian ===")
g4h = hermitian_gammas(4)
gst = [g4h[0]] + [1j * g for g in g4h[1:]]
for a in range(4):
    for b in range(4):
        ac = gst[a] @ gst[b] + gst[b] @ gst[a]
        want = 2 * (1 if a == 0 else -1) * np.eye(4) if a == b else 0 * ac
        assert close(ac, want)
chi_st = paper_chi(gst, 1, 3)
assert is_fund_sym(chi_st) and all(close(chi_st @ g, -g @ chi_st) for g in gst)
Jst = find_J(gst)
eta_p_st, eta_m_st = paper_etas(gst, 1, 3, chi_st)
print("eta_+ = (%+d) gamma_0 ; eta_- ~ gamma_1 gamma_2 gamma_3 chi: fund.sym." % sign_of(eta_p_st, gst[0], "eta+ st"), is_fund_sym(eta_m_st),
      "; Krein signs:", krein_sign(eta_p_st, gst), krein_sign(eta_m_st, gst))
st = {}
for Jn, Cc in (("J+", Jst[+1]), ("J-", Jst[-1])):
    for en, eta in (("eta+", eta_p_st), ("eta-", eta_m_st)):
        sg = signs(Cc, eta, chi_st); st[(Jn, en)] = (sg, mn(sg))
        print(f"  ({Jn}, {en}): signs {sg} -> (m,n) = {mn(sg)}")
print("  paper: West-coast (J-, eta+) of the Lorentzian 4-manifold has (m,n) = (4,6)")
out["spacetime"] = {f"{k[0]},{k[1]}": {"signs": list(map(int, v[0])), "mn": list(v[1])} for k, v in st.items()}
C1, eta1, chi1 = Jst[-1], eta_p_st, chi_st                 # West-coast pair for the base

# ================= PART C: the total Cl(7,7) directly =================
print("\n=== PART C: total space Cl(1,3) (x)^ Cl(6,4) = Cl(7,7) on C^128, spacetime factor first ===")
I4 = np.eye(4)
GT = [np.kron(g, I32) for g in gst] + [np.kron(chi_st, g) for g in Gam]
etaT = [1, -1, -1, -1] + [1] * 6 + [-1] * 4
for a in range(14):
    for b in range(14):
        ac = GT[a] @ GT[b] + GT[b] @ GT[a]
        assert close(ac, (2 * etaT[a] * np.eye(128)) if a == b else 0 * ac)
pT, qT = 7, 7
chiT = paper_chi(GT, pT, qT)
assert is_fund_sym(chiT) and all(close(chiT @ g, -g @ chiT) for g in GT)
print("Cl(7,7) relations verified; chi_tot = (%+d) chi_st (x) gamma_F" % sign_of(chiT, np.kron(chi_st, gamF), "chi_tot"))
JT = find_J(GT)
print("real structures of Cl(7,7): J_+ found", +1 in JT, "; J_- found", -1 in JT)
eta_pT, eta_mT = paper_etas(GT, pT, qT, chiT)
print("eta_+(7,7): fund.sym.", is_fund_sym(eta_pT), "; Krein sign", krein_sign(eta_pT, GT),
      "; equals (%+d) gamma_0 (x) chi_+" % sign_of(eta_pT, np.kron(gst[0], chi_p), "eta+T"))
print("eta_-(7,7): fund.sym.", is_fund_sym(eta_mT), "; Krein sign", krein_sign(eta_mT, GT),
      "; equals (phase) gamma_1 gamma_2 gamma_3 (x) chi_-:",
      any(close(eta_mT, ph * np.kron(gst[1] @ gst[2] @ gst[3], chi_m)) for ph in (1, -1, 1j, -1j)))
tot = {}
for Jn, Cc in (("J+", JT[+1]), ("J-", JT[-1])):
    for en, eta in (("eta+", eta_pT), ("eta-", eta_mT)):
        sg = signs(Cc, eta, chiT); tot[(Jn, en)] = (sg, mn(sg))
        conv = {("J-", "eta+"): "West", ("J+", "eta-"): "East", ("J-", "eta-"): "North", ("J+", "eta+"): "South"}[(Jn, en)]
        print(f"  ({Jn}, {en}) [{conv}-coast]: signs {sg} -> (m,n) = {mn(sg)}")
print("  Table 2: West/East (p+q, ±(p-q)) = (%d,%d); North/South (-p-q, ±(p-q)) = (%d,%d)" % ((pT+qT) % 8, 0, (-pT-qT) % 8, 0))
out["total_direct"] = {f"{k[0]},{k[1]}": {"signs": list(map(int, v[0])), "mn": list(v[1])} for k, v in tot.items()}

# ================= PART D: compose by the paper's product rule =================
print("\n=== PART D: paper's product rule, base = West-coast (J-, eta+ = gamma_0) of Cl(1,3) x each finite (J2, beta) ===")
def parity(X, chi):           # 0 if even (commutes with chi), 1 if odd
    return 0 if close(chi @ X, X @ chi) else 1
def parity_anti(Cc, chi):     # parity of the antilinear J = Cc o conj
    return 0 if close(Cc @ np.conj(chi), chi @ Cc) else 1
def graded(T1, T2, chi1):     # linear operators: T1 (x)^ T2 = T1 chi1^{|T2|} (x) T2  (|T2| supplied by caller via chi2)
    raise NotImplementedError
m1, n1 = st[("J-", "eta+")][1]
print(f"base (m1,n1) = ({m1},{n1}); |J1| = {parity_anti(C1, chi1)}, |eta1| = {parity(eta1, chi1)}")
comp = {}
for (Jn, bn), (sg2, (m2, n2)) in finite.items():
    C2, eta2 = (Cp if Jn == "J+" else Cm), (chi_p if bn == "chi_+" else chi_m)
    chi2 = gamF
    aJ1, aJ2 = parity_anti(C1, chi1), parity_anti(C2, chi2)
    ae1, ae2 = parity(eta1, chi1), parity(eta2, chi2)
    # chi = chi1 (x)^ chi2 = chi1 (x) chi2 (chi2 even)
    chiC = np.kron(chi1, chi2)
    # J = J1 chi1^{|J2|} (x)^ J2 chi2^{|J1|};  A := J1 chi1^{aJ2} = C1 conj(chi1)^{aJ2} o conj ; B := J2 chi2^{aJ1}
    A = C1 @ np.linalg.matrix_power(np.conj(chi1), aJ2)
    B = C2 @ np.linalg.matrix_power(np.conj(chi2), aJ1)
    pB = parity_anti(B, chi2)
    # graded product of antilinear A, B: (A (x)^ B) = A chi1^{|B|} (x) B  -> matrix (A conj(chi1)^{|B|}) (x) B, then conj
    CJ = np.kron(A @ np.linalg.matrix_power(np.conj(chi1), pB), B)
    # eta = i^{ae1 ae2} eta1 chi1^{ae2} (x)^ eta2 chi2^{ae1}
    E1 = eta1 @ np.linalg.matrix_power(chi1, ae2); E2 = eta2 @ np.linalg.matrix_power(chi2, ae1)
    pE2 = parity(E2, chi2)
    etaC = (1j) ** (ae1 * ae2) * np.kron(E1 @ np.linalg.matrix_power(chi1, pE2), E2)
    okJ = all(any(close(CJ @ np.conj(g) @ np.linalg.inv(CJ), s * g) for s in (1, -1)) for g in GT)
    Jtype = "J-" if all(close(CJ @ np.conj(g) @ np.linalg.inv(CJ), -g) for g in GT) else ("J+" if all(close(CJ @ np.conj(g) @ np.linalg.inv(CJ), g) for g in GT) else "neither")
    ks = krein_sign(etaC, GT) if is_fund_sym(etaC) else None
    etype = {+1: "eta+", -1: "eta-", None: "neither"}[ks]
    sgC = signs(CJ, etaC, chiC); mnC = mn(sgC)
    arith = ((m1 + m2) % 8, (n1 + n2) % 8)
    direct = tot.get((Jtype, etype), (None, None))[1]
    comp[(Jn, bn)] = dict(finite_mn=(m2, n2), composed_mn=mnC, arithmetic=arith, Jtype=Jtype, etatype=etype, direct_mn=direct)
    print(f"  finite ({Jn}, {bn}) (m2,n2)=({m2},{n2}):  composed J is Cl(7,7) {Jtype}, composed eta is {etype} "
          f"(Krein sign {ks}); composed signs {sgC} -> (m,n) = {mnC}; arithmetic sum = {arith}; direct total for that (J,eta) = {direct}")
out["composed"] = {f"{k[0]},{k[1]}": {kk: (list(vv) if isinstance(vv, tuple) else vv) for kk, vv in v.items()} for k, v in comp.items()}

# ================= PART E: verdict against the frozen criterion =================
print("\n=== PART E ===")
target = tot[("J-", "eta+")][1]
print("direct total in the West-coast pairing (J-, eta+):", target, "; in the East-coast pairing (J+, eta-):", tot[("J+", "eta-")][1])
hits = [k for k, v in comp.items() if v["composed_mn"] == target and v["etatype"] == "eta+" and v["Jtype"] == "J-"]
print("finite combinations whose composition reproduces the West-coast total operator-by-operator and in (m,n):", hits)
adm = {(2, 2): "eps=-1 admissible (paper: (2,2) if eps_2 = -1)", (6, 6): "eps=+1 admissible (paper: (6,6) if eps_2 = +1)"}
for k in hits:
    print("   ", k, "finite (m,n) =", comp[k]["finite_mn"], "->", adm.get(comp[k]["finite_mn"], "NOT one of the paper's admissible Lorentzian finite types"))
json.dump(out, open("../results/test1_signs.json", "w"), indent=1, default=str)
print("saved ../results/test1_signs.json")
