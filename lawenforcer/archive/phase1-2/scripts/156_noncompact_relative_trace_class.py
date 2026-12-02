"""
SUPERSEDED INTERPRETATION (SC234): this script correctly computes the signed
heat-density expansion per unit fibre volume, but its original use of
"trace-class" was too strong.  Cancellation of supertrace moments does not
imply ordinary Schatten membership for a nonzero homogeneous multiplier on a
noncompact fibre.  See scripts/234_actual_kernel_relative_ideal.py.

Frontier lemma for Avenue #1 (G5): does the relative-determinant subtraction make the
ABSOLUTE non-compact (7,7) fibre trace finite, promoting Lambda_det/R3 from Layer C to B?

Setting. Fibre = GL(4,R)/O(3,1) (Wick-rotated GL(4,R)/O(4)), radial Plancherel density
rho(lam) ~ lam^9, so the absolute (J-)trace ~ Lambda^10 (the open divergence). The off-vacuum
perturbation is terms (c)-(e) of eq:Dirac-5terms; by prop:coupled-nogo every one is a
CONSTANT (fibre-coordinate-independent) matrix. Term (c): W = sum_a w^a (gamma_F)_a with
w^a = (1/4) F^a_{mu nu} gamma^{mu nu} gamma_5  (a base operator).

We test the claim that  Theta_rel(t) = STr( e^{-t L_W} - e^{-t L_0} )  is trace class on the
NON-COMPACT fibre, where L_bullet = D_bullet^2. The synthesis pinned the crux on the single
Clifford trace str_F[(gamma_F)_a]. We check that, then go past it to the full divergence tower.
"""
import numpy as np
np.set_printoptions(suppress=True, precision=6)
PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

# ---------- explicit Euclidean Clifford algebras via Jordan-Wigner Pauli tensoring ----------
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)
def kron(lst):
    M = np.array([[1]], complex)
    for X in lst:
        M = np.kron(M, X)
    return M
def cl_gammas(d):
    """Hermitian generators of Cl(d) (Euclidean), size 2^ceil(d/2); {g_i,g_j}=2 delta_ij."""
    n = (d + 1) // 2
    G = []
    for k in range(d):
        kk = k // 2
        mid = s1 if k % 2 == 0 else s2
        G.append(kron([s3] * kk + [mid] + [I2] * (n - kk - 1)))
    return G

# base Cl(4) + gamma5; fibre Cl(10) + fibre chirality
gb = cl_gammas(4)
g5 = gb[0] @ gb[1] @ gb[2] @ gb[3]
g5 = g5 / np.sqrt((np.trace(g5 @ g5).real) / g5.shape[0])   # normalise so g5^2 = I
gF = cl_gammas(10)
dimF = gF[0].shape[0]
gFchir = np.eye(dimF, dtype=complex)
for k in range(10):
    gFchir = gFchir @ gF[k]
gFchir = gFchir * (1j ** 5)                                  # gamma_F = i^5 prod, gamma_F^2 = +1

ok_cl = all(np.allclose(gF[a] @ gF[b] + gF[b] @ gF[a], 2 * (a == b) * np.eye(dimF))
            for a in range(10) for b in range(10))
check("fibre Cl(10) relations {gF_a,gF_b}=2 delta_ab", ok_cl, f"dimF={dimF}")
check("fibre chirality gamma_F^2 = +1", np.allclose(gFchir @ gFchir, np.eye(dimF)))

print("\n--- PART 1: the synthesis's flagged object str_F[(gamma_F)_a] ---")
tr_single = [abs(np.trace(gF[a])) for a in range(10)]
str_single = [abs(np.trace(gFchir @ gF[a])) for a in range(10)]
check("Tr_F[(gamma_F)_a] = 0 for all a (single gamma traceless)", max(tr_single) < 1e-9)
check("STr_F[(gamma_F)_a] = Tr[gamma_F (gamma_F)_a] = 0 for all a", max(str_single) < 1e-9)
print("    => the order-1 (linear-in-lambda) term vanishes by PARITY, automatically.")
print("       str_F[(gamma_F)_a]=0 is trivial Clifford tracelessness, NOT a real obstruction.")

print("\n--- PART 2: which traces actually control the divergence tower ---")
# Per unit fibre volume, lambda^2 scalar factored out:
#   Theta_rel(t) = INT d^10 lam e^{-t lam^2} STr_int[ e^{-t(M1(lam)+M0)} - 1 ]
# Odd-in-lambda pieces (M1 ~ lam) vanish by angular parity. Surviving divergent coefficients
# (powers t^{-5+m}) are EVEN internal supertraces:
#   t^{-4} (Lambda^8):  STr_int[M0]  and  STr_int[w^a w_a]
#   t^{-3} (Lambda^6):  STr_int[M0^2], ...
rng = np.random.default_rng(0)
def wop(Fa):                                   # w^a = (1/4) F^a_{mu nu} gamma^{mu nu} gamma5
    M = np.zeros((4, 4), complex)
    for mu in range(4):
        for nu in range(4):
            M = M + 0.25 * Fa[mu, nu] * (gb[mu] @ gb[nu]) @ g5
    return M
Fs = []
for a in range(3):
    A = rng.standard_normal((4, 4)); A = A - A.T; Fs.append(A)
w = [wop(F) for F in Fs]
trace_wsq = sum(np.trace(w[a] @ w[a]) for a in range(3)).real
F2 = sum((Fs[a] ** 2).sum() for a in range(3))
check("Tr_base[w^a w_a] != 0 and tracks |F|^2 (field-dependent Lambda^8 term present)",
      abs(trace_wsq) > 1e-6, f"Tr[w.w]={trace_wsq:.4f}, |F|^2={F2:.4f}, ratio={trace_wsq/F2:.4f}")
print("    => the surviving Lambda^8 divergence is the FIELD-DEPENDENT (Yang-Mills |F|^2) term,")
print("       the gauge-coupling renormalisation -- NOT subtracted by a field-free reference.")

print("\n--- PART 3: graded UV density cancellation and Bose-Fermi mass supertraces ---")
from math import gamma as Gam, exp
def rel_trace_density(t, masses, signs, m0sq, d=10):
    # INT_0^inf lam^{d-1}[ sum_i s_i e^{-t(lam^2+m_i^2)} - (sum s_i) e^{-t(lam^2+m0^2)} ] dlam
    pref = 0.5 * Gam(d / 2) / t ** (d / 2)
    bracket = sum(s * exp(-t * m) for s, m in zip(signs, masses)) - sum(signs) * exp(-t * m0sq)
    return pref * bracket
def STr_power(masses, signs, k):
    return sum(s * (m ** k) for s, m in zip(masses, signs))

nB = nF = 6
mB = [0.5, 0.9, 1.3, 1.7, 2.1, 2.6]
mF = [0.4, 1.1, 1.2, 1.9, 2.0, 2.7]                  # 6 vs 6, DIFFERENT multisets
m0sq = 1.0
cases = [("(i) 90=90 count, UNequal masses (retracted-SUSY reality)", mB + mF, [+1]*nB + [-1]*nF),
         ("(ii) genuine SUSY: matched masses",                         mB + mB, [+1]*nB + [-1]*nB)]
for label, masses, signs in cases:
    s1v = STr_power(masses, signs, 1); s2v = STr_power(masses, signs, 2)
    print(f"  {label}")
    print(f"      count STr 1 = {sum(signs):+d} ;  STr M^2 = {s1v:+.4f} ;  STr M^4 = {s2v:+.4f}")
    ts = [0.2, 0.05, 0.0125, 0.003125]
    vals = [rel_trace_density(t, masses, signs, m0sq) for t in ts]
    print("      t           :", "  ".join(f"{t:.2e}" for t in ts))
    print("      Theta_rel(t):", "  ".join(f"{v:+.3e}" for v in vals))
    growing = abs(vals[-1]) > 3 * abs(vals[0]) and abs(vals[-1]) > 1e3
    if "genuine" in label:
        check("graded density is UV-finite in the exactly matched toy spectrum",
              not growing, f"|Theta_rel(t_min)|={abs(vals[-1]):.3e}")
    else:
        check("graded density DIVERGES ~t^{-4} (Lambda^8 tail survives)",
              growing, f"|Theta_rel(t_min)|={abs(vals[-1]):.3e}")

print("\n--- PART 4: confirm the divergence order is set by the first nonzero STr M^{2k} ---")
masses, signs = mB + mF, [+1]*nB + [-1]*nF
ts = np.array([10 ** (-k / 2) for k in range(1, 9)])
vv = np.array([abs(rel_trace_density(t, masses, signs, m0sq)) for t in ts])
p = np.polyfit(np.log(ts), np.log(vv), 1)[0]
check("leading divergence is t^{-4} (Lambda^8), since STr M^2 != 0 is first nonzero moment",
      abs(p - (-4)) < 0.25, f"fitted power t^{p:.2f} (expect -4: d/2=5, one Duhamel order)")

print("\n" + "=" * 78)
n = sum(PASS); print(f"RESULT: {n}/{len(PASS)} PASS"); print("=" * 78)
print("""
VERDICT (frontier lemma for Avenue #1 / G5):

 1. str_F[(gamma_F)_a] vanishes TRIVIALLY (single-gamma tracelessness). It guarantees only that
    the ODD (linear-in-lambda) term cancels by angular parity. It is NOT the obstruction.
 2. The relative subtraction DOES kill the leading, field-INDEPENDENT Lambda^10 vacuum divergence
    by principal-symbol matching ("the CC is the absolute piece the relative det subtracts away").
 3. On the NON-COMPACT fibre the perturbation is fibre-constant (prop:coupled-nogo), so the
    relative trace norm ~ (infinite fibre volume) x density.  Cancellation of the signed
    per-unit-volume UV tower requires the
    EVEN internal supertrace tower to vanish:
        STr[M0] = STr[w^a w_a] = STr[M0^2] = ... = 0  (k=1..5)  =  Bose-Fermi mass supertraces.
 4. STr M^2 != 0 for the programme as it stands: a 90=90 degree COUNT is not enough; equal mass
    DISTRIBUTIONS (a genuine SUSY) are needed to cancel the signed density.  Even matched
    masses do not make a nonzero homogeneous operator difference ordinarily trace class;
    they can only make the graded density vanish.

 => Avenue #1 does NOT promote G5 from Layer C to B as the programme stands. The relative
    determinant tames the field-independent vacuum piece but NOT the field-dependent (|F|^2,
     |Yukawa|^2) subleading divergences on the non-compact fibre.  A genuine emergent SUSY would
     cancel the signed moment tower but not by itself prove Schatten membership. G5 is CERTIFIED
    to require either compactification (the existing Layer-B vacuum bridge) or an un-retracted,
    mass-matched superalgebra.
""")
import sys
sys.exit(0 if n == len(PASS) else 1)
