"""
Script 206 -- WP-7.7B input 2: the Wick/GHP phase audit of every off-vacuum
channel (a), (c), (d), (e) of eq:Dirac-5terms.

Context
-------
Script 202 proved the off-vacuum relative form bound "under a consistent
Hermitian post-GHP continuation" and recorded explicitly that it "does not
assume this phase audit away"; the roadmap (sec. 7) and the WP-7.7B note
(sec. 7, input 2) list the per-channel Feynman/Wick phase audit as the next
remaining input.  This script performs it.  The audit DERIVES the phases from
two facts, rather than positing them:

  (I)  PHYSICAL CLASS TABLE at the split (7,7) stage: with respect to the
       spinor Krein pairing <psi, beta phi> (beta = product of the seven
       positive-square gammas, the pseudo-Riemannian psi-bar), every displayed
       channel component has a DEFINITE class, and the two structurally-forced
       classes come out right: channel (a) is beta-ODD (it pairs with the
       derivative inside D^gauge), channel (e) is beta-EVEN (it pairs with the
       fibre-measure defect, script 205).  Channels (c),(d) have recorded
       classes; their ACTION-level reality is a Majorana/charge-conjugation
       (C-matrix) statement -- the manuscript's Hermitian-Yukawa sector -- and
       is flagged as such, not asserted here.
  (II) CONTRACTION PAIRING: the two rotations (base Wick + GHP) act on exactly
       SEVEN directions -- the three base-spatial, the three fibre shift
       modes, and the fibre conformal mode: precisely the seven negative
       directions of (7,7) identified by lem:shift-mode-slaving (script 103).
       Each rotated direction carries one factor of i on the gamma slot
       (gamma_phys = i gamma_eucl) and one factor of i on the coefficient
       slot (real Lorentzian component = i * real Euclidean component).  In
       every channel each rotated index is CONTRACTED between a coefficient
       and a Clifford/derivative slot, so the i's pair to (-1)'s: the
       continued operator is +-(real Euclidean operator) with NO residual
       phase -- the phases are forced, never chosen.

  PART 1  Stage chain as explicit algebra maps: Cl(1,3) x Cl(6,4) realised
          inside the final Euclidean Cl(4) x Cl(10) with i's on the seven
          rotated directions; all anticommutators exact at every stage.
  PART 2  the physical Krein class table: beta is a Hermitian involution with
          beta gamma^M-dagger beta^{-1} = gamma^M for all 14 directions; every
          displayed component has a definite beta-class; (a) uniformly ODD and
          (e) uniformly EVEN as their structural roles force; (c),(d) recorded
          (their action-level reality = the C-pairing/Hermitian-Yukawa sector).
  PART 3  Phase fixing: for every channel and every component class
          (n_rotated base indices) x (n_rotated fibre indices), the rule-based
          continued operator equals +-1 times the real-data final-stage
          operator: max residual imaginary part ~ 1e-14.  The signs are
          recorded; no ambiguity remains.
  PART 4  Final-stage conjugation-class table: each channel-component's
          dagger-class (+1 Hermitian / -1 anti-Hermitian) at (14,0), and the
          non-normality bound || P_s - P_s^dag || <= 4 s ||W|| ||D_0|| + O(s^2)
          verified numerically: the audited channels sit inside the sectorial
          framework of scripts 202/204 with no phase caveat.
  PART 5  The audit is load-bearing: a single stray i FLIPS the component's
          physical Krein class and violates the forced-continuation identity
          (residual i ~ 1: the tampered coefficient cannot arise from any real
          Lorentzian configuration).  Note the naive spectral detector is
          wrong-headed: mis-phasing an anti-Hermitian component HERMITIANISES
          it -- a nicer spectrum with the wrong physics.
  PART 6  Sectorial compatibility: with audited phases the perturbed squared
          modes retain positive real part and an O(s)-thin imaginary strip.
          This is the input to scripts 204/207.  It is not by itself a
          mass-shell Feynman boundary estimate; script 214 supplies the
          conjugate-pair correction.

Fibre direction bookkeeping (from lem:shift-mode-slaving / script 103):
indices 0-5 = the six always-positive directions (spatial off-diagonal P and
traceless-diagonal), 6-8 = shift modes h_{0i} (rotate at base Wick),
9 = conformal mode (rotates at GHP).  Base: 0 = time (fixed), 1-3 = spatial
(rotate at base Wick, mostly-minus bookkeeping).  Total rotated = 7.
"""

import numpy as np

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

TOL = 1e-12
rng = np.random.default_rng(206)

# ===========================================================================
# Final-stage (all-Euclidean) gamma matrices: Cl(4) (x) Cl(10)
# ===========================================================================
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
i2 = np.eye(2, dtype=complex)

def kron_all(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out

def euclid_gammas(d):
    res = []
    for k in range(d // 2):
        res.append(kron_all(*([sz] * k), sx, *([i2] * (d // 2 - k - 1))))
        res.append(kron_all(*([sz] * k), sy, *([i2] * (d // 2 - k - 1))))
    return res

gxE = euclid_gammas(4)            # base, Hermitian, square +1
gfE = euclid_gammas(10)           # fibre, Hermitian, square +1
I4, I32, I128 = np.eye(4, dtype=complex), np.eye(32, dtype=complex), np.eye(128, dtype=complex)

# rotated directions (the seven (7,7) negatives):
BASE_ROT = [1, 2, 3]              # base spatial (mostly-minus bookkeeping)
FIB_ROT = [6, 7, 8, 9]            # shift (6-8, base Wick) + conformal (9, GHP)

# physical-stage gammas: i on every rotated direction
gxL = [gxE[m] if m not in BASE_ROT else 1j * gxE[m] for m in range(4)]
gfL = [gfE[a] if a not in FIB_ROT else 1j * gfE[a] for a in range(10)]
g5L = 1j * gxL[0] @ gxL[1] @ gxL[2] @ gxL[3]          # Lorentzian gamma_5
g5E = gxE[0] @ gxE[1] @ gxE[2] @ gxE[3]               # Euclidean chirality

def GX(m, stage):  # base gamma at stage 'L' (physical) or 'E' (final)
    return np.kron(gxL[m] if stage == 'L' else gxE[m], I32)
def GF(a, stage):  # fibre gamma (with the gamma_5 twist of eq:gamma-decomp)
    g5 = g5L if stage == 'L' else g5E
    return np.kron(g5, gfL[a] if stage == 'L' else gfE[a])

print("=" * 78)
print("PART 1 -- STAGE CHAIN AS EXPLICIT ALGEBRA MAPS (exact)")
print("=" * 78)

eta_base = [1, -1, -1, -1]
ok = all(np.allclose(gxL[m] @ gxL[n] + gxL[n] @ gxL[m],
                     2 * (eta_base[m] if m == n else 0) * I4, atol=TOL)
         for m in range(4) for n in range(4))
check("physical base gammas realise Cl(1,3) mostly-minus via i on the 3 spatial dirs", ok)

eta_fib = [1]*6 + [-1]*4
ok = all(np.allclose(gfL[a] @ gfL[b] + gfL[b] @ gfL[a],
                     2 * (eta_fib[a] if a == b else 0) * I32, atol=TOL)
         for a in range(10) for b in range(10))
check("physical fibre gammas realise Cl(6,4) via i on shift(3)+conformal(1) dirs", ok)

# intermediate (13,1) stage: base Euclidean + fibre shift rotated, conformal not:
gfM = [gfE[a] if a != 9 else 1j * gfE[a] for a in range(10)]
eta_mid = [1]*9 + [-1]
ok = all(np.allclose(gfM[a] @ gfM[b] + gfM[b] @ gfM[a],
                     2 * (eta_mid[a] if a == b else 0) * I32, atol=TOL)
         for a in range(10) for b in range(10))
check("intermediate stage realises the (9,1) fibre (only the conformal dir pending GHP)", ok)

full_ok = all(np.allclose(GX(m, 'L') @ GF(a, 'L') + GF(a, 'L') @ GX(m, 'L'),
                          np.zeros((128, 128)), atol=TOL)
              for m in range(4) for a in range(10))
check("graded tensor structure: base and (twisted) fibre gammas anticommute (both stages)",
      full_ok and all(np.allclose(GX(m, 'E') @ GF(a, 'E') + GF(a, 'E') @ GX(m, 'E'),
                                  0 * I128, atol=TOL) for m in range(4) for a in range(10)))

print()
print("=" * 78)
print("PART 2 -- PHYSICAL (7,7) KREIN SYMMETRY OF EVERY DISPLAYED TERM")
print("=" * 78)

# beta = i * product of the SEVEN positive-square physical gammas
# (base time gamma^0 and the six positive fibre directions, in the twisted
# embedding), the pseudo-Riemannian fundamental symmetry.
beta = GX(0, 'L')
for a in range(6):
    beta = beta @ GF(a, 'L')
if not np.allclose(beta @ beta, I128, atol=TOL):
    beta = 1j * beta
check("beta is a Hermitian involution",
      np.allclose(beta, beta.conj().T, atol=TOL)
      and np.allclose(beta @ beta, I128, atol=TOL))

ok = all(np.allclose(beta @ GX(m, 'L').conj().T @ beta, GX(m, 'L'), atol=TOL)
         for m in range(4)) \
     and all(np.allclose(beta @ GF(a, 'L').conj().T @ beta, GF(a, 'L'), atol=TOL)
             for a in range(10))
check("beta gamma^M-dagger beta = gamma^M for ALL 14 physical directions", ok,
      "the Krein adjoint restores every gamma: the kinetic terms are beta-symmetric")

def beta_sym_defect(W):
    return np.linalg.norm(beta @ W.conj().T @ beta - W, 2)

def bivec(glist, m, n):
    return 0.25 * (glist[m] @ glist[n] - glist[n] @ glist[m])

# Displayed channel terms at the PHYSICAL stage with real Lorentzian data.
# (a) connection: gamma^mu (x) a_mu^{ab} Sigma^F_ab   [Sigma from twisted fibre gammas]
# (c) Shiab: (1/4) F_mu-nu gamma^{mu nu} gamma_5 (x) (gamma_F)_a
# (d) T-tensor: (1/2)(D_mu eps_A) gamma_5 gamma^mu (x) T^A_F, T^A ~ Sigma-type
# (e) mean curvature: -(5/4)(d_mu ln det h) gamma^mu (x) 1   [script 205]
def chan_a(stage, mu, a, b, coeff=1.0):
    Sig = 0.25 * (GF(a, stage) @ GF(b, stage) - GF(b, stage) @ GF(a, stage))
    return coeff * GX(mu, stage) @ Sig

def chan_c(stage, mu, nu, a, coeff=1.0):
    g5 = np.kron(g5L if stage == 'L' else g5E, I32)
    return coeff * 0.25 * (GX(mu, stage) @ GX(nu, stage)
                           - GX(nu, stage) @ GX(mu, stage)) @ g5 @ GF(a, stage)

def chan_d(stage, mu, a, b, coeff=1.0):
    g5 = np.kron(g5L if stage == 'L' else g5E, I32)
    T = 0.5 * (GF(a, stage) @ GF(b, stage) - GF(b, stage) @ GF(a, stage))
    return coeff * 0.5 * g5 @ GX(mu, stage) @ T

def chan_e(stage, mu, coeff=1.0):
    return -1.25 * coeff * GX(mu, stage)

# representative component classes (mu/nu base index; a/b fibre index),
# spanning rotated-index counts 0,1,2 in each slot:
CLASSES = {
    "(a)": [("mu=0,ab=(0,1)", chan_a, (0, 0, 1)), ("mu=1,ab=(0,1)", chan_a, (1, 0, 1)),
            ("mu=0,ab=(0,6)", chan_a, (0, 0, 6)), ("mu=2,ab=(6,9)", chan_a, (2, 6, 9)),
            ("mu=0,ab=(0,9)", chan_a, (0, 0, 9))],
    "(c)": [("munu=(0,1),a=2", chan_c, (0, 1, 2)), ("munu=(1,2),a=2", chan_c, (1, 2, 2)),
            ("munu=(0,1),a=6", chan_c, (0, 1, 6)), ("munu=(1,2),a=9", chan_c, (1, 2, 9))],
    "(d)": [("mu=0,A=(0,1)", chan_d, (0, 0, 1)), ("mu=3,A=(0,1)", chan_d, (3, 0, 1)),
            ("mu=0,A=(6,9)", chan_d, (0, 6, 9)), ("mu=1,A=(0,9)", chan_d, (1, 0, 9))],
    "(e)": [("mu=0", chan_e, (0,)), ("mu=1", chan_e, (1,))],
}

def beta_class(W):
    """+1 if beta W^dag beta = +W, -1 if = -W, 0 if neither (mixed)."""
    plus = np.linalg.norm(beta @ W.conj().T @ beta - W, 2)
    minus = np.linalg.norm(beta @ W.conj().T @ beta + W, 2)
    scale = max(np.linalg.norm(W, 2), 1e-30)
    if plus < TOL * max(1, scale):
        return +1
    if minus < TOL * max(1, scale):
        return -1
    return 0

# The Krein adjoint is an ANTI-automorphism, so the displayed terms need not
# share one class; the audit MEASURES the class table and checks the two
# classes that are forced by structure:
#   * channel (a) sits INSIDE D^gauge_mu and pairs with the derivative
#     (dagger-odd), so its matrix must be beta-ODD;
#   * channel (e) is the measure compensator (script 205): it pairs with the
#     fibre-volume defect, so its matrix must be beta-EVEN;
#   * channels (c),(d): the matrix class is recorded; their ACTION-level
#     reality runs through the Majorana/charge-conjugation pairing (the
#     manuscript's Hermitian-Yukawa sector, sec:Hermitian-Yukawa), which is a
#     C-matrix symmetry statement, not a beta statement -- flagged as the
#     remaining half of the reality audit, not asserted here.
class_table_phys = {}
for ch, comps in CLASSES.items():
    cl = [beta_class(fn('L', *idx)) for label, fn, idx in comps]
    class_table_phys[ch] = cl
    print(f"   physical beta-class {ch}: {cl}")
ok_definite = all(c in (+1, -1) for cl in class_table_phys.values() for c in cl)
check("every displayed component has a DEFINITE physical Krein class (no mixing)",
      ok_definite, "the class table is well-defined channel component by component")
check("channel (a) is uniformly beta-ODD (pairs with the derivative in D^gauge)",
      all(c == -1 for c in class_table_phys["(a)"]))
check("channel (e) is uniformly beta-EVEN (the script-205 measure compensator)",
      all(c == +1 for c in class_table_phys["(e)"]))
uniform_cd = all(len(set(class_table_phys[ch])) == 1 for ch in ("(c)",))
check("channel (c) class is component-uniform (recorded; action-level reality = "
      "Majorana/C-pairing, sec:Hermitian-Yukawa -- flagged, not asserted)",
      uniform_cd, f"(c): {class_table_phys['(c)']}, (d): {class_table_phys['(d)']}")

print()
print("=" * 78)
print("PART 3 -- PHASES ARE FORCED: CONTRACTION PAIRING (rule vs real data)")
print("=" * 78)

def n_rot(idx_tuple):
    """number of rotated indices carried by the coefficient component"""
    n = 0
    base_idx = idx_tuple[:-2] if len(idx_tuple) == 3 else idx_tuple
    # bookkeeping per channel handled explicitly below instead
    return n

sign_table = {}
worst_im = 0.0
for ch, comps in CLASSES.items():
    for label, fn, idx in comps:
        # rotated-index count of the COEFFICIENT component:
        if fn is chan_a:
            mu, a, b = idx
            n = (mu in BASE_ROT) + (a in FIB_ROT) + (b in FIB_ROT)
        elif fn is chan_c:
            mu, nu, a = idx
            n = (mu in BASE_ROT) + (nu in BASE_ROT) + (a in FIB_ROT)
        elif fn is chan_d:
            mu, a, b = idx
            n = (mu in BASE_ROT) + (a in FIB_ROT) + (b in FIB_ROT)
        else:
            mu, = idx
            n = (mu in BASE_ROT)
        # rule-based continuation: physical operator with coefficient i^n
        W_rule = (1j ** n) * fn('L', *idx)
        # real-data final-stage operator:
        W_final = fn('E', *idx)
        # they must agree up to a REAL sign:
        num = np.vdot(W_final, W_rule)
        den = np.vdot(W_final, W_final)
        ratio = num / den
        worst_im = max(worst_im, abs(ratio.imag),
                       np.linalg.norm(W_rule - ratio * W_final, 2))
        sign_table[(ch, label)] = int(np.sign(ratio.real))
check("rule-based continuation = (+-1) x real-data final operator, ALL classes",
      worst_im < 1e-11,
      f"max residual imaginary part / mismatch = {worst_im:.2e}")
signs = sorted(set(sign_table.values()))
check("no residual phase ambiguity: every class lands on a real sign",
      signs and all(s in (-1, 1) for s in signs),
      f"signs found: {signs} (the i's pair to -1's: contraction pairing)")

print()
print("=" * 78)
print("PART 4 -- FINAL-STAGE CLASS TABLE AND THE SECTOR BUDGET")
print("=" * 78)

table = {}
for ch, comps in CLASSES.items():
    classes = []
    for label, fn, idx in comps:
        W = fn('E', *idx)
        h = np.linalg.norm(W - W.conj().T, 2) < TOL
        a_ = np.linalg.norm(W + W.conj().T, 2) < TOL
        classes.append('H' if h else ('A' if a_ else '?'))
    table[ch] = classes
    print(f"   {ch}: dagger classes {classes}")
check("every final-stage channel component is exactly Hermitian or anti-Hermitian",
      all(c in ('H', 'A') for cl in table.values() for c in cl),
      "no mixed/indefinite phases survive the audit")

# Sector budget: D_s = D_0 + s W_total (audited); the non-normal part of
# P_s = D_s^2 is bounded linearly, inside the 202/204 framework.
xi = rng.normal(size=4)
D0 = sum(xi[m] * GX(m, 'E') for m in range(4)) + 1.6 * GF(0, 'E') + 0.7 * GF(1, 'E')
W_tot = sum(fn('E', *idx) * rng.normal() for ch, comps in CLASSES.items()
            for label, fn, idx in comps)
nD0, nW = np.linalg.norm(D0, 2), np.linalg.norm(W_tot, 2)
ok = True
for s in (0.05, 0.1, 0.2):
    Ps = (D0 + s * W_tot) @ (D0 + s * W_tot)
    nn = np.linalg.norm(Ps - Ps.conj().T, 2)
    ok &= nn <= 4 * s * nW * nD0 + 4 * s * s * nW * nW + 1e-10
check("||P_s - P_s^dag|| <= 4 s ||W|| ||D_0|| + O(s^2): inside the 202/204 sector budget",
      ok, f"||D_0|| = {nD0:.2f}, ||W|| = {nW:.2f}")

print()
print("=" * 78)
print("PART 5 -- THE AUDIT IS LOAD-BEARING: ONE DROPPED i BREAKS BOTH STAGES")
print("=" * 78)

# Mis-phase: multiply one component by a stray i (equivalently: continue the
# F_{0 1}-type coefficient without its rotation factor).  Two detectors:
# (i) the physical Krein class FLIPS (a definite class becomes the opposite
#     definite class -- the tampered term no longer fits its structural role);
W_disp = chan_c('L', 0, 1, 2)
cl_disp = beta_class(W_disp)
cl_bad = beta_class(1j * W_disp)
check("mis-phase FLIPS the physical Krein class of the component",
      cl_disp in (+1, -1) and cl_bad == -cl_disp,
      f"displayed class {cl_disp:+d} -> tampered class {cl_bad:+d}")

# (ii) the forced-continuation identity of Part 3 fails: the tampered
#     coefficient leaves a RESIDUAL i -- it cannot arise from any real
#     Lorentzian configuration.  (Note the spectral detector is NOT the right
#     one here: dropping the i on an anti-Hermitian final-stage component
#     HERMITIANISES it -- a nicer spectrum with the wrong physics.)
mu, nu, a = 0, 1, 2
n = (mu in BASE_ROT) + (nu in BASE_ROT) + (a in FIB_ROT)
W_rule_bad = (1j ** (n + 1)) * chan_c('L', mu, nu, a)   # one extra stray i
W_final = chan_c('E', mu, nu, a)
ratio_bad = np.vdot(W_final, W_rule_bad) / np.vdot(W_final, W_final)
ratio_good = np.vdot(W_final, (1j ** n) * chan_c('L', mu, nu, a)) / np.vdot(W_final, W_final)
check("mis-phase violates the forced-continuation identity (residual i ~ 1)",
      abs(ratio_bad.imag) > 0.99 and abs(ratio_good.imag) < 1e-12,
      f"|Im ratio|: audited {abs(ratio_good.imag):.1e} vs tampered {abs(ratio_bad.imag):.3f}")

print()
print("=" * 78)
print("PART 6 -- SECTORIAL COMPATIBILITY: POSITIVE REAL PART AND THIN STRIP")
print("=" * 78)

# per-KK-level battery: D_k + sW with audited channels.  P_s is generally
# NON-normal (mixed H/A channel classes), so the honest criteria are:
#   (i)  Re spec(P_s) > 0 at every level for s ||W|| < 0.5 * gap  (Weyl), and
#   (ii) |Im spec(P_s)| <= the Part-4 non-normality budget 4 s ||W|| ||D_k||
#        (+O(s^2)) at every level,
# These are sectorial/off-shell controls.  Script 214 shows that an upper/lower
# conjugate pair inside this strip needs opposite real-frequency contour
# rotations, so these checks do not promote script 199 by themselves.
ok_pos, ok_strip = True, True
detail = []
for k in range(6):
    lam_k = k + 1.5
    Dk = lam_k * GF(0, 'E') + 0.9 * GF(1, 'E') + sum(xi[m] * GX(m, 'E') for m in range(4))
    gap = np.sqrt(lam_k ** 2 + 0.81 + float(xi @ xi))
    s = 0.5 * gap / nW
    nDk = np.linalg.norm(Dk, 2)
    ev = np.linalg.eigvals((Dk + s * W_tot) @ (Dk + s * W_tot))
    budget = 4 * s * nW * nDk + 4 * s * s * nW * nW
    ok_pos &= float(np.min(ev.real)) > 0
    ok_strip &= float(np.max(np.abs(ev.imag))) <= budget + 1e-10
    if k in (0, 5):
        detail.append(f"k={k}: minRe={np.min(ev.real):.2f}, "
                      f"max|Im|={np.max(np.abs(ev.imag)):.2e} <= {budget:.2e}")
check("Re spec(P_s) > 0 at every level for s||W|| = gap/2 (sectorial control)",
      ok_pos, "; ".join(detail))
check("|Im spec(P_s)| within the O(s) non-normality budget at every level",
      ok_strip, "the audited channels keep the spectrum in the sectorial strip")

print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 206 -- the channel phase audit; WP-7.7B input 2 closed):
  * The two rotations act on exactly the SEVEN (7,7)-negative directions
    (3 base-spatial + 3 shift + 1 conformal), and every rotated index in every
    channel is contracted between a coefficient and a Clifford/derivative
    slot: the Wick/GHP i's cancel pairwise to real signs.  The continuation
    phases are FORCED -- there is nothing to choose and no prescription
    dependence.
  * Every displayed component has a DEFINITE physical Krein class, and the
    two structurally-forced classes come out right: (a) beta-odd (pairs with
    the derivative inside D^gauge), (e) beta-even (the script-205 measure
    compensator).  (c),(d) classes are recorded; their action-level reality
    is the Majorana/C-pairing of the Hermitian-Yukawa sector -- the honest
    remaining half of the reality statement, flagged, not asserted.
  * At the final (14,0) stage every channel component is exactly Hermitian or
    anti-Hermitian (recorded table); the non-normal part of P_s is linearly
    bounded, inside the script-202/204 sectorial framework, and the perturbed
    spectra keep Re > 0 with an O(s)-thin imaginary strip below the threshold.
    This closes the algebraic phase and sectorial input only: script 214 proves
    that conjugate pairs in that strip obstruct a universal single -i0
    Feynman cut unless an additional symmetrizer or transported contour exists.
  * A single stray i flips a component's physical Krein class and leaves a
    residual i in the forced-continuation identity: mis-phased data cannot
    arise from any real Lorentzian configuration.  The audit is load-bearing
    (and the naive spectral detector would mislead: mis-phasing an
    anti-Hermitian component Hermitianises it).
  * Historical follow-up: scripts 207--209 subsequently closed the Agmon,
    coupled-graph-domain, and C-pairing inputs.  Script 214 isolates the new
    value-level symmetrizer/transported-contour fork.
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
