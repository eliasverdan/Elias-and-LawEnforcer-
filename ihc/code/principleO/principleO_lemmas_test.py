"""
Which prequel constraints of the 'non-preferential void' are lemmas of Principle O, and what does Principle O
imply for TIME?  (3 Oct 2026)

P1  Signature: can the no-boundary saddle be Lorentzian?            (prequel Lemma D)
P2  Time orientation of the Lorentzian universe (elliptic de Sitter) (new: non-preference on time)
P3  Space orientation of the Lorentzian universe                    (new)
P4  The quotient: free isometric involutions of the round S^4       (prequel Lemma E, centrality)
P5  Simple connectivity                                             (prequel Lemma B remark)
P6  Time origin and time scale                                      (Tier 1 / paper 2)
P7  What 'no preferred time direction' does to energy: the image term of twisted vs untwisted fields
"""
import numpy as np, itertools

print("=" * 78); print(" P1  SIGNATURE OF THE SADDLE"); print("=" * 78)
# Euler characteristic from the cellular chain complex with real coefficients
def betti_RPn(n):
    d = {k: 1 + (-1)**k for k in range(1, n + 1)}           # boundary maps (untwisted)
    rank = {k: (1 if d[k] != 0 else 0) for k in d}
    return [1 - (rank.get(k, 0)) - (rank.get(k + 1, 0)) for k in range(n + 1)]
b_RP4 = betti_RPn(4); chi_RP4 = sum((-1)**k*b for k, b in enumerate(b_RP4))
print(f"  Betti numbers (real) of RP^4: {b_RP4}  -> chi(RP^4) = {chi_RP4};  chi(S^4) = 2")
print("""  A closed manifold admits a Lorentzian metric iff it carries a nowhere-vanishing line field, iff chi = 0
  (Poincare-Hopf / Markus). chi(S^4) = 2 and chi(RP^4) = 1, so NEITHER admits a Lorentzian metric.
  => The compact no-boundary saddle is necessarily Riemannian: a topological theorem, not a preference argument.
     (The prequel's reason, 'a Lorentzian metric needs a time orientation', is not right: Lorentzian manifolds
     without a time orientation exist, and elliptic de Sitter space is one, see P2. The conclusion survives on
     the topological argument.)""")

print("\n" + "=" * 78); print(" P2/P3  TIME AND SPACE ORIENTATION OF ELLIPTIC DE SITTER SPACE"); print("=" * 78)
# dS_4: -X0^2 + X1^2 + ... + X4^2 = 1 in R^{4,1}; elliptic dS: X ~ -X. Take p on the X0 = 0 slice.
p = np.array([0., 1., 0., 0., 0.])
A = -np.eye(5)                       # the identification, differential is -I
t_future = np.array([1., 0., 0., 0., 0.])      # future-pointing timelike tangent at p (increasing X0)
img = A @ t_future
print(f"  future-pointing vector at p: {t_future[:1]} (X0-component) -> image at -p: {img[:1]}  => past-pointing")
# space: tangent frame of the S^3 slice at p, oriented with the outward normal p (spatial part)
e = np.eye(5)[[2, 3, 4]]             # tangent directions X2, X3, X4 at p
det_p = np.linalg.det(np.vstack([p[1:], e[:, 1:]]))
det_img = np.linalg.det(np.vstack([(A @ p)[1:], (e @ A.T)[:, 1:]]))
print(f"  spatial frame orientation at p: {det_p:+.0f};  pushed frame at -p (with its outward normal): {det_img:+.0f}"
      f"  => {'preserved' if det_p*det_img > 0 else 'reversed'}")
print("""  => Elliptic de Sitter space is space-orientable but NOT time-orientable. The non-orientability that
     Principle O imposes on the Euclidean saddle appears in the Lorentzian universe entirely as the absence of a
     global arrow of time. Spatial handedness IS globally defined on each spatial slice.
  So, as a lemma of Principle O + no-boundary continuation:
     (L-T) There is no globally preferred direction of time. A time direction exists only locally, per observer
           patch; antipodal observers have opposite arrows (Schrodinger; Gibbons; Parikh-Savonije-Verlinde).
  Consequences already used: no global Fock vacuum (positive frequency is patch-relative), the observer-patch
  state of paper 3. Inflation supplies a LOCAL arrow in each patch, consistently.""")

print("\n" + "=" * 78); print(" P4  THE QUOTIENT: FREE ISOMETRIC INVOLUTIONS OF THE ROUND S^4"); print("=" * 78)
free = []
for signs in itertools.product([1, -1], repeat=5):          # orthogonal involutions are conjugate to diag(+-1)
    has_fixed = any(s == 1 for s in signs)                     # a +1 eigenvector gives fixed points on S^4
    if not has_fixed: free.append(signs)
print(f"  orthogonal involutions diag(+-1) of R^5 acting freely on S^4: {free}")
print("""  => Up to conjugacy the only fixed-point-free ISOMETRIC involution is -I: the antipodal map (also the
     unique non-trivial central element of O(5)). Linear algebra, no further principle needed.
  Correction to the prequel's Lemma E: it is NOT true that every smooth free involution of S^4 is conjugate to
  the antipodal map: Cappell-Shaneson and Fintushel-Stern constructed exotic free involutions (exotic RP^4s).
  The statement holds for isometric involutions of the round metric, which is all that is needed; and under
  Principle O + Bishop (paper 1) RP^4 is selected by the action anyway.""")

print("\n" + "=" * 78); print(" P5  SIMPLE CONNECTIVITY"); print("=" * 78)
print("""  The prequel's companion proofs require simple connectivity ('a non-trivial fundamental group is a preferred
  configuration'). This contradicts the conclusion: pi_1(RP^4) = Z_2, and ANY non-orientable manifold has
  w_1 != 0, hence pi_1 != 1. Under Principle O simple connectivity is excluded, not required.
  => Drop it. (Paper 1 never uses it: Bishop applies to the orientation double cover.)""")

print("\n" + "=" * 78); print(" P6  TIME ORIGIN AND TIME SCALE"); print("=" * 78)
print("""  - Time origin: the saddle's isometry group O(5) (Euclidean) continues to O(4,1)/Z_2: every point and every
    slicing is equivalent; there is no preferred moment. (Already Tier 1: maximal symmetry is an output.)
  - Time scale: in the gauged theory the Planck scale is a choice of gauge (paper 2), so the unit of time is a
    convention; the only physical times are ratios (e.g. H/m). (Derived, paper 2.)""")

print("\n" + "=" * 78); print(" P7  DOES 'NO PREFERRED TIME DIRECTION' FLIP ENERGY?"); print("=" * 78)
# conformally coupled scalar on S^4 of radius 1/H: G(x,y) = H^2/(8 pi^2) * 1/(1 - Z), Z = cos(geodesic angle)
H = 1.0
G_antipodal = H**2/(8*np.pi**2)/(1 - (-1))
print(f"  Conformal scalar, Euclidean vacuum: the image term G(x,-x) = H^2/(16 pi^2) = {G_antipodal:.4f} H^2")
print("""  On RP^4: <phi^2> = <phi^2>_S4 + G(x,-x) (untwisted)  or  - G(x,-x) (twisted).  The topological parts of
  twisted and untwisted fields have OPPOSITE signs (likewise for <T_mu nu>), so a twisted/untwisted pair of
  equal mass cancels the identification's own contribution exactly. But that contribution is ~H^4: the LOCAL
  (UV) vacuum energy is untouched, and energy density is even under time reversal (T_00 -> T_00).
  => Non-preference on time gives no sign flip of local vacuum energy (consistent with the earlier test).""")

print("\n" + "=" * 78); print(" SUMMARY: THE PREQUEL CONSTRAINTS UNDER PRINCIPLE O"); print("=" * 78)
print("""  Lemma of Principle O (+ no-boundary), new or restated correctly:
    (L-T)  no global arrow of time; space-orientable, not time-orientable              [P2/P3, derived]
    (L-S)  Riemannian saddle forced: chi(S^4) = 2, chi(RP^4) = 1 admit no Lorentzian metric [P1, derived]
    (L-Q)  the antipodal map is the unique free isometric involution / central element   [P4, derived]
  Already an OUTPUT of paper 1 (stronger than the prequel's argument):
    maximal symmetry (Bishop), the selection of RP^4 among non-orientable saddles.
  Inputs of the no-boundary setting, not lemmas of O: compactness, no boundary, smoothness.
  Derived elsewhere: no preferred scale (paper 2), the twisted field (paper 3, given the coupling + inflation).
  Wrong as stated, to drop or correct: simple connectivity (contradicts RP^4); 'every free involution of S^4
  is antipodal' (false smoothly); 'Lorentzian requires a time orientation' (false; the conclusion survives
  via chi).""")
