# Knopki–Kuntz (arXiv:2511.15466v1): a close reading against the record (12 Oct 2026)

**Source.** H. Knopki and I. Kuntz, "The effective field theory of the gravitational functional measure",
arXiv:2511.15466v1 [hep-th], 19 Nov 2025. Read from the arXiv LaTeX source (`EFT-measure.tex`; the scratch copy is not
in the repo). I did not confirm a journal version. The equation numbers below are the paper's.

## 1. What the paper does

1. **Set-up (§3).** It takes the leading term of an EFT expansion of the configuration-space metric, the DeWitt
   family (eq. dw), G = ½(g g + g g + λ_KK g g). The variable is g^{μν}, but the form is invariant under
   g ↦ g⁻¹. In our convention this is h·h + (λ_KK/2)(tr h)², so **λ_KK = 2λ** (confirmed from the source; it was
   inferred in Test DH §0.3).
2. **Measure (§4).** The measure is √Det G. In one loop, with the de Donder gauge F_μ = ∇^νh_μν − ½∇_μh and
   Feynman–'t Hooft α = 1, the Hessian is minimal: −□O + U, with O = ½(gg + gg − gg). That is the DeWitt metric at
   λ_KK = −1, ours −½ (eq. K).
   - The derivative-free part is log det(G⁻¹O).
   - G⁻¹O has eigenvalue 1 on the traceless part and −1/(2λ_KK + 1) on the trace (n = 4).
   - With a proper-time cutoff, its a₀ term gives a cosmological-constant-like term
     Λ_m = Λ⁴/(2(4π)²) · log(−1/(2λ_KK + 1)) (eq. cc).
3. **Unitarity (§4).** For 2λ_KK + 1 > 0 the log has an imaginary part, which they call non-unitary. So the
   physical region is λ_KK < −½, i.e. **λ < −¼**.
4. **RG (§5).** Holding Λ_m fixed as Λ runs defines β_λ = −2(2λ_KK + 1) log|2λ_KK + 1|. The fixed points are
   λ_KK = −1 (UV-attractive; ours −½) and −½ (singular; ours −¼). Every unitary trajectory flows to −1 in the UV.
   If Λ_m is read as vacuum energy, its positivity gives −1 ≤ λ_KK ≤ −½.

## 2. What it actually establishes (my reading)

**(a) The UV fixed point is "G = O".**
- Λ_m = Λ⁴ f(λ) with f = log det(G⁻¹O). Holding Λ_m finite as Λ → ∞ forces f → 0, i.e. det(G⁻¹O) → 1.
- Only the trace eigenvalue depends on λ, so this happens iff G = O.
- So the "RG selection" is the statement that the fibre metric must equal the principal symbol of the gauge-fixed
  Einstein–Hilbert Hessian. That is the Vilkovisky/GPS prescription the record already has (paper (b)), with an RG
  justification attached.

**(b) It inherits the gauge premise.**
- O is the principal symbol only in the minimal gauge (de Donder with ½, α = 1). Other gauges make the Hessian
  non-minimal, so its symbol is not k²·O and the measure term is not of this form.
- The paper fixes this gauge and does not discuss the dependence. Its §3 itself notes that "the minimal form requires a
  choice of gauge".
- So it is **not independent** of our paper's premise. It is the same premise (G = the minimal-gauge kinetic form).

**(c) The flow of λ is a renormalisation choice.**
- The Λ⁴ term is a cosmological-constant term. In Wilsonian EFT the bare cosmological constant also runs and can absorb
  it, which is how §4 says power divergences are normally treated.
- Attributing all of it to the running of λ (truncation: no bare-CC flow) is what makes λ run. With a CC
  counterterm, λ need not run at all.
- The paper's own footnote says overall constants in G renormalise the cosmological constant.

**(d) Unitarity is the conformal-sign condition.**
- The imaginary part appears iff G's trace eigenvalue has the opposite sign to O's.
- Since O = G₋½ has a negative trace eigenvalue (the conformal mode), unitarity ⟺ G and O have the same inertia.
- In n dimensions: O's trace eigenvalue is 1 − n/2 and G's is 1 + nλ_KK/2. The same sign means
  **λ < −1/n, every n**, and the fixed-point condition G = O gives **λ = −½, every n**.
- In n = 4 this is exactly the ray on which the fibre has inertia (6,4): the Pati–Salam ray.
- So their unitarity condition is our conformal-sign corollary (gauge-metric paper Cor 4.1 / the restatement's
  rem:lambda), reached through the measure. Both are dimension-free, as Test DH is.

**(e) Limits.**
- One loop; the a₀ (derivative-free) term only; the DeWitt truncation. The authors note that higher-order metric
  terms "most likely change the above scenario".
- The "non-unitary" verdict rests on a constant imaginary term in Γ. A constant imaginary part is a decay-like phase,
  and its sign depends on the branch of the log. The argument is heuristic.

## 3. Where this leaves "what forces λ = −½"

Three routes in the record converge on one premise:
- the 10 Oct paper's (a)/(b): null gauge modes, the minimal ghost;
- Test DH: the Dirac/HKT reduction; per referee M2, its constraint at −½ is the time part of de Donder;
- Knopki–Kuntz: G equal to the minimal-gauge EH symbol.

All three say: **λ = −½ ⟺ the fibre metric is the principal symbol of the Einstein–Hilbert operator in the minimal
(de Donder–Feynman) gauge.** Each "derivation" moves the choice into that identification. None removes it.

What Knopki–Kuntz adds is a *reason someone might accept the identification*: with a fixed physical Λ_m and no CC
counterterm absorbing the measure term, any other λ leaves a cutoff-scale measure cosmological constant. And a second,
physical reading of the PS ray: λ < −¼ is where the one-loop measure keeps a real phase.

Neither changes Gate 588/603's ledger count (0).

**For the gauge-metric paper.** Cite it in §8 (related work) beside GPS2020 and Vilkovisky:
- its fixed point is G = O, the minimal-gauge symbol;
- its unitarity window, in our convention λ < −1/n, coincides with the conformal-sign condition (Cor 4.1) and, in
  n = 4, with the (6,4) ray.

Do **not** cite it as an independent derivation of −½.
