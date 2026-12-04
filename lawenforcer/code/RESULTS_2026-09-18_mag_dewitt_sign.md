# Results: the DeWitt sign as the nonmetricity mass term of metric-affine gravity (2026-09-18)

Non-canonical; no gate. Script `scripts/mag_dewitt_sign.py`; output `results/mag_output.txt`; numbers `results/mag_numbers.json`. Route 3 of NOTE_2026-09-17_dynamical_routes.md.

Setting. In metric-affine gravity (Hehl, McCrea, Mielke, Ne'eman, Phys. Rep. 258 (1995) 1) the connection is independent and the nonmetricity Q_μ = −∇_μ g is a one-form with values in V = Sym²(T*X). The metric is the Goldstone/Higgs field of GL(4) → SO(1,3), and in unitary gauge (g = η) its ten Goldstone directions are eaten by the nonmetricity, whose algebraic quadratic Lagrangian is then a mass term. The general quadratic nonmetricity Lagrangian has five invariants; the DeWitt-form Lagrangian L_Q = η^{μν}G_λ(Q_μ,Q_ν) = Q_{μαβ}Q^{μαβ} + λ Q_μQ^μ (Q_μ = Q_{μα}{}^α) uses two of them, with a₃/a₁ = λ and no index-crossed terms. The programme's λ = −1/2, inertia (6,4) of G_λ, then becomes a statement about the sign structure of the nonmetricity mass term. Kinetic terms for the nonmetricity come from curvature-squared invariants; the trace part Q_μ (the Weyl vector) has as its field strength the homothetic curvature R^α{}_{αμν} = ∂_μΓ^α_{αν} − ∂_νΓ^α_{αμ}, which is proportional to dQ.

## FROZEN BLOCK (written before the run; items M1–M3 were derived by hand first and the script certifies them)

M1. Signature. The mass-term bilinear B_λ(Q,Q) = η^{μν}G_λ(Q_μ,Q_ν) on the 40 components of Q has signature (18, 22) for λ < −1/4 and (7·1 + 3·3, 7·3 + 3·1) = (16, 24) for λ > −1/4 [inertia of η ⊗ G: (p₁p₂+q₁q₂, p₁q₂+q₁p₂)]; degenerate at λ = −1/4.

M2. Projective transformations Γ → Γ + δ⊗A shift Q_{μαβ} → Q_{μαβ} + 2A_μ g_{αβ}; B_λ changes by 4(1+4λ)[2A^μ Q_μ + 4A_μA^μ]. Hence B_λ is projectively invariant exactly at λ = −1/4 (the Weyl vector is pure gauge there), and for λ ≠ −1/4 the Weyl vector acquires a mass term 4(1+4λ)·4 A_μA^μ whose sign relative to the traceless-sector mass term (+1) is negative for λ < −1/4 and positive for λ > −1/4.

M3. Spin decomposition (rest frame, SO(3)): the 40 components carry spin content 0 (×3), 1 (×5), 2 (×3), 3 (×1). The per-sector mass matrices at λ = −1/2 are to be recorded; the pure-trace (Weyl) direction lies in the spin-1 (and spin-0 via Q_0) sectors with coefficient 4(1+4λ) = −4 relative to the traceless spin-2 sector's +1.

M4. Physical statement (conditional, derived, not numerically decidable here): in any metric-affine theory whose kinetic terms give the Weyl vector a healthy Maxwell term (the coefficient of the homothetic-curvature-squared invariant of the sign that makes the traceless sector healthy), λ < −1/4 makes the Weyl vector a tachyon. The DeWitt sign is therefore admissible only if the Weyl vector does not propagate: projective invariance of the kinetic sector, or a vanishing homothetic-curvature coefficient. This is the metric-affine form of general relativity's own statement that the conformal factor is not a propagating degree of freedom. Kill criterion 3 of the dynamics note is triggered for the class of theories in which the Weyl vector propagates, and not triggered for the projectively invariant class.

M5. Remark to certify: read as a mass term for the metric fluctuation h itself (which it is not, in the metric-affine reading), G_λ(h,h) is the Fierz–Pauli mass term only at λ = −1; at λ = −1/2 it propagates the Boulware–Deser scalar ghost. The script verifies the Fierz–Pauli value.

Literature to check before citing: Percacci and Sezgin, "New class of ghost- and tachyon-free metric affine gravities", Phys. Rev. D 101 (2020) 084040 (arXiv:1912.01023), for the classification of propagating sectors.

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/mag_dewitt_sign.py`; output `results/mag_output.txt`)

One correction to the frozen text, made after the first run: the linear term of the projective shift is 4(1+4λ)·A^μ tr(η⁻¹Q_μ), not twice that (the first run showed the discrepancy as exactly one copy of that term; the corrected formula is certified to 10⁻¹⁴). The structural claims of M2 (proportionality to 1+4λ, invariance at λ = −1/4) were already confirmed by the first run.

M1 PASS. Signature of B_λ on the 40 nonmetricity components: (18, 22, 0) at λ = −1/2 and at λ = −1; (16, 24, 0) at λ = 0 and λ = +1; (15, 21, 4) at λ = −1/4. Fibre inertia (6,4), (7,3), (6,3,1) respectively.

M2 PASS. B(Q + 2Aη) − B(Q) = 4(1+4λ)[A^μ tr(η⁻¹Q_μ) + 4A_μA^μ], verified to 10⁻¹⁴ at λ = −1/2, −1/4, 0, +1. The nonmetricity mass term is projectively invariant exactly at λ = −1/4.

M3 PASS (recorded). SO(3) content of the 40 components: spin 3 (×1), spin 2 (×3), spin 1 (×5), spin 0 (×3). The per-sector eigenvalues mix the Lorentz signs of η^{μν} with the fibre signs of G_λ, so the informative quantity is the relative sign at fixed Lorentz structure, which is the Weyl-vector line below.

Weyl vector. On the pure-trace direction Q_μ = q_μη, B = 4(1+4λ) q_μq^μ: coefficient −4 at λ = −1/2, 0 at −1/4, +4 at 0, +20 at +1, against +1 for a traceless direction with the same Lorentz structure. For λ < −1/4 the Weyl vector's mass term has the opposite sign to the traceless sector's.

M5 PASS. h_{μν}h^{μν} − h² = G_{−1}(h,h) (residual 0): the Fierz–Pauli value is λ = −1, not −1/2.

Trace identity PASS. For the torsion-free nonmetricity distortion N^λ_{μν} = ½g^{λρ}(Q_{μρν} + Q_{νρμ} − Q_{ρμν}), N^λ_{λμ} = ½Q_μ (residual 3×10⁻¹⁶): the homothetic curvature R^α{}_{αμν} is ½(dQ)_{μν}, the field strength of the Weyl vector, so a healthy kinetic term for the Weyl vector is available in any metric-affine Lagrangian containing the homothetic-curvature-squared invariant with the standard sign.

## Verdict

M4 stands as a conditional statement, now with every ingredient certified: in a metric-affine theory in which the Weyl vector propagates with a healthy Maxwell term, the DeWitt sign λ < −1/4 gives it a mass term of the wrong sign relative to the traceless sector, i.e. a tachyon; λ = −1/4 removes it by projective invariance; λ > −1/4 makes it a healthy massive vector. The programme's λ = −1/2 is therefore admissible in metric-affine gravity only if the Weyl vector does not propagate: projective invariance of the kinetic (curvature-squared) sector, or a vanishing homothetic-curvature coefficient, which is the metric-affine form of general relativity's statement that the conformal factor is not a propagating degree of freedom. Kill criterion 3 of the dynamics note is triggered for the class of theories with a propagating Weyl vector and not triggered for the projectively invariant class. The metric-affine route does not decide λ; it converts the sign choice into a choice of that class. The Fierz–Pauli remark rules out reading G_{−1/2} as a graviton mass term.

Not verified here: the classification of propagating sectors in the general quadratic metric-affine Lagrangian (Percacci–Sezgin, arXiv:1912.01023, to be checked before citing), and whether the programme's other requirements are compatible with the projectively invariant class.

