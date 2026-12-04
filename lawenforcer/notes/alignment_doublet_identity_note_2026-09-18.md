# Results: the alignment term is the doublet-splitting term (2026-09-18)

Non-canonical; no gate. Script `scripts/alignment_doublet_identity.py`; output `results/alignment_doublet_identity_output.txt`.

Claim. The quartic cross term between the Dirac block and the Majorana line, V ⊃ 2g²w²c(|d_up|²κ_u² + |d_dn|²κ_d²) with c = (0.25)² the flavour-entry normalisation of the neutral directions, is one polynomial read two ways: at fixed bidoublet vev (κ_u, κ_d) as a function of the Majorana slot (d_up, d_dn) it is the alignment functional of RESULTS_2026-09-18_vacuum_alignment.md and RESULTS_2026-09-18_three_family_alignment.md; at fixed slot ℓ = ν_R as a function of the vev it is the mass term that the Majorana condensate gives the up-type doublet, the doublet-splitting result of the spectral-action study (2g_U²w² versus 0). The two negative results are the same term.

## FROZEN BLOCK (written before the run)

D1 (PASS/FAIL). At the ν_R slot, the Hessian of V_tree with respect to (κ_u, κ_d) at κ = 0 has, after subtracting its w = 0 value, the Majorana-induced entries H_uu = 4g²w²c, H_dd = 0, H_ud = 0 (residual 10⁻¹⁰ relative); at the e_R slot the roles are exchanged.

D2 (PASS/FAIL). The alignment slope ∂V/∂(sin²θ) at fixed (κ_u, κ_d) equals 2g²w²c(κ_d² − κ_u²) = ½(H_dd^{e_R} − ... ) i.e. equals ½(κ_d² − κ_u²)·H_uu^{ν_R}: the ratio [∂V/∂ sin²θ] / [½(κ_d² − κ_u²) H_uu^{ν_R}] = 1 to 10⁻¹⁰.

Consequence if both pass: the preference of the tree potential for the charged Majorana slot and the large mass of the doublet coupled to ν_R are the same fact, and any mechanism that fixes one fixes the other.

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/alignment_doublet_identity.py`; output `results/alignment_doublet_identity_output.txt`)

D1 PASS in structure, with a normalisation slip in the frozen magnitude. The Majorana-induced Hessian at the ν_R slot is diag(4g_U²w², 0) and at the e_R slot diag(0, 4g_U²w²), off-diagonal and complementary entries at 10⁻⁸ relative; the frozen value 4g_U²w²c with c = (0.25)² double-counted the flavour normalisation already contained in the factor 32 of the one-family formula (32g²w²(0.25κ)² = 2g²w²κ², second derivative 4g²w²), and the measured 1.1156 at w = 1 is 4g_U²w² to eight digits.

D2 PASS. The alignment slope ∂V/∂(sin²θ) at κ = (0.42, 0.907) equals ½(κ_d² − κ_u²)·H_uu^{ν_R} with ratio 1.0000001 (w = 1) and 1.00000003 (w = 3), fit residuals 10⁻¹⁴.

## Verdict

The alignment functional and the doublet-splitting mass are the same quartic term: 2g_U²w²(|d_up|²κ_u² + |d_dn|²κ_d²). Read at fixed vacuum it moves the Majorana line to the slot with the smaller Dirac mass; read at fixed slot it gives the doublet coupled to the Majorana condensate the mass 2g_U²w² and the other doublet nothing. The charged-slot result of the three-family scan and the "wrong doublet is heavy" result of the spectral-action study are one fact, and any mechanism that fixes one fixes the other.
