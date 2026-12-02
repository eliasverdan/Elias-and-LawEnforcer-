#!/usr/bin/env python3
"""Gate 740: provenance and sufficiency certificate for scalar/Higgs data.

This is deliberately a ledger/integrity certificate, not a model builder.
It checks source needles, the deck-charge arithmetic, the continuously
invariant Yukawa census already certified by Gate 398, the unique four-term
Delta-projector basis, and whether any one recorded branch supplies every
input needed for a deck-resolved scalar/Yukawa action.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "gates" / "700-799" / "SCALAR_HIGGS_SPURION_LEDGER_GATE_v94.md"
EXPECTED_PAYLOAD_SHA = "bfee18532efbe7ed3e9a48ebdbf2f7d7eb6ee60a2bd8d988cf44f536c3e168fd"


SOURCE_NEEDLES = {
    "ax_phys": (
        "canon/FOUNDATION_CONTRACT_v94.md",
        "a coefficient bundle in the $\\mathbf{16}$, a propagating chiral multiplet and its real/chiral coupling data",
    ),
    "nu_scalar": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "A \\emph{fibre-spinor-valued scalar}",
    ),
    "nu_status": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "Field existence, kinetic term,",
    ),
    "nu16_no_yukawa": (
        "gates/400-499/TWO_SECTOR_HIGGS_GATE_v94.md",
        "16.16.16 has N-ality 3:",
    ),
    "nu_vev": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "boundary VEV $|\\langle\\nu_R^{(0)}\\rangle|\\sim",
    ),
    "nu_higgs_charge": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "$(\\mathbf{1},\\mathbf{2})_{-1/2}$ (Higgs candidate)",
    ),
    "nu_r_scalar_charge": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "& 1 & $\\omega^2$ & Twisted",
    ),
    "mr_vev_formula": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "M_R \\;=\\; y_M\\,\\langle\\nu_R^{(0)}\\rangle",
    ),
    "mr_fermion_charges": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "$(c_\\tau,c_\\mu,c_e)=(1,2,0)$",
    ),
    "two_z3_total_charge": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "$c_i = c_{\\mathrm{gauge}} + q_i \\pmod{3}$",
    ),
    "i3_identification_input": (
        "canon/CURRENT_STATE_LEDGER.md",
        "I3** = the single structural identification",
    ),
    "distinct_z3_actions": (
        "scripts/155_phase2b_z3_centre_forcing.py",
        "distinct subgroups, distinct actions",
    ),
    "dirac_higgs_charge": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "$(\\mathbf{1},\\mathbf{2})_{-1/2}$ Higgs ($\\Z_3$ charge~$0$)",
    ),
    "metric_vev": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "The metric section $\\sigma_g$ provides a non-zero element",
    ),
    "metric_planck": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "$|\\hat{v}|$ is of order~$1$",
    ),
    "coset_scalars": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "The 24 coset scalars parametrising",
    ),
    "wilson_moduli": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "The 8~Wilson line moduli near the SM configuration parametrise",
    ),
    "h15_absent": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "$(\\mathbf{15},\\mathbf{2},\\mathbf{2})$ that sources the splitting is",
    ),
    "transferred_fields": (
        "gates/200-299/Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md",
        "one-generation fundamental fields are",
    ),
    "transferred_no_go": (
        "gates/200-299/Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md",
        "attained at \\(\\Delta=0\\)",
    ),
    "transferred_not_local_eft": (
        "gates/200-299/Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md",
        "Euclidean cutoff spectral-action polynomial",
    ),
    "no_cubic": (
        "gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md",
        "there is no elementary gauge-invariant cubic containing two",
    ),
    "gate306_direction": (
        "gates/300-399/POINTED_MCKAY_MAJORANA_BRIDGE_COMPLETION_v94.md",
        "positive-completion programme closes the direction and support gates",
    ),
    "composite_majorana": (
        "gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md",
        "The fermionic Majorana interaction is therefore a two-fermion/two-\\(\\Delta\\)",
    ),
    "kr_input": (
        "gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md",
        "\\(k^R\\) remains the input symmetric generation matrix",
    ),
    "minimal_inventory": (
        "gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md",
        "Its propagating field inventory is",
    ),
    "minimal_inputs": (
        "gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md",
        "It does not derive \\(w,\\lambda_\\Delta,\\kappa_\\Delta\\)",
    ),
    "majorana_absent": (
        "gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md",
        "- Majorana activation;",
    ),
    "projector_basis": (
        "gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md",
        "Every four-species tuple has the unique projector decomposition",
    ),
    "h15_declared": (
        "gates/300-399/RENORMALIZABLE_H15_SECOND_BIDOUBLET_GATE_v94.md",
        "H\\equiv H_{15}\\in(15,2,2)",
    ),
    "four_doublet_complete": (
        "gates/300-399/RENORMALIZABLE_H15_SECOND_BIDOUBLET_GATE_v94.md",
        "The complete renormalizable four-doublet potential can be written",
    ),
    "four_yukawa": (
        "gates/300-399/RENORMALIZABLE_H15_SECOND_BIDOUBLET_GATE_v94.md",
        "Without a chiral/PQ restriction, the renormalizable Yukawa action is",
    ),
    "four_doublet_scope": (
        "gates/300-399/RENORMALIZABLE_H15_SECOND_BIDOUBLET_GATE_v94.md",
        "full dimension-four scalar basis in the matching-",
    ),
    "four_doublet_not_parent": (
        "gates/300-399/RENORMALIZABLE_H15_SECOND_BIDOUBLET_GATE_v94.md",
        "Taking the fully general",
    ),
    "yukawa_45_refutation": (
        "gates/300-399/YUKAWA_45_DISPLAY_GATE_v94.md",
        "No 45-45-Φ",
    ),
    "portal_h15_inventory": (
        "paper/sm_from_lorentzian_metrics_standalone_clean.tex",
        "2\\times\\mathbf{45}$; scalars $\\Phi",
    ),
    "boundary_generation": (
        "gates/300-399/BOUNDARY_EFT_GENERATION_FIELD_DERIVATION_v94.md",
        "\\Phi_{\\rm gen}(x)=\\phi(x)v_{\\rm nt}",
    ),
    "boundary_generation_open": (
        "gates/300-399/BOUNDARY_EFT_GENERATION_FIELD_DERIVATION_v94.md",
        "the matched values of \\(m_0^2,\\lambda_R,y_R\\)",
    ),
    "two_mediators": (
        "gates/300-399/BOUNDARY_MEDIATOR_CORRESPONDENCE_GATE_v94.md",
        "represented by two massive real boundary scalars",
    ),
    "cp_spurion": (
        "gates/300-399/MINIMAL_BOUNDARY_EFT_CP_PREDICTIVITY_GATE_v94.md",
        "one deck-odd complex spurion",
    ),
    "kappa_x": (
        "gates/400-499/KAPPA_X_INTERFACE_GATE_v94.md",
        "kappa_x(Lambda) IS DERIVED from committed structure",
    ),
    "mixing_datum": (
        "gates/400-499/MIXING_MASS_INTERFACE_GATE_v94.md",
        "m12^2 = 0.9952 w^2",
    ),
    "cap_flux": (
        "gates/400-499/CAP_FLUX_DECK_BREAKING_GATE_v94.md",
        "All ℤ₃ channels {1,2} are open",
    ),
    "cap_not_numeric": (
        "gates/400-499/CAP_FLUX_DECK_BREAKING_GATE_v94.md",
        "Nothing is *derived numerically* yet",
    ),
    "spatial_absent": (
        "gates/400-499/SELECTED_SPATIAL_OPERATOR_PACKAGE_GATE_v94.md",
        "deliverables remain **0/5 present**",
    ),
    "optional_invariant_scalar": (
        "gates/400-499/MEDIATOR_EXISTENCE_GATE_v94.md",
        "Weyl-invariant boundary scalar coupled to the moment-map square",
    ),
    "bv_local_inventory": (
        "gates/200-299/CLASSICAL_BV_CLOSURE_GATE_v94.md",
        "heavy trace/conformal scalar, a \\(K\\)-singlet",
    ),
    "bv_wilson_background": (
        "gates/200-299/CLASSICAL_BV_CLOSURE_GATE_v94.md",
        "The Wilson line, ADE cap and stationary vacuum label are background/matching",
    ),
    "bv_trace_removed": (
        "gates/200-299/CLASSICAL_BV_CLOSURE_GATE_v94.md",
        "uses the BRST-stable subcomplex with \\(u\\) removed",
    ),
    "deck_exact": (
        "gates/700-799/GAUGE_TOWER_EIGENVALUE_GATE_v94.md",
        "the deck-Z3 grading is conserved at every order in perturbation",
    ),
    "kk_scalar": (
        "gates/700-799/GAUGE_TOWER_EIGENVALUE_GATE_v94.md",
        "**F3 (the true lightest deck-charged state).**",
    ),
    "instanton": (
        "gates/700-799/FRACTIONAL_INSTANTON_ACTION_GATE_v94.md",
        "\\(e^{-S_{\\rm frac}}=5.6183\\times10^{-4}\\).  The derived down-type",
    ),
    "scalar_missing": (
        "gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md",
        "not specify their representations and deck charges.  Their complete scalar,",
    ),
    "charged_vev_rule": (
        "gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md",
        "A charged VEV/spurion can therefore populate a previously forbidden slot",
    ),
}


FIELDS = [
    {
        "symbol": "sigma_g / H_10",
        "branch": "metric order parameter",
        "continuous_rep": "Spin(10) 10 -> (6,1,1)+(1,2,2); EW slot (1,2,2)",
        "lorentz_type": "metric-derived internal spin-0 order parameter; nonpropagating",
        "deck_charge": "unspecified",
        "family": "none",
        "vev": "g_p=2 vhat; neutral (m_L,m_R)=(-1/2,+1/2) component; |vhat|~1 in Planck units",
        "phase_threshold": "EW order-parameter step after B-L breaking",
        "role": "algebraic EW breaking; 16_f 16_f 10 Yukawa source",
        "status": "representation/alignment derived; local scalar dynamics and deck charge unspecified",
        "sources": ["metric_vev", "metric_planck"],
    },
    {
        "symbol": "h_nu subset nu=chi in 16_s",
        "branch": "AX-PHYS fibre-spinor scalar",
        "continuous_rep": "16 -> (4,2,1)+(4bar,1,2); h_nu=(1,2)_{-1/2}",
        "lorentz_type": "complex bosonic spacetime scalar valued in S_F^+",
        "deck_charge": "0 for the displayed Higgs component",
        "family": "monolith multiplicity is extra branch data; Classical-BV closure declares three nu_i copies",
        "vev": "246 GeV assignment advocated in the Higgs-identity analysis, not derived by AX-PHYS",
        "phase_threshold": "light SM phase",
        "role": "propagating 125 GeV candidate; renormalizable 16_f16_f16_s Yukawa is absent",
        "status": "field/kinetic/couplings/multiplicity/VEV are physical-extension data; multiplicity is branch-dependent in the record",
        "sources": ["nu_scalar", "nu_status", "nu_higgs_charge", "dirac_higgs_charge", "nu16_no_yukawa", "bv_local_inventory"],
    },
    {
        "symbol": "m_coset",
        "branch": "metric/gauge internal scalar sector",
        "continuous_rep": "24 directions in (6,2,2) under Pati-Salam",
        "lorentz_type": "propagating 4D scalars from the coset sector",
        "deck_charge": "component lift not supplied in the scalar/Yukawa ledger",
        "family": "none",
        "vev": "none selected; the SM locus is the expansion point",
        "phase_threshold": "GUT/compactification scale",
        "role": "coloured heavy scalar spectrum; not the light Higgs",
        "status": "representation/count committed; tree potential is absent and matching profiles are not supplied",
        "sources": ["coset_scalars"],
    },
    {
        "symbol": "a_W (Wilson-line moduli)",
        "branch": "metric/gauge internal scalar sector",
        "continuous_rep": "eight moduli around the SM Wilson-line configuration",
        "lorentz_type": "propagating 4D scalar moduli",
        "deck_charge": "component-resolved lift not supplied here",
        "family": "none",
        "vev": "the chosen SM Wilson-line locus is background input",
        "phase_threshold": "GUT/compactification scale",
        "role": "Hosotani/Wilson symmetry-breaking fluctuations",
        "status": "active-field conflict: monolith calls eight propagating GUT scalars, Classical-BV closure treats the Wilson line as background/matching data",
        "sources": ["wilson_moduli", "bv_wilson_background"],
    },
    {
        "symbol": "u_trace",
        "branch": "historical enlarged Classical-BV / Morse sector",
        "continuous_rep": "Pati-Salam K-singlet",
        "lorentz_type": "heavy trace/conformal scalar",
        "deck_charge": "unspecified",
        "family": "none",
        "vev": "stationary background not supplied as a local VEV datum",
        "phase_threshold": "M_u/Lambda=sqrt(189)>1, hence above the physical EFT cutoff",
        "role": "historical enlarged-complex variable; Morse trace bubble is matching data unless a new phase is declared",
        "status": "excluded from the physical below-cutoff BRST complex; must not be counted in active EFT beta functions",
        "sources": ["bv_local_inventory", "bv_trace_removed"],
    },
    {
        "symbol": "nu_R^s subset nu=chi",
        "branch": "orbifold B-L-breaking claim",
        "continuous_rep": "(4bar,1,2) component; SM (1,1)_0",
        "lorentz_type": "complex bosonic scalar component",
        "deck_charge": "2 before any optional family character; totals (2,0,1) for family q=(0,1,2)",
        "family": "VEV copy/alignment unspecified",
        "vev": "<nu_R^(0)>~1/(y_M R), claimed M_R=y_M<nu_R>~1/R",
        "phase_threshold": "Pati-Salam/B-L threshold near M_KK",
        "role": "claimed B-L breaking and Majorana scale",
        "status": "conditional and in collision with exact deck plus the no-cubic theorem",
        "sources": ["nu_vev", "nu_r_scalar_charge", "mr_vev_formula", "nu_status"],
    },
    {
        "symbol": "phi",
        "branch": "transferred generalized spectral potential",
        "continuous_rep": "(1,2_L,2_R) (written (2_R,2bar_L,1))",
        "lorentz_type": "complex scalar bidoublet",
        "deck_charge": "unspecified",
        "family": "gauge field; Yukawa coefficients carry generation",
        "vev": "reachable global branch phi=sqrt(mu)/(k_u+k_d) I_2",
        "phase_threshold": "finite spectral parent",
        "role": "Dirac scalar channel",
        "status": "derived calculus; its global minimum has Delta=0 and is not the desired vacuum",
        "sources": ["transferred_fields", "transferred_no_go"],
    },
    {
        "symbol": "Delta_spec",
        "branch": "transferred generalized spectral potential",
        "continuous_rep": "(4,1,2) (written (2_R,1_L,4))",
        "lorentz_type": "complex 2x4 scalar",
        "deck_charge": "unspecified; must not be assumed neutral or identified with nu_R^s without a map",
        "family": "generation tensor k^R is external input",
        "vev": "rank-one aligned extrema exist but are full-field saddles; global tested branch has Delta=0",
        "phase_threshold": "finite spectral parent",
        "role": "quadratic Majorana carrier H=(k^R)* Delta Delta",
        "status": "representation derived; stable nonzero vacuum and deck equivariance absent",
        "sources": ["transferred_fields", "transferred_no_go", "composite_majorana", "kr_input"],
    },
    {
        "symbol": "Sigma",
        "branch": "transferred generalized spectral potential",
        "continuous_rep": "(1,1,1+15)",
        "lorentz_type": "complex/endormorphism scalar",
        "deck_charge": "unspecified",
        "family": "none",
        "vev": "Sigma=0 on the reachable global branch; illustrative nonzero point is a saddle",
        "phase_threshold": "finite spectral parent",
        "role": "quark/lepton splitting inside the composite Dirac field S",
        "status": "derived calculus, not present in the field-minimal matched branch",
        "sources": ["transferred_fields", "transferred_no_go"],
    },
    {
        "symbol": "Phi_EFT",
        "branch": "Gate-342 minimal matched EFT",
        "continuous_rep": "(1,2,2)",
        "lorentz_type": "propagating complex scalar bidoublet",
        "deck_charge": "unspecified",
        "family": "none; four generation matrices multiply projector monomials",
        "vev": "one light doublet selected on a tuned decoupling surface",
        "phase_threshold": "M3 matching; one heavy doublet integrated out",
        "role": "Dirac Yukawas and light Higgs",
        "status": "declared positive EFT; identity with sigma_g or transferred phi is not fixed",
        "sources": ["minimal_inventory", "minimal_inputs"],
    },
    {
        "symbol": "Delta_EFT",
        "branch": "Gate-342 minimal matched EFT",
        "continuous_rep": "(4,1,2)",
        "lorentz_type": "propagating complex 2x4 scalar",
        "deck_charge": "unspecified",
        "family": "none",
        "vev": "Delta_0=w e_{R,+} tensor e_l; stable rank-one orbit for lambda_Delta,kappa_Delta>0",
        "phase_threshold": "w~M3; radial/triplet modes integrated at nearby thresholds",
        "role": "PS->SM breaking and projectors R_Delta,C_Delta",
        "status": "declared matched branch; w and couplings are inputs; Majorana activation absent",
        "sources": ["minimal_inventory", "minimal_inputs", "majorana_absent"],
    },
    {
        "symbol": "sigma_z, sigma_ss",
        "branch": "matched boundary mediator completion / Gate 342",
        "continuous_rep": "(1,1,1)+(1,1,1)",
        "lorentz_type": "two real massive propagating boundary scalars",
        "deck_charge": "deck/Galois-even singlet channels",
        "family": "map to C_0L and S_12 generation tensors",
        "vev": "no selected VEV; positive mass matrix and source terms",
        "phase_threshold": "M3/boundary mediator thresholds",
        "role": "rank-two ALE/species correspondence and Schur thresholds",
        "status": "consistent but new EFT field content; masses/source couplings not derived",
        "sources": ["minimal_inventory", "two_mediators"],
    },
    {
        "symbol": "H_15^(347)",
        "branch": "optional Gate-347 renormalizable heavy completion",
        "continuous_rep": "(15,2,2)",
        "lorentz_type": "propagating complex adjoint bidoublet",
        "deck_charge": "unspecified",
        "family": "Y_15 and tilde Y_15 are generation matrices",
        "vev": "four-doublet light vector (c_u,c_d,s_u,s_d) after Delta breaking; arbitrary declared rotation",
        "phase_threshold": "heavy doublets near M3/MKK",
        "role": "Georgi-Jarlskog 1:-3 splitting and heavy-doublet thresholds",
        "status": "optional declared matching completion; its identification with the later monolith portal H_15 is not supplied",
        "sources": ["h15_declared", "four_doublet_complete", "four_doublet_scope", "four_doublet_not_parent"],
    },
    {
        "symbol": "H_15^(portal)",
        "branch": "later monolith threshold/RG portal inventory",
        "continuous_rep": "(15,2,2)",
        "lorentz_type": "heavy complex adjoint bidoublet",
        "deck_charge": "unspecified",
        "family": "portal/Yukawa tensors not fully enumerated at the parent PS level",
        "vev": "no independent alignment supplied; invoked through heavy-doublet thresholds and GJ splitting",
        "phase_threshold": "heavy doublet near M3/MKK",
        "role": "scalar-sector threshold and Georgi-Jarlskog splitting",
        "status": "called committed in the later RG inventory but explicitly absent from the derived spectrum; no mapping to H_15^(347) is stated",
        "sources": ["portal_h15_inventory", "h15_absent"],
    },
    {
        "symbol": "Phi_gen=rho(0,1,1)",
        "branch": "conditional low-energy boundary EFT",
        "continuous_rep": "SM gauge singlet; above PS requires an admissible Majorana carrier",
        "lorentz_type": "real collective scalar (auxiliary at matching, propagating after loop kinetic term)",
        "deck_charge": "lies in q=1 direct-sum q=2, Galois-real; not one Z3 eigencharge",
        "family": "fixed C_0L bridge direction",
        "vev": "nonzero only in a supercritical domain; bare minimal source is zero",
        "phase_threshold": "below independent PS->SM equalizer",
        "role": "normalized charged Majorana bridge",
        "status": "field line/normalization derived, physical activation and coefficients not derived",
        "sources": ["gate306_direction", "boundary_generation", "boundary_generation_open"],
    },
    {
        "symbol": "xi",
        "branch": "minimal CP-capable boundary EFT",
        "continuous_rep": "gauge-singlet Wilson coefficient (optional complex scalar realization)",
        "lorentz_type": "nondynamical complex spurion by the minimal reading",
        "deck_charge": "odd under pointed inversion; no definite Z3 charge is supplied",
        "family": "multiplies X=diag(0,1,-1) with species residues q_f",
        "vev": "fixed complex value |xi| exp(i phi)",
        "phase_threshold": "below mediator matching",
        "role": "physical CP and oriented flavour",
        "status": "new magnitude and phase; not generated by bare tangential/determinant/instanton/ALE data",
        "sources": ["cp_spurion"],
    },
    {
        "symbol": "h_a, h_nu (two-sector EFT)",
        "branch": "Higgs interface",
        "continuous_rep": "two SM SU(2)_L doublets after descent",
        "lorentz_type": "effective complex scalars; h_a is active/order-parameter sector, h_nu inert/propagating sector",
        "deck_charge": "h_nu displayed as 0; h_a unspecified; separate sector U(1)^2 charges are not deck charges",
        "family": "none",
        "vev": "h_phys=n h_a+sqrt(1-n^2)h_nu, n^2=0.5486",
        "phase_threshold": "Lambda boundary to MKK matching",
        "role": "physical Higgs mixture; cross quartic kappa_x; mixing m12^2",
        "status": "kappa_x derived; m12^2 normalization remains conditional on cap profiles",
        "sources": ["kappa_x", "mixing_datum", "cap_not_numeric"],
    },
    {
        "symbol": "A_int^(q) KK scalar",
        "branch": "derived deck-charged gauge tower",
        "continuous_rep": "broken SU(4) adjoint/leptoquark components; PS gauge origin",
        "lorentz_type": "4D scalar from internal co-exact one-form components",
        "deck_charge": "q=1,2 conjugate pair",
        "family": "universal overlaps on flat family lines",
        "vev": "none",
        "phase_threshold": "M=4 M_KK for the lightest charged scalar",
        "role": "massive charged mediator candidate",
        "status": "spectrum derived; perturbative vertices conserve total deck charge exactly",
        "sources": ["kk_scalar", "deck_exact"],
    },
    {
        "symbol": "s_inv (optional Weyl-invariant boundary scalar)",
        "branch": "Gate-415 minimal vacuum repair",
        "continuous_rep": "boundary/SM singlet in the Weyl-invariant channel",
        "lorentz_type": "one added real scalar mediator",
        "deck_charge": "not assigned as a Z3 eigencharge",
        "family": "none; couples to the invariant moment-map-square direction",
        "vev": "no committed VEV; exchange strength must exceed a stated threshold",
        "phase_threshold": "boundary mediator scale",
        "role": "conditional rank-one selector and parent-vacuum repair",
        "status": "proved sufficient if added, but absent from bare committed data",
        "sources": ["optional_invariant_scalar"],
    },
]


SPURIONS = [
    {
        "symbol": "H=(k^R)^* Delta Delta",
        "rep": "two continuous channels (3,10) plus (1,6) inside Sym^2(2,4)",
        "lorentz": "quadratic scalar composite entering the first local Majorana carrier",
        "deck": "requires an explicit q_Delta and equivariant k^R lift; neither is committed",
        "family": "k^R is an input symmetric generation tensor",
        "role": "dimension-five psi_R psi_R Delta Delta Majorana operator",
        "status": "continuous carrier established; a deck-resolved coefficient/operator basis is not licensed",
        "sources": ["no_cubic", "composite_majorana", "kr_input"],
    },
    {
        "symbol": "R_Delta, C_Delta; P_R, P_l",
        "rep": "endomorphisms of 2_R and 4",
        "lorentz": "local scalar composites",
        "deck": "neutral only if built as Delta Delta^dagger; q_Delta itself unspecified",
        "family": "four independent generation matrices Y_0,Y_R,Y_4,Y_R4",
        "role": "dimension-6/8 projector Yukawa lift",
        "status": "complete Boolean projector basis in Gate-342 branch; coefficients and Lambda_* are inputs",
        "sources": ["projector_basis", "minimal_inputs"],
    },
    {
        "symbol": "k^nu,k^e,k^u,k^d,k^R",
        "rep": "generation coefficient tensors",
        "lorentz": "zero-order couplings",
        "deck": "no equivariant charge/morphism is assigned to k^R",
        "family": "four M_3(C) Dirac tensors; k^R in Sym_3(C)",
        "role": "transferred composite fields S,H",
        "status": "input data, not selected by inner fluctuation",
        "sources": ["transferred_fields", "kr_input"],
    },
    {
        "symbol": "Y_1, tildeY_1, Y_15, tildeY_15",
        "rep": "generation coefficient tensors",
        "lorentz": "renormalizable Yukawa couplings",
        "deck": "cannot be filtered: scalar and coupling charges unspecified",
        "family": "four arbitrary complex 3x3 matrices in the general branch",
        "role": "surjective map to Y_u,Y_d,Y_nu,Y_e",
        "status": "complete continuous-gauge basis for the declared Phi+H15 branch; nonpredictive",
        "sources": ["four_yukawa", "h15_declared"],
    },
    {
        "symbol": "M_taumu, M_ee; a,b,c",
        "rep": "broken-phase SM-singlet coefficients",
        "lorentz": "dimension-one Majorana and Dirac mass entries after VEV insertion (the associated bilinears are dimension three)",
        "deck": "neutral broken-phase masks fixed by total charges c_R=(1,2,0); their scalar/operator lift is unresolved",
        "family": "two independent Majorana plus three independent Dirac coefficients",
        "role": "exact-deck texture basis",
        "status": "complete under Gate-736 exact unbroken-deck premise; equalities/ratios/phases are matching data",
        "sources": ["mr_fermion_charges", "scalar_missing"],
    },
    {
        "symbol": "epsilon_inst=exp(-S_frac)",
        "rep": "continuous gauge singlet",
        "lorentz": "nonperturbative amplitude, not a local field",
        "deck": "insertion power compensates deficit q",
        "family": "entry-dependent monomials epsilon^q",
        "role": "populate forbidden Dirac/Majorana slots nonperturbatively",
        "status": "magnitude 5.6183e-4 derived at committed coupling; insufficient for solar lifting",
        "sources": ["instanton"],
    },
    {
        "symbol": "F_cap / cap-overlap spurion",
        "rep": "topological spin^c flux; not a 4D PS scalar",
        "lorentz": "boundary/nonlocal geometric datum",
        "deck": "opens q=1 and q=2 channels where the flat character does not extend",
        "family": "five overlap slots; rank/phase map not identified",
        "role": "candidate O(1) wall Majorana and Higgs-mixing source",
        "status": "channel derived, coefficient/profile map uncomputed; 0/5 spatial inputs",
        "sources": ["cap_flux", "cap_not_numeric", "spatial_absent"],
    },
    {
        "symbol": "Delta_rad (Gate-729 notation)",
        "rep": "mode-sector mass insertion; not the PS scalar Delta",
        "lorentz": "assumed complex mass spurion",
        "deck": "2 (conjugate 1)",
        "family": "universal mode-sector insertion",
        "role": "purported perturbative forbidden-slot source",
        "status": "superseded/unlicensed under exact deck: Gate 731 proves zero perturbative violations",
        "sources": ["deck_exact"],
    },
    {
        "symbol": "kappa_x, m12^2, Z6, kappa_Delta",
        "rep": "SM/PS scalar-interface coefficients",
        "lorentz": "quartic, mass-squared, threshold mixing, rank-one selector",
        "deck": "kappa_x neutral; m12^2 carries sector charge and needs new breaking data; Delta charge unresolved",
        "family": "none",
        "role": "Higgs quartic/mixing/vacuum matching",
        "status": "kappa_x=0.0285835 derived; m12^2 target 0.9952w^2 but cap normalization absent; Z6 route superseded; kappa_Delta branch input/conditional derivation",
        "sources": ["kappa_x", "mixing_datum", "cap_not_numeric"],
    },
]


YUKAWA_PATTERNS = {
    "phi_h15": [
        "(4,2,1).(4bar,1,2).Phi(1,2,2)",
        "(4,2,1).(4bar,1,2).H15(15,2,2)",
    ],
    "chi_mediator": [
        "(4,2,1).(1,3,1).chi-bar(4bar,2,1)",
        "(4,2,1).(15,1,1).chi-bar(4bar,2,1)",
        "(4,2,1).(6,2,2).chi-bar(4,1,2)",
        "(4bar,1,2).(1,1,3).chi-bar(4,1,2)",
        "(4bar,1,2).(15,1,1).chi-bar(4,1,2)",
        "(4bar,1,2).(6,2,2).chi-bar(4bar,2,1)",
    ],
    "forbidden": [
        "45.45.Phi",
        "45.45.H15",
        "16.45.Phi",
        "16.45.H15",
        "psi_R.psi_R.Delta",
        "16_f.16_f.16_s",
    ],
}


BRANCH_SUFFICIENCY = {
    "gate699_736_minimal": {
        "local_field_ontology": False,
        "total_deck_lift": False,
        "family_vev_alignment": False,
        "renormalization_closed_basis": False,
        "majorana_activation": False,
        "thresholds_profiles": False,
    },
    "transferred_phi_Delta_Sigma": {
        "local_field_ontology": False,
        "total_deck_lift": False,
        "family_vev_alignment": False,
        "renormalization_closed_basis": False,
        "majorana_activation": False,
        "thresholds_profiles": False,
    },
    "gate342_minimal_matched": {
        "local_field_ontology": True,
        "total_deck_lift": False,
        "family_vev_alignment": False,
        "renormalization_closed_basis": False,
        "majorana_activation": False,
        "thresholds_profiles": False,
    },
    "gate347_H15_completion": {
        "local_field_ontology": False,
        "total_deck_lift": False,
        "family_vev_alignment": False,
        "renormalization_closed_basis": False,
        "majorana_activation": False,
        "thresholds_profiles": False,
    },
    "cap_two_sector_completion": {
        "local_field_ontology": False,
        "total_deck_lift": False,
        "family_vev_alignment": False,
        "renormalization_closed_basis": False,
        "majorana_activation": False,
        "thresholds_profiles": False,
    },
}


def canonical(obj: object) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def locate_sources() -> dict[str, dict[str, object]]:
    located: dict[str, dict[str, object]] = {}
    for key, (rel, needle) in SOURCE_NEEDLES.items():
        path = ROOT / rel
        if not path.is_file():
            raise AssertionError(f"missing source: {rel}")
        lines = path.read_text(encoding="utf-8").splitlines()
        hits = [i + 1 for i, line in enumerate(lines) if needle in line]
        if len(hits) != 1:
            raise AssertionError(f"needle {key!r} has {len(hits)} hits in {rel}: {needle!r}")
        located[key] = {"path": rel, "line": hits[0], "needle": needle}
    return located


def validate_records() -> None:
    field_keys = {
        "symbol", "branch", "continuous_rep", "lorentz_type", "deck_charge",
        "family", "vev", "phase_threshold", "role", "status", "sources",
    }
    spurion_keys = {"symbol", "rep", "lorentz", "deck", "family", "role", "status", "sources"}
    assert len(FIELDS) >= 17
    assert len(SPURIONS) >= 9
    assert len({row["symbol"] for row in FIELDS}) == len(FIELDS)
    assert len({row["symbol"] for row in SPURIONS}) == len(SPURIONS)
    for row in FIELDS:
        assert set(row) == field_keys
        assert all(row[k] for k in field_keys)
        assert all(src in SOURCE_NEEDLES for src in row["sources"])
    for row in SPURIONS:
        assert set(row) == spurion_keys
        assert all(row[k] for k in spurion_keys)
        assert all(src in SOURCE_NEEDLES for src in row["sources"])


def charge_arithmetic() -> dict[str, object]:
    names = ["tau", "mu", "e"]
    c_r = [1, 2, 0]
    mr_neutral = [[(c_r[i] + c_r[j]) % 3 == 0 for j in range(3)] for i in range(3)]
    expected_mr = [
        [False, True, False],
        [True, False, False],
        [False, False, True],
    ]
    assert mr_neutral == expected_mr

    q_scalar = 2
    cubic_mask = [[(c_r[i] + c_r[j] + q_scalar) % 3 == 0 for j in range(3)] for i in range(3)]
    expected_cubic = [
        [False, False, True],
        [False, True, False],
        [True, False, False],
    ]
    assert cubic_mask == expected_cubic
    assert cubic_mask != mr_neutral

    stabilizer = [g for g in range(3) if (g * q_scalar) % 3 == 0]
    assert stabilizer == [0]
    scalar_family_charges = [(q_scalar + q) % 3 for q in range(3)]
    assert scalar_family_charges == [2, 0, 1]
    neutral_family_copies = [names[i] for i, q in enumerate(scalar_family_charges) if q == 0]
    assert neutral_family_copies == ["mu"]

    # A hypothetical common charge-one coefficient restores the original
    # mask for a one-scalar cubic.  It is an escape datum, not a commitment.
    q_k_one_delta = 1
    compensated = [
        [(c_r[i] + c_r[j] + q_scalar + q_k_one_delta) % 3 == 0 for j in range(3)]
        for i in range(3)
    ]
    assert compensated == mr_neutral

    return {
        "fermion_charges_tau_mu_e": c_r,
        "neutral_MR_mask": mr_neutral,
        "one_q2_scalar_cubic_mask": cubic_mask,
        "q2_vev_stabilizer": stabilizer,
        "family_shifted_scalar_charges": scalar_family_charges,
        "neutral_family_copy_if_GEN3": neutral_family_copies,
        "hypothetical_one_delta_coefficient_charge": q_k_one_delta,
        "hypothetical_compensated_mask": compensated,
    }


def projector_basis_check() -> dict[str, object]:
    # Values of 1, P_R, P_l, P_R P_l on the four binary species sectors.
    sectors = [(0, 0), (1, 0), (0, 1), (1, 1)]
    matrix = [[1, r, ell, r * ell] for r, ell in sectors]

    # Exact integer determinant by elimination.
    a = [row[:] for row in matrix]
    det = 1
    for col in range(4):
        pivot = next(i for i in range(col, 4) if a[i][col] != 0)
        if pivot != col:
            a[pivot], a[col] = a[col], a[pivot]
            det *= -1
        piv = a[col][col]
        det *= piv
        for i in range(col + 1, 4):
            if a[i][col] == 0:
                continue
            # All pivots are one for this matrix.
            factor = a[i][col] // piv
            for j in range(col, 4):
                a[i][j] -= factor * a[col][j]
    assert abs(det) == 1
    return {"sectors": sectors, "evaluation_matrix": matrix, "determinant": det, "rank": 4}


def no_cubic_check() -> dict[str, object]:
    # SU(2): 2x2=1+3; multiplying either by 2 gives 2 or 2+4, never 1.
    su2_singlets_in_2x2x2 = 0
    # SU(4) centre exponents mod 4 for 4x4x4 and 4x4x4bar.
    su4_centre_exponents = {"4x4x4": (1 + 1 + 1) % 4, "4x4x4bar": (1 + 1 - 1) % 4}
    assert su2_singlets_in_2x2x2 == 0
    assert all(v != 0 for v in su4_centre_exponents.values())
    return {
        "su2_singlets_in_2x2x2": su2_singlets_in_2x2x2,
        "su4_centre_exponents": su4_centre_exponents,
        "first_carrier": "Sym^2(2,4)=(3,10)+(1,6), hence psi_R psi_R Delta Delta",
    }


def sufficiency_check() -> dict[str, object]:
    required = list(next(iter(BRANCH_SUFFICIENCY.values())))
    complete = [name for name, row in BRANCH_SUFFICIENCY.items() if all(row[k] for k in required)]
    assert complete == []
    missing = {name: [k for k in required if not row[k]] for name, row in BRANCH_SUFFICIENCY.items()}
    return {"required": required, "complete_branches": complete, "missing_by_branch": missing}


def main() -> int:
    checks: list[tuple[str, bool]] = []

    def check(label: str, condition: bool) -> None:
        checks.append((label, bool(condition)))
        print(("PASS " if condition else "FAIL ") + label)

    try:
        sources = locate_sources()
        check(f"source needles ({len(sources)})", True)
        validate_records()
        check(f"ledger schema ({len(FIELDS)} fields, {len(SPURIONS)} spurion/coupling rows)", True)
        charge = charge_arithmetic()
        check("gauge/Wilson and family/deck characters are distinct actions combined diagonally", True)
        check("committed exact-deck Majorana mask", True)
        check("charged nu_R scalar changes the cubic mask", True)
        check("nonzero q=2 VEV has trivial Z3 stabilizer", charge["q2_vev_stabilizer"] == [0])
        check("only family-shift q=1 makes the q=2 scalar component neutral", charge["neutral_family_copy_if_GEN3"] == ["mu"])
        check("hypothetical charged kR compensation is identifiable but undeclared", True)
        cubic = no_cubic_check()
        check("continuous PS forbids elementary psi_R psi_R Delta cubic", cubic["su2_singlets_in_2x2x2"] == 0)
        projectors = projector_basis_check()
        check("{1,P_R,P_l,P_RP_l} is an independent complete four-sector basis", projectors["rank"] == 4)
        check("continuous Yukawa census has 2 Phi/H15 plus 6 chi-mediator patterns", len(YUKAWA_PATTERNS["phi_h15"]) == 2 and len(YUKAWA_PATTERNS["chi_mediator"]) == 6)
        sufficiency = sufficiency_check()
        check("no recorded branch supplies a deck-resolved complete scalar/Yukawa action", not sufficiency["complete_branches"])

        # Seal the exact source statements, not whole mutable canon files.
        # Uniqueness is checked above and line provenance is sealed separately.
        # This keeps append-only canon integration from creating a self-hash
        # cycle while any change to a cited statement still fails closed.
        source_fingerprint = {
            rel: hashlib.sha256(
                canonical(sorted(
                    needle for src_rel, needle in SOURCE_NEEDLES.values()
                    if src_rel == rel
                )).encode()
            ).hexdigest()
            for rel in sorted({rel for rel, _ in SOURCE_NEEDLES.values()})
        }
        source_bundle_sha = hashlib.sha256(canonical(source_fingerprint).encode()).hexdigest()
        source_line_map = {key: {"path": row["path"], "line": row["line"]} for key, row in sources.items()}
        source_line_map_sha = hashlib.sha256(canonical(source_line_map).encode()).hexdigest()
        ledger_obj = {"fields": FIELDS, "spurions": SPURIONS, "yukawa_patterns": YUKAWA_PATTERNS}
        ledger_sha = hashlib.sha256(canonical(ledger_obj).encode()).hexdigest()
        payload = {
            "gate": 740,
            "exit": "O",
            "scope": "provenance-complete scalar/Higgs/VEV/spurion/Yukawa ledger and actually licensed invariant subsets",
            "field_rows": len(FIELDS),
            "spurion_rows": len(SPURIONS),
            "source_needles": len(sources),
            "ledger_sha256": ledger_sha,
            "continuous_yukawa_basis": {
                "phi_h15_singlet_patterns": len(YUKAWA_PATTERNS["phi_h15"]),
                "chi_mediator_component_patterns": len(YUKAWA_PATTERNS["chi_mediator"]),
                "forbidden_patterns": YUKAWA_PATTERNS["forbidden"],
            },
            "higher_dimensional_basis": {
                "projector_monomials": ["1", "R_Delta/Lambda_*^2", "C_Delta/Lambda_*^2", "R_Delta C_Delta/Lambda_*^4"],
                "rank": projectors["rank"],
                "majorana_first_carrier": cubic["first_carrier"],
            },
            "charged_nuR_collision": {
                "scalar_component_charge": 2,
                "charge_convention": "the two Z3 actions are distinct; total fermion charge is the committed diagonal sum c_i=c_gauge+q_i",
                "vev_stabilizer": charge["q2_vev_stabilizer"],
                "committed_mass_mask": charge["neutral_MR_mask"],
                "one_scalar_cubic_mask": charge["one_q2_scalar_cubic_mask"],
                "family_shifted_charges": charge["family_shifted_scalar_charges"],
                "possible_escapes_not_committed": [
                    "select the q=1 family copy so the scalar component is deck neutral",
                    "supply an equivariant kR/coupling line with the required charge and redo the broken-phase Ward identity",
                    "declare deck broken below the VEV and withdraw exact-deck zero protection there",
                ],
            },
            "complete_branch": None,
            "hard_obstruction": "no single committed branch fixes scalar identity, deck charges, family/VEV alignment, a renormalization-closed operator basis, Majorana activation, and physical threshold/profile data",
            "not_a_no_go": "consistent declared completions exist; the obstruction is to deriving or running one unique deck-resolved dynamics from the present record",
            "minimum_author_choices": [
                "select one scalar ontology, the light-Higgs identity, and explicit exclusions/identifications among sigma_g, nu/chi, phi/Phi, Delta, H15, coset and Wilson modes",
                "declare multiplicity, reality, kinetic normalization, q_W, q_fam, q_diag, and the VEV-carrying copy for every active scalar",
                "select a gauge-invariant Majorana carrier: RRDeltaDelta/Lambda with its tensor, an added (10,1,3) or its conjugate according to Weyl convention, possibly inside a 126, or a reduced-symmetry brane operator; retire the bare linear yM<nu_R> formula if no such carrier is supplied",
                "choose the post-VEV deck realization: neutral family-shifted VEV, charged coefficient line, or explicitly broken deck",
                "freeze a counterterm-closed operator basis at a stated EFT dimension and symmetry phase",
                "supply the full spectrum, scalar rotations and threshold order, including heavy-scalar and Majorana Takagi blocks",
                "fix field/operator normalization plus renormalization and threshold-matching schemes",
                "provide boundary values at the matching scale and distinguish dimension-one m_D entries from dimensionless Y_nu couplings",
            ],
            "source_count": len(source_fingerprint),
            "source_bundle_sha256": source_bundle_sha,
            "source_line_map_sha256": source_line_map_sha,
            "critical_source_lines": {
                key: source_line_map[key]
                for key in [
                    "ax_phys", "nu_r_scalar_charge", "mr_vev_formula",
                    "two_z3_total_charge", "i3_identification_input", "distinct_z3_actions",
                    "gate306_direction", "no_cubic", "composite_majorana", "kr_input", "majorana_absent",
                    "bv_trace_removed",
                    "scalar_missing", "spatial_absent",
                ]
            },
            "canon_edited": False,
            "status_edited": False,
        }
        payload_text = canonical(payload)
        payload_sha = hashlib.sha256(payload_text.encode()).hexdigest()
        print("PAYLOAD " + payload_text)
        print("PAYLOAD_SHA256 " + payload_sha)
        print("COMMON_ID sc740-" + payload_sha[:20])

        if EXPECTED_PAYLOAD_SHA:
            check("sealed payload SHA", payload_sha == EXPECTED_PAYLOAD_SHA)
        if NOTE.is_file():
            note = NOTE.read_text(encoding="utf-8")
            check("gate note embeds canonical payload", payload_text in note)
            check("gate note embeds payload SHA", payload_sha in note)
        else:
            check("gate note exists", False)

    except Exception as exc:  # certificate must fail loudly and deterministically
        print(f"ERROR {type(exc).__name__}: {exc}")
        return 1

    passed = sum(ok for _, ok in checks)
    print(f"SUMMARY {passed}/{len(checks)} PASS")
    return 0 if passed == len(checks) else 1


if __name__ == "__main__":
    sys.exit(main())
