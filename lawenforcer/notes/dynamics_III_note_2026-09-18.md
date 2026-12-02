# Joint field-content, action and vacuum test — 2026-09-18

Continuation authorised by “tackle the field content, full action and vacuum together next”. Research only in this workplan; no canon, gates, paper/ or predictions-ledger edits, no numbered gate. Historical outputs remain intact. No archive/, _archive/ or tmp/ reads. No subagents. Scripts run foreground from scripts/, UTF-8 and unbuffered, full outputs and intermediate matrices in results/.

## FROZEN BLOCK — model and decision tests

Scope: a classical Lorentzian effective model on a four-dimensional spin spacetime, with gauge Lie algebra su(4)+su(2)_L+su(2)_R. Global gauge-group quotients and quantum completion are not settled here. Independent fields are a complex bidoublet phi (2x2, 8 real) and a complex symmetric H (8x8, 72 real), transforming as H -> (U4 tensor UR) H (U4 tensor UR)^T. Use the upper-block convention H=(10,1,3)+(6,1,1), not a rank-one restriction on fluctuating fields. Three fermion families are a declared input. No new observer field: the proposed action depends on the finite representation and spacetime metric, not explicitly on a framed observer. This is an effective-model choice, not proof of a metric-only origin or observer-independence of the original construction.

Define G=HH†, t=Tr G, q=Tr G², P=phi†phi, R=Tr_colour G, and S_{Ia,Jb}=(H_{Ia,Jb}-H_{Ib,Ja})/2 (the colour-antisymmetric/weak-antisymmetric component). Delta=H-S.

D1 PASS/FAIL, expected PASS: certify the dimensions and orthogonal Delta/S decomposition (60+12 real), scalar gauge covariance and finite-menu embedding. In canonical particle/J-particle coordinates, D_E has colour-universal weak Dirac block and symmetric right-handed off-diagonal H; D_L=chi_- D_E. Prove the full minimally coupled Grassmann J-bilinear is gauge/Lorentz invariant and give covariant derivatives and all classical action terms. Check infinitesimal gauge identities on all 21 generators; state kinetic normalisations, field dimensions, family choices and effective-theory limitations.

D2 INFORMATIVE: independently derive and exactly verify Tr D_E²=16 Tr P+2t and Tr D_E⁴=16 Tr P²+8 Tr(PR)+2q for this one-family normalisation. Quantify the strict potential V_sp=c4 Tr D_E⁴-c2 Tr D_E², c2,c4>0. The physical success criterion is a non-tachyonic SM-preserving high-scale H vacuum. Expected FAIL: at phi=0,H=w ell ell^T,w²=c2/(2c4), the H Hessian should have 56 negative,15 zero,1 positive directions. Distinguish gauge zeros from accidental flat directions and verify the gauge stabiliser. This is a definite model/domain, not a universal no-go for all spectral constructions.

D3 PASS/FAIL, expected PASS for an explicitly NEW potential, not a spectral derivation: construct
V_new=lambda_H(t-w²)²+kappa(t²-q)+eta ||S||²
      +rho ||P-a I2-b R||²+lambda_d |det(phi)-d|²,
with lambda_H,kappa,eta,rho,lambda_d>0, w>0, u>v>0, a=v², b=(u²-v²)/w², d=uv. eta has mass dimension two; other quartic coefficients dimensionless. Show every term is nonnegative, all minima are gauge-equivalent to H0=w(e4 tensor e_up)(e4 tensor e_up)^T, phi0=diag(u,v), up to any explicitly identified discrete ambiguity. Prove the stabiliser Lie algebra is su(3)+u(1)_em at the joint vacuum and su(3)+su(2)_L+u(1)_Y for H alone. No hierarchy or mass prediction: w,u,v and all coefficients are inputs.

D4 PASS/FAIL, expected PASS: compute the exact full 80-real-coordinate Hessian at w=3,u=2,v=1 and positive coefficients lambda_H=kappa=eta=rho=lambda_d=1, preserving the kinetic Gram matrix. Expected inertia 68 positive,12 zero,0 negative. The entire zero space must equal the 12-dimensional broken gauge orbit, with no extra physical massless scalar. The exact H-only positive-potential Hessian should have rank63 and nine gauge zeros. Save Hessians, Gram matrices, generators, orbit columns and nullspaces. Prove positivity and kernel claims for the whole stated positive-parameter family; the exact point is an independent certificate, not a substitute for that proof. Generalised mass eigenvalues at the point are illustrative, not physical predictions.

D5 INFORMATIVE: audit flavour and consistency of the action. The 80-field renormalisable colour-singlet Dirac sector is expected to impose unwanted quark/lepton equalities. Write this limitation explicitly. Test whether gauge-covariant dimension-six Dirac operators using X_c=Tr_weak(HH†)-(t/4)I4, with independent phi and tilde-phi family matrices, permit independent quark/lepton and up/down mass matrices for u²!=v². This would be an EFT extension with new coefficients, not a derivation or an inner-fluctuation theorem. Check family symmetry of Delta/S Majorana terms and perturbative/Witten gauge-anomaly counts only; no quantum consistency theorem or fit.

D6 PASS/FAIL, expected PASS: issue a self-contained action/model note, full results and summary, explicitly separating strict-spectral failure, classical effective-potential success (if it passes), and outstanding physics. Keep the existing manuscript unchanged in this pass; the new dynamical action is a research proposal with tested theorems. No claim of a complete realistic theory, quantum completion, family count, Higgs-mass prediction, derived gauge connection, Lorentzian spectral action, cosmology or dark matter.

All computations below use this frozen domain. Additional tests require a supplementary frozen block. Scripts: dynamics_model_III.py, dynamics_vacuum_III.py, dynamics_covariance_III.py and delivery helpers. Exact bases/results saved as dynamics_III_*.json/npz and full output logs. A read-only attempt to inspect an assumed legacy file ps_vacuum.py found it absent; the existing potential.py was then read instead. No mathematical computation has yet run in this pass.

(Results follow below; nothing above this line was edited after the run.)

## Results — completed joint test

All mathematical scripts completed on their first runs. Python 3.12.14, SymPy 1.14.0 and NumPy 2.5.3 were used via scripts/_deps and the bundled interpreter. Exact matrix calculations use rational complex entries. The physical spectral-vacuum criterion fails; that failure is not a script defect.

| Frozen item | Result | Printed evidence |
|---|---|---|
| D1 field content/action | PASS for the declared classical truncation | `dynamics_covariance_III.py`: scalar dimensions 8+60+12=80; all 21 gauge-generator tests pass; finite embedding is Hermitian/odd/J-real and Lorentzian partner Krein-self-adjoint. Potential invariant derivatives vanish exactly. Gauge mass Gram rank 12, nullity 9. Covariant action and its operator are fully specified in DYNAMICAL_MODEL_2026-09-18.md. |
| D2 strict spectral potential | INFORMATIVE: physical success criterion FAILS, as expected | `dynamics_covariance_III.py`: trace identity residuals zero (Tr D²=1162, Tr D⁴=116622 at the saved dense point). `dynamics_vacuum_III.py`: H-only Hessian inertia positive/zero/negative=1/15/56 at the desired stationary rank-one vacuum. Coordinate eigenvalues -72x14, -144x42, 0x15, 144x1. |
| D3 new effective potential | PASS, with NEW independent couplings | Written sum-of-nonnegative-terms proof classifies all global minima as one gauge orbit of H=w ell ell^T, phi=diag(u,v). Exact test gives V=0 and verifies the expected Y and Q stabilisers. Applies to strictly positive coefficients, w>0 and u>v>0. This potential is not the old spectral potential. |
| D4 full stability test | PASS | `dynamics_vacuum_III.py`: exact 80x80 Hessian rank68, gauge-orbit rank12, Hessian times orbit=0. Positivity follows from its saved Gram-term decomposition; the kernel proof covers the stated parameter family. Joint inertia68/12/0. H-only positive potential63/9/0. Independent directional polynomial checks12/12. |
| D5 flavour/consistency | INFORMATIVE: minimal renormalisable model remains too restrictive; optional EFT map succeeds algebraically | `dynamics_covariance_III.py`: Mu=Mnu_D and Md=Me in the minimal map; with the specified dimension-six operators, determinant w^4(u²-v²)²/Lambda^4, nonzero in the chosen domain. At w3,u2,v1,Lambda10, determinant729/10000 and exact reconstruction of four arbitrary3x3 target matrices. SU4 cubic anomaly count0, SU2L and SU2R doublet counts12 each. Both Majorana family tensors symmetric. No data fit, loop or EFT-control conclusion. |
| D6 deliverables | PASS, subject to the recorded delivery audit | Standalone model/action/proofs note, results note and plain-language summary created. Existing research manuscript and its PDF remain unchanged; no promotion. |

### Exact field and action construction

The model uses fundamental H in Sym²(C4 tensor C2_R), not a factorized composite restriction on fluctuating fields. Splitting the combined-index symmetric tensor by weak-index exchange gives the orthogonal (10,1,3) and (6,1,1) components. In the canonical basis J exchanges particles and antiparticles with coordinate conjugation. D_E has particle Dirac block Dp, antiparticle conjugate block, upper symmetric right-handed block H and lower H†; D_L=chi_- D_E. The exact covariance script verifies the intertwining for every gauge generator and the Delta/S projections on every real H basis vector.

The action note includes the Einstein term, gauge kinetic terms, positive scalar trace kinetic terms, V_new, and the corrected minimally coupled Weyl Grassmann bilinear. Its family-dependent finite operator is given explicitly, including both phi and tilde-phi Dirac couplings and independent symmetric Delta/S Majorana family matrices. Three families are input. The optional dimension-six operator uses the covariant colour tensor X_c=Tr_weak(HH†)-t I4/4 and two new family matrices. The action is a specified classical truncation, not a complete quantum EFT operator basis. The gauge connections and potential are supplied, not derived from the spacetime metric.

The proposed effective action has no explicit observer or axis field. This avoids leaving an extra dynamical field without an equation, but does not prove observer-independence of the original metric-to-finite-space construction. Its status is stated as an effective-model assumption.

### Spectral failure and analytic reason

At phi=0 the strict potential is 2c4 Tr(HH†)²-2c2 Tr(HH†). The rank-one stationary point has w²=c2/(2c4). A symmetric perturbation supported entirely on the seven-dimensional orthogonal complement of ell contributes -2c2||delta H||² at quadratic order, giving 56 unstable real directions. Equivalently, at fixed t, q is minimised by equal nonzero singular values, not rank one. Nine of the fifteen zero directions are gauge; six are accidental at this saddle. No claim is made that the full bidoublet-plus-H Hessian has only these negative directions, or that this excludes all other spectral field prescriptions.

### Constructive vacuum and all-parameter stability proof

For the proposed V_new, nonnegativity follows from t²-q=2 sum_{i<j} s_i s_j for eigenvalues s_i>=0 of HH†. Vanishing forces nonzero rank-one H. S=0 forces the 4x2 reshaping of its vector to have rank one (Segre). The gauge group maps it to the lepton/up representative. The alignment square fixes phi†phi=diag(u²,v²); the determinant square fixes its remaining overall phase, and SU2L removes its unitary factor. This gives one gauge orbit of global minima. It does not classify global/discrete gauge quotients or thermal phases.

The quadratic form is explicitly a sum of five nonnegative Gram forms, saved individually. The first three restrict delta H to the nine-dimensional fixed-norm Segre gauge orbit. Subtract that gauge variation; the last two restrict delta phi to the three SU2L orbit directions. Hence all twelve zeros are gauge directions and all68 remaining real scalar modes have positive curvature for every strictly positive coefficient in the stated domain, not just at the illustrative point.

At the exact point the canonically normalised squared-mass matrix has 68 positive eigenvalues from approximately0.4861218113 to42.5193414215. Twelve numerical zeros are below1.1e-14. This floating-point diagonalisation checks the exact analytic positivity/rank result; it is not used as proof, and the chosen units/scales are not particle-mass predictions. The kinetic matrix and mass matrix are saved, including the factor of two from Lkin=dq^T G dq.

The H stabiliser is su3+su2L+u1Y; the joint stabiliser is su3+u1Q. The new potential therefore permits a tree-level colour- and charge-preserving vacuum. It does not dynamically predict the symmetry-breaking scales, their hierarchy, the cosmological constant, or the order of thermal transitions. The H-only extremum need not be stationary with phi=0 after restoring the full alignment term.

### Flavour result and its cost

The two colour-singlet bidoublet family matrices permit up/down splitting but impose Mu=Mnu_D and Md=Me at the matching scale. The dimension-six colour tensor takes eigenvalues -w²/4 on quarks and3w²/4 on leptons. Entrywise, the map from Y1,Y2,Z1,Z2 to the four Dirac mass matrices is a4x4 block matrix with determinant w^4(u²-v²)²/Lambda_EFT^4. It is invertible. This proves adjustable flavour freedom, not a prediction or a fit. Suppression by w²/Lambda_EFT² can demand large Wilson coefficients; a controlled parameter point is still required. The target matrices in the certificate are arbitrary exact matrices, not experimental data.

### Relation to existing results and literature

The new scalar potential deliberately changes the rank preference: its H quartic is (lambda_H+kappa)t²-kappa q rather than the strict positive-q trace quartic. Additional alignment, sextet and determinant terms are gauge invariant but independent assumptions. The previous spectral running numbers and scalar mass claims cannot be transferred to it without recalculation.

The primary literature consulted was Chamseddine–Connes–van Suijlekom, arXiv:1507.08161 (separate scalar scenarios), and Karimi, arXiv:1905.04533 (problems with symmetry breaking for the prescribed spectral potential). These are context, not a claimed novelty certification. The derivations above and their exact matrices are independent local calculations.

### Technical record and limitations

There were no mathematical assertion failures or revised frozen predictions. A read-only request for a result JSON while the long covariance script was still running found it not yet created; the script later completed successfully and saved it. Both final process exit codes were zero. All full logs and intermediate matrices are retained. No protected directories, historical outputs, manuscript sources or existing PDF were modified in this pass.

This is a concrete classical effective-model existence result. It does not establish quantum stability, renormalisation closure, a healthy full nonlinear gravitational Hamiltonian, a realistic flavour fit, baryon/flavour bounds, cosmology, or a derivation of the new action from spectral geometry. These limitations are not hidden by the successful vacuum test.


### Delivery audit and helper correction

A document-polish helper initially failed because it used the Windows default cp1252 decoder on the UTF-8 model note (UnicodeDecodeError). No mathematical result or model file was changed by that failed read. `dynamics_delivery_III.py` reran the edit with explicit UTF-8 and clarified that M_nu in the flavour map is the neutrino Dirac matrix. This is a helper defect, not a mathematical failure.

The delivery audit confirms all12 previously hashed manuscript source files and the existing PDF are byte-for-byte unchanged. The two mathematical output logs contain successful completion with no traceback; saved invariants match the declared80-field content, the spectral1/15/56 failure and the new68/12/0 result. D6 PASS. The new standalone notes, scripts and exact results are indexed and hashed in dynamics_III_delivery_manifest.json.
