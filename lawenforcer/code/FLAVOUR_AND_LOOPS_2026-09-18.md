# Flavour reconstruction and finite neutrino corrections — 2026-09-18

The continuation has produced a useful positive result and a sharper account of the remaining obstruction. The finite Standard Model Higgs/Z contribution changes the light-neutrino matrix by about 2.86% at the chosen degenerate heavy-neutrino point. Some continuous flavour rotations also pass the initial simplified meson tests. Those apparent flavour solutions fail an independent muon-conversion test, and a formula audit shows why the simplified meson expressions cannot certify a tuned cancellation. No realistic complete point is claimed.

All criteria were frozen in `RESULTS_2026-09-18_flavour_VII.md`, including two supplementary blocks before their calculations. Scripts and their full foreground UTF-8 logs are retained. This note introduces no new fields, promotes no result and leaves the earlier manuscript unchanged.

## Reconstructing a different physical flavour embedding

Keep Mu=diag(up masses), Md=V_CKM diag(down masses), and the physical neutrino texture of VI. For any unitary down-quark–charged-lepton rotations L,R define

A=V_CKM L,
Me=A D_e R^dagger,
MD=A MD_VI,
MR=MR_VI.

Then A^dagger Me R=D_e and A^dagger MD=MD_VI. The charged masses and chosen neutrino texture are retained in the corresponding physical basis. These changes alter relative quark/lepton embeddings and hence leptoquark couplings; they are not a common unobservable redefinition of every field. The same flavour-EFT inversion gives Y1,Y2,Z1,Z2 for each candidate.

`flavour_permutations_VII.py` enumerates all 36 independent left/right permutations. Twelve make the inherited kaon-width expression vanish, but none passes the full declared meson screen. Twelve pairs meet the coupling screen at each epsilon=.1,.3. The best rate score without enforcing couplings is 790.716170284210 times its relevant ceiling, with a rate-only scale estimate 42422.3909607521 GeV; that point violates the coupling bound. Among coupling-feasible pairs the smallest worst-channel ratio is 77345.6477270449. These statements cover that finite class and the frozen approximate rate prescription only.

`flavour_search_VII.py` next uses twelve starts at each epsilon, arbitrary unitary exponentials, and a fixed penalty for excessive coupling norms. The initial prediction of no accepted endpoint at epsilon=.1 fails: five endpoints meet the stated numerical tests there, and six do at epsilon=.3. The best worst-channel ratios are .295354113541110 and .295354112593522. For example, the former gives BR(Bd->mu tau)=4.13495758957554e-6 while its kaon branching estimate is 1.67401391853100e-23. This is strong cancellation in the inherited prescription, not experimental evidence for the model.

The epsilon=.1 acceptance tolerance is explicitly numerical: the displayed representative has largest norm 3.54490773596269 versus sqrt(4pi)=3.54490770181103, accepted by the frozen relative 1e-6 tolerance. At epsilon=.3 a representative has norm 1.26978202086135. Raising epsilon changes the assumed EFT expansion parameter and has not been accompanied by a higher-dimension convergence proof. None of these choices repairs VI's separately failed Higgs mass-parameter hierarchy diagnostic.

All starting matrices, accepted solver iterates, endpoints, statuses, coefficient matrices and amplitudes are retained in `results/flavour_VII_search_*`. No local minimum or failure to find a point is used as a global theorem.

## Why the meson cancellation does not finish the flavour problem

`conversion_initial_VII.py` evaluates the gold muon-to-electron conversion process on all 24 endpoints, without refitting them. All 11 initial meson-accepted endpoints fail: their conversion/limit ratios lie between 751101699.021427 and 751101699.992560. The independently checked identity alignment has exactly zero conversion, and doubling w multiplies the conversion rate by .0625.

The conversion calculation uses the vector-exchange Wilson coefficients and nuclear overlaps of [Iguro et al., Appendix B](https://arxiv.org/html/2103.11889), with the frozen mass/form-factor conventions. The experimental comparison is [SINDRUM II's 7e-13 conversion-to-capture limit](https://link.springer.com/article/10.1140/epjc/s2006-02582-x). Dipoles, new scalar exchanges and QCD evolution are excluded from this leading calculation. The amplitudes, chirality components and proton/neutron pieces are saved in `results/flavour_VII_conversion_initial.json`.

An exact real two-family example explains the numerical behaviour. Write

L=[[s,c,0],[-c,s,0],[0,0,1]],
R=[[c,s,0],[-s,c,0],[0,0,1]],
s^2+c^2=1,    2 B_K s c=1,
B_K=2 mK^2/((me+mmu)(md+ms)).

The two pseudoscalar amplitude factors in the inherited prescription are opposite multiples of(s^2+c^2-2 B_K s c). Its two mixed-chirality scalar differences vanish. Thus both kaon charge assignments vanish in that prescription. `conversion_initial_VII.py` obtains B_K=48.0862911975072, s=.0103985360926855, c=.999945933761986 and a 90-digit amplitude residual 1.47272803959e-90.

The same matrices yield conversion/capture=.000525771190005216, or 751101700.007451 times the limit. The kaon cancellation relates couplings with different quark flavours; conversion probes products involving the same quark and different leptons, which it does not suppress. The real example has a large right-chiral down-quark scalar coefficient CSR_d=-1.66205430592940e-6 GeV^-3, giving a total right-chiral nuclear amplitude -9.25144798577125e-9 GeV^-2 (`conversion_initial_VII.py`). This is an explicit counterexample to treating a kaon cancellation as complete flavour viability.

Holding these rotations fixed and changing only B_K by relative amounts 1e-4,1e-3,1e-2 gives kaon/limit ratios .00154691295453025,.154691295453953,15.4691295454080. These sensitivity probes are not a calculated QCD correction or a fine-tuning probability.

`conversion_joint_VII.py` then adds conversion to the objective and runs eight starts per epsilon. No endpoint satisfies all tests. The best combined rate ratios are 1337140.78694610 and 2217.23307452760, with largest coefficient norms 5.84268342265063 and 3.78249360437590; both violate the coupling screen. All final endpoints are outside that screen, and fifteen of sixteen runs reach the 400-evaluation cap. This search has not excluded continuous parameter space. Its useful outcome is to reject the specific saved candidates and record how this optimiser trades flavour violation against excessive coefficients.

## An amplitude limitation found during the audit

The equation used in the initial screens must not be treated as a complete LFV amplitude near a cancellation. The on-shell Dirac equations imply, for outgoing u_i and v_j,

p_mu ubar_i gamma^mu PL v_j = mi ubar_i PL v_j - mj ubar_i PR v_j,
p_mu ubar_i gamma^mu PR v_j = mi ubar_i PR v_j - mj ubar_i PL v_j.

With scalar bilinear S=ubar_i v_j and pseudoscalar bilinear P=ubar_i gamma5 v_j, opposite signs of the hadronic quark-PL/PR axial matrix elements give

-LL[mi PL-mj PR]+RR[mi PR-mj PL]
= (mi-mj)(RR-LL)S/2 + (mi+mj)(RR+LL)P/2.

`flavour_ward_VII.py` certifies the polynomial identity with residual 0. The scalar vector-current term vanishes for equal masses, but generally not for LFV. The general B-decay expression in [Becirevic, Sumensari and Zukanovich Funchal, Eq(5)](https://arxiv.org/pdf/1602.00881) explicitly retains the corresponding C9 term.

The inherited Eq(B.1) scalar amplitude used in our preliminary scan displays only the mixed-chirality contribution. Therefore a zero of that formula alone is insufficient to establish a complete physical LFV zero. We preserve F1/F2/F6/F7 as results for the exact stated screening prescription and do not silently rewrite their widths. No corrected KL observable is supplied: neutral-kaon coherent amplitudes and phase conventions need a separate derivation, as do consistent matching and scale evolution. The independent conversion rejection does not rely on that missing meson term.

This was a physics-scope issue found during validation, not a Python exception or a transcription error. The initial meson successes remain useful mathematical candidates for further amplitude work, but are not promoted as viable physical points.

## A finite light-neutrino loop that stays small

For the SM plus the existing singlet-neutrino subsystem, the finite neutral-Higgs and Z contribution can be evaluated explicitly. Use the leading seesaw expansion in active-heavy mixing, retaining the finite ratios of boson to heavy masses. For degenerate MR singular masses M define

c_h = mh^2 log(M^2/mh^2)/[(1-mh^2/M^2)16 pi^2 vEW^2],
c_Z = 3 mZ^2 log(M^2/mZ^2)/[(1-mZ^2/M^2)16 pi^2 vEW^2].

For T^T MR T=M I and Y=MD T,

delta mnu = Y [(c_h+c_Z)/M] Y^T
           = (c_h+c_Z) MD MR^-1 MD^T
           = -(c_h+c_Z) mnu_tree.

This is a specialization of the finite neutral-boson results in [Grimus–Lavoura, Eq(48)](https://arxiv.org/pdf/hep-ph/0207229) and the seesaw treatment of [Aristizabal Sierra–Yaguna](https://arxiv.org/html/1106.3587). Their conventions are converted to vEW=246.22 GeV and our active-row Dirac matrix. These are finite subsystem contributions, not a full pole-mass or PS effective-action calculation.

`flavour_quantum_VII.py` obtains c_h=.0104201039416188, c_Z=.0182226794897755 and c=.0286427834313943. The proportionality residual is 8.40261904795e-85 in 90-digit arithmetic. The Frobenius norm of the correction is .00152478102890257 eV for tree norm .0532343873825932 eV. Within this restricted expression the common mass multiplier is .971357216568606 and the leading mixing directions remain unchanged. Setting the two small Dirac columns to zero makes the loop matrix exactly zero.

The result is positive: this particular degenerate, symmetry-limit construction avoids a large finite h/Z destabilisation. It is distinct from the Higgs mass-parameter diagnostic of VI, which remains failed. Additional scalar, PS gauge, Yukawa/Wilson running, counterterm and mixing effects have not been evaluated, and a full quantum-corrected neutrino fit remains unfinished.

## Exact family protection cannot be restored by lepton rotations alone

The VI obstruction can be stated independently of the right-handed down-quark basis. Hermitian charges preserving a neutral-bidoublet mass term satisfy QL M=M QR. Taking the adjoint and multiplying gives

[QL,Mu Mu^dagger]=[QL,Md Md^dagger]=0.

The measured nondegenerate up masses make QL diagonal in the up basis. Nondegenerate down masses and connected CKM mixing make its eigenvalues equal, hence QL=qI. Nonsingular M then gives QR=qI for either charged mass equation. A neutral nonzero Majorana mass requires QR^T MR+MR QR=2q MR=0, hence q=0. Lepton rotations do not change this necessary quark-sector condition, and right-handed down rotations leave Md Md^dagger invariant.

`flavour_quantum_VII.py` checks the left commutant as a real linear system: rank 8 on 9 Hermitian variables; smallest nonzero singular value .000123794270316636; null singular value 3.85787223477e-17. This numerically supports the analytic proof. The domain remains continuous Hermitian family charges commuting with PS, fixed coupling coefficients and neutral bidoublet/Majorana vacuum. It does not exclude approximate or discrete protection, different symmetry-breaking assumptions or new fields.

For the proposed approximate charge QL=I, QR=diag(-1,0,1), the breaking matrix QL M-M QR is simply(2 M_col1,M_col2,0). At the original VI embedding its up/down/charged-lepton/neutrino norms are(.62,.05316,.101766,.000300079504244403) GeV, or(.00356109336638502,.000305335037672625,.000584513270199254,1.72356634185943e-6) in units of vEW/sqrt2 (`flavour_quantum_VII.py`). The first two quark columns are additional explicit symmetry-breaking parameters even when the small neutrino columns vanish. Their effect on radiative neutrino masses requires actual matching and loop calculations; the norms alone are not such a calculation.

## Programme status and next calculation

We now have a constructive low-scale neutrino mass pattern, a modest finite h/Z correction in its protected subsystem, a basis-independent obstruction to the proposed exact full-model family symmetry, and explicit rejected flavour candidates. No search or failed candidate proves the underlying geometry or every PS effective model impossible.

The next numerical flavour fit should begin with a complete operator-level derivation of the meson and conversion amplitudes, including unequal-mass terms, neutral-kaon coherence and QCD evolution. It should enforce the coefficient limits as constraints and include semileptonic meson and charged-lepton channels. Repeating a scan with the inherited simplified meson formula would not justify stronger physics claims.

For neutrino stability, the next decisive calculation is the matching from the full PS interactions to the low-energy neutrino operators with the charged-sector symmetry-breaking parameters kept explicit. If those terms generate too large a correction, the model needs a different protection mechanism or additional stated assumptions. Adding sterile/vectorlike fields, a new scalar, or accepting a larger tuned breaking scale would each be a separate model choice, not a consequence established here.

No prediction of family number, Higgs mass or cosmology, no gauge-connection derivation and no Lorentzian spectral action has been obtained in this pass. Complete EFT closure and a phenomenologically viable quantum vacuum remain open.

## Named experimental screens

The full numerical inputs are in the frozen block and `flavour_model_VII.py`. The per-channel checks use [E871 kaon data](https://arxiv.org/abs/hep-ex/9811038), [LHCb e-mu B-decay limits](https://arxiv.org/abs/1710.04111), [LHCb mu-tau limits](https://arxiv.org/abs/1905.06614), [BaBar e-tau limits](https://arxiv.org/abs/0801.0697), [Belle Bs e-tau limits](https://arxiv.org/abs/2301.10989) and [LHCb dielectron limits](https://arxiv.org/abs/2003.03999). The loose muon-pair ceilings are our screening choices, with a large margin relative to [LHCb muon-pair measurements](https://arxiv.org/abs/2108.09283); they are not quoted experimental confidence intervals. Different confidence levels and conditional channel assumptions are retained, so there is no combined confidence-level claim or complete 2026 fit.
