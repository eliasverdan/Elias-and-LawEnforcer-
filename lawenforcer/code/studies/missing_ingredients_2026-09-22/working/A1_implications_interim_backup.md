# A1 -- Internal lens: results in hand whose implications were never drawn

(Work in progress; written early per the brief. SR = <repo>\spectral_route_2026-09)

## Reading log
- read: RESULTS_2026-09-18_framed_observer.md (FO1-FO5), RESULTS_2026-09-18_join.md (JN1-JN3)

## 1. Headline
(pending)

## 2. Findings
(pending)

## 3. Not checked
(pending)

## Interim notes (2026-09-22, after reading FO/JN/QG/Q4/W/D/A notes, promotion memo, sec4, sec5, sec8)
- Q1 hand result (to be certified by script): L_u acts on the nu_R pure spinor with weight 2i (holomorphic planes of helicity 2,1,0 on V+ and 1,0 on V-: (i/2)(2+1+1)); rho(J_l) l = 5i/2 l (sec5_sm.tex thm:sm iii). So L_u in u(3)+u(2) but NOT in the SM; corrected identity L_u = Q - 2B + C (sec5_sm.tex eq:framedcharges) has the -2(B-L) piece that the Majorana condensate breaks.
- Commutant of SO(3)_n in ps: 0; in so(6,4): so(1,1) on (lapse-like, conformal). Commutant of SO(2)_u in ps: Cartan torus (dim 5). SM is NOT a commutant of frame data; it is the stabiliser of the polar parts R_n (reflection) and J_u (sign of L_u + two orientation signs) and of the vector l.
- SO(3)_n embeds as principal SU(2) in SU(4) (4 = spin 3/2, since Lambda^2(3/2) = 2+0 = 5+1) times SU(2)_diag in SU(2)_L x SU(2)_R (4 = 3+1). Neither factor lies in SU(3)xU(1) or SU(2)_L x U(1)_R.
- Q5 hand result: V+ = 6 of SO(6) = 3 + 3bar of SU(3)xU(1)_{B-L} has NO colour singlet; so shear AND the lapse-like part of expansion are colour-charged directions; only acceleration (shifts) and the conformal part of expansion are colour singlets. FRW comoving: S ~ theta (lapse-like/sqrt3 - conformal) breaks SO(6)->SO(5) (colour broken) and SO(4)->SO(3)_diag (charge preserved for EVERY axis).

## Script results (scratchpad a1_frame_chain.py -> a1_frame_chain_output.txt; a1_lorentz_invariant_forms.py -> a1_lorentz_invariant_forms_output.txt)
- dim ps 21; rotations in ps, boosts not. SO(3)_n Casimir: V+ = spin2 + spin0, V- = spin1 + spin0.
- commutant so(3)_n: in so(6,4) dim 1 (so(1,1) on lapse/conformal), in ps 0; commutant so(1,3) in so(6,4): 0; commutant L_z in ps: 5 (Cartan torus).
- all four framed J (zero-plane signs): stab_ps(J) = 13, s(u3+u2) = 12; tr_C(L_z) = 4i, tr_C(J) = 5i (ratio 4/5); so3_n cap u(3)+u(2) = span(L_z), so3_n cap SM = 0.
- congruence directions, SM-stabiliser dims (axis z): FRW 4 [ps 13 = so5+so3]; conformal alone 9; lapse alone 7; any shift 9; any shear 7; S=0 12.
- Lorentz-invariant forms: Lambda^1: 1 (conformal mode; ps-stab 18 = so(6)+so(3)_diag, SM-stab 9); Lambda^4: 1 (ps-stab 3 = so(3)_n image, SM 0); Lambda^5: 2 real = one complex line (Hodge star^2=-1 on it) i.e. one element of the 126, ps-stab 3, SM 0.
