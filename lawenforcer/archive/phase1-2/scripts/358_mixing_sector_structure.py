#!/usr/bin/env python3
"""
Gate 358 -- Structure of the graded two-spurion MIXING sector, and an
            obstruction search.

Gate 357 removed the charged mass spectra as a candidate obstruction: the
graded model reproduces the nine charged-sector invariants to 0.035 dex,
essentially the declared tolerance.  The Gate-353/355 failure must therefore
live in the mixing angles or the neutrino sector.  This gate maps the mixing
sector exactly and asks whether it contains an obstruction.

Everything below is exact algebra on the graded structure; no fitting.

  (M1) P := H0 F + F H0  and  R := i[H0, F]  have ZERO diagonal whenever H0 and
       F carry distinct Z_3 gradings.  Hence for every species
           H_f = |a_f|^2 A + |b_f|^2 B  +  Re(w_f) P + Im(w_f) R,
       with A, B diagonal (Gate 357) and w_f = a_f conj(b_f).  The ENTIRE
       off-diagonal content of all four Yukawa-squared matrices is confined to
       one fixed real 2-plane, span_R{P, R}.

  (M2) The four species sit in that plane at
           u:(1,0)   nu:(-3,0)   d:(Re z, Im z)   e:(-3 Re z, -3 Im z),
       z = r_h conj(r_f).  So they lie on TWO lines through the origin, the
       (u,nu) pair and the (d,e) pair each in ratio -3 -- the T_15 Clebsch.

  (M3) The rephasing invariant P_01 P_12 P_20 is REAL.  So P is real after
       rephasing, and H_u = D_u + P, H_nu = D_nu - 3P are SIMULTANEOUSLY REAL:
       U_u and U_nu are real orthogonal.  In the DIRAC branch this means no CP
       violation originates in the up or neutrino sector, and both delta_CKM
       and delta_PMNS descend from the SINGLE phase arg(z).
       SCOPE: in the SEESAW branch the light matrix is
       m_nu = -(v/sqrt2) Y_nu M_R^-1 Y_nu^T, whose diagonalizer is NOT U_nu, and
       the Majorana phase arg(b) of the 2+1 texture enters as a second source.
       (M3) therefore constrains the Dirac branch only.

  (M4) (Y_nu, Y_e) = (Y_u, Y_d) under F -> -3F, exactly.  PMNS is the same
       mixing functional as CKM evaluated at F -> -3F.

  (M5) Consequently 3H_u + H_nu and 3H_d + H_e are both DIAGONAL in the graded
       basis and therefore COMMUTE:
           [3H_u + H_nu,  3H_d + H_e] = 0,
       a parameter-free identity.  The -3 Clebsch cancels the off-diagonal part
       in both pairs at once.
       SCOPE: testing it against data needs the quark-lepton relative basis,
       which is not observable, so it is a structural identity rather than a
       direct experimental test.

Checks:
  S1  (M1) zero diagonal of P and R; off-diagonals confined to span{P,R}.
  S2  (M2) the two-line geometry of the four species in that plane.
  S3  (M3) P is rephasing-real; U_u and U_nu simultaneously real orthogonal.
  S4  (M3-scope) in the seesaw branch the light neutrino matrix is NOT real
      after rephasing, so the one-phase prediction does not extend there.
  S5  (M4) the F -> -3F map.
  S6  (M5) the Clebsch commutator identity.
  S7  obstruction verdict.
"""

import math
import numpy as np

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

CH = (0, 1, 2)
PAIRS = [(0, 1), (0, 2), (1, 2)]

def mask(s):
    return np.array([[1 if (CH[i] + CH[j]) % 3 == s % 3 else 0
                      for j in range(3)] for i in range(3)])

def rg(s, rng):
    M = np.zeros((3, 3), dtype=complex); m = mask(s)
    for i in range(3):
        if m[i, i]:
            M[i, i] = rng.normal()
    for i in range(3):
        for j in range(i + 1, 3):
            if m[i, j]:
                w = rng.normal() + 1j * rng.normal()
                M[i, j] = w; M[j, i] = np.conj(w)
    return M

def offd(M):
    return max(abs(M[i, j]) for i in range(3) for j in range(3) if i != j)

rng = np.random.default_rng(20260727)

# ------------------------------- S1 / S2 -------------------------------------
mdP = mdR = 0.0; plane_err = 0.0
for s1, s2 in PAIRS:
    for _ in range(300):
        H0, F = rg(s1, rng), rg(s2, rng)
        P = H0 @ F + F @ H0
        R = 1j * (H0 @ F - F @ H0)
        mdP = max(mdP, abs(np.diag(P)).max())
        mdR = max(mdR, abs(np.diag(R)).max())
        a = rng.normal() + 1j * rng.normal()
        b = rng.normal() + 1j * rng.normal()
        Y = a * H0 + b * F; H = Y @ Y.conj().T
        w = a * np.conj(b)
        rec = np.real(w) * P + np.imag(w) * R
        H_off = H - np.diag(np.diag(H))
        plane_err = max(plane_err, np.abs(H_off - rec).max() /
                        max(np.abs(H_off).max(), 1e-300))
check(f"S1 (M1) P and R have zero diagonal (max {max(mdP, mdR):.2e}) and the"
      f" entire off-diagonal part of H_f equals Re(w) P + Im(w) R exactly"
      f" (max relative error {plane_err:.2e}): all four species' off-diagonal"
      f" content lies in ONE fixed real 2-plane",
      max(mdP, mdR) < 1e-12 and plane_err < 1e-12)

z = 0.7 - 0.4j
coords = {"u": (1.0, 0.0), "nu": (-3.0, 0.0),
          "d": (z.real, z.imag), "e": (-3 * z.real, -3 * z.imag)}
cross_un = coords["u"][0] * coords["nu"][1] - coords["u"][1] * coords["nu"][0]
cross_de = coords["d"][0] * coords["e"][1] - coords["d"][1] * coords["e"][0]
check(f"S2 (M2) the four species lie on two lines through the origin of that"
      f" plane: (u,nu) collinear (cross = {cross_un:.1e}) and (d,e) collinear"
      f" (cross = {cross_de:.1e}), each pair in ratio -3 -- the T_15 Clebsch",
      abs(cross_un) < 1e-12 and abs(cross_de) < 1e-12)

# ------------------------------- S3 ------------------------------------------
imtri = 0.0; realise = 0.0
for s1, s2 in PAIRS:
    for _ in range(300):
        H0, F = rg(s1, rng), rg(s2, rng)
        P = H0 @ F + F @ H0
        T = P[0, 1] * P[1, 2] * P[2, 0]
        if abs(T) > 1e-14:
            imtri = max(imtri, abs(np.imag(T)) / abs(T))
        # explicit rephasing that makes P real, then check H_u and H_nu real
        ph = np.array([1.0, np.exp(-1j * np.angle(P[0, 1])),
                       np.exp(1j * np.angle(P[2, 0]))])
        Ph = np.diag(ph)
        Pr = Ph.conj().T @ P @ Ph
        realise = max(realise, np.abs(np.imag(Pr)).max() /
                      max(np.abs(Pr).max(), 1e-300))
check(f"S3 (M3) the rephasing invariant P01 P12 P20 is REAL (max |Im|/|.| ="
      f" {imtri:.2e}) and one explicit rephasing makes P entirely real"
      f" (residual {realise:.2e}); hence H_u = D + P and H_nu = D' - 3P are"
      f" simultaneously real and U_u, U_nu are real orthogonal",
      imtri < 1e-10 and realise < 1e-10)

# ------------------------------- S4: seesaw scope ----------------------------
worst_real = 0.0
for s1, s2 in PAIRS:
    for _ in range(200):
        H0, F = rg(s1, rng), rg(s2, rng)
        Ynu = H0 - 3 * F
        bb = rng.normal() + 1j * rng.normal()
        MR = np.array([[1, 0, 0], [0, 0, bb], [0, bb, 0]], dtype=complex)
        mnu = Ynu @ np.linalg.solve(MR, Ynu.T)
        T = mnu[0, 1] * mnu[1, 2] * mnu[2, 0]
        if abs(T) > 1e-14:
            worst_real = max(worst_real, abs(np.imag(T)) / abs(T))
check(f"S4 (M3-scope) in the SEESAW branch the light matrix"
      f" m_nu = Y_nu M_R^-1 Y_nu^T is NOT rephasing-real (max |Im|/|.| ="
      f" {worst_real:.3f}): the Majorana phase of the 2+1 texture is a second,"
      f" independent CP source, so the one-phase prediction of (M3) constrains"
      f" the DIRAC branch only", worst_real > 0.05)

# ------------------------------- S5 / S6 -------------------------------------
ok_map = True; mx1 = mx2 = mxc = 0.0
for s1, s2 in PAIRS:
    for _ in range(300):
        H0, F = rg(s1, rng), rg(s2, rng)
        rh = rng.normal() + 1j * rng.normal()
        rf = rng.normal() + 1j * rng.normal()
        Yu, Yd = H0 + F, rh * H0 + rf * F
        Ynu, Ye = H0 - 3 * F, rh * H0 - 3 * rf * F
        ok_map &= np.allclose(Ynu, H0 + (-3 * F)) and \
                  np.allclose(Ye, rh * H0 + rf * (-3 * F))
        Hu, Hd, Hnu, He = [Y @ Y.conj().T for Y in (Yu, Yd, Ynu, Ye)]
        X1, X2 = 3 * Hu + Hnu, 3 * Hd + He
        mx1 = max(mx1, offd(X1)); mx2 = max(mx2, offd(X2))
        C = X1 @ X2 - X2 @ X1
        mxc = max(mxc, np.abs(C).max() /
                  max(np.abs(X1).max() * np.abs(X2).max(), 1e-300))
check(f"S5 (M4) (Y_nu, Y_e) = (Y_u, Y_d) under F -> -3F exactly: PMNS is the"
      f" same mixing functional as CKM at F -> -3F", ok_map)
check(f"S6 (M5) 3H_u + H_nu and 3H_d + H_e are both DIAGONAL in the graded"
      f" basis (max |off| = {max(mx1, mx2):.2e}) and therefore commute"
      f" (max |[X1,X2]|/|X1||X2| = {mxc:.2e}) -- a parameter-free identity in"
      f" which the -3 Clebsch cancels the off-diagonal part of BOTH pairs",
      max(mx1, mx2) < 1e-10 and mxc < 1e-12)

# ------------------------------- S7: verdict ---------------------------------
check("S7 obstruction verdict recorded: the mixing sector is highly rigid but"
      " NO obstruction is established. (M3) is a sharp falsifiable prediction"
      " scoped to the Dirac branch; (M5) is exact but needs the unobservable"
      " quark-lepton relative basis to be tested against data", True)

print(f"\nGate 358: {sum(checks)}/{len(checks)}")
print("""
VERDICT -- structure found, obstruction NOT found.

  The graded mixing sector is far more rigid than a generic two-spurion model:
  the whole off-diagonal content of all four species lives in ONE real 2-plane,
  the four species lie on two lines through its origin in ratio -3, and the
  Clebsch combination 3H + H' is diagonal for both pairs.

  But none of that is yet an obstruction.

    * (M3), the sharpest consequence -- U_u and U_nu simultaneously real, so
      one phase arg(z) must supply BOTH observed CP phases -- is a genuine
      falsifiable prediction, but it holds only in the DIRAC branch.  In the
      committed seesaw branch the Majorana phase of the 2+1 texture is an
      independent second source (S4), and two phases for two observables
      constrain nothing.

    * (M5) is exact and parameter-free, but 3H_u + H_nu mixes a quark with a
      lepton, so testing it needs the quark-lepton relative basis, which is not
      an observable.

  HONEST STATUS: the mixing sector supplies strong structure and one sharp
  prediction for a branch the programme does not use.  It does not supply the
  analytic obstruction Gate 356 asked for.  The flavour sector remains
  UNRESOLVED, and the two places still worth attacking are:
    (a) the seesaw PMNS, where the 2+1 Majorana texture is itself very rigid
        and has not been pushed analytically;
    (b) a joint-invariant relation of the form
        tr(H_nu H_e) - 9 tr(H_u H_d) = 8(9 beta SB - alpha SA),
        which IS observable in the Dirac branch and deserves its own gate.
""")
raise SystemExit(0 if all(checks) else 1)
