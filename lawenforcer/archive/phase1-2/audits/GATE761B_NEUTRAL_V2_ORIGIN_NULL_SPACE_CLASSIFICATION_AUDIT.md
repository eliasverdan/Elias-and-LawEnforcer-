# Gate 761B neutral origin null-space classification (convention v2)

**Date:** 2026-09-02  
**Scope:** classification of the single zero of the neutral characteristic on
the closed compact domain, the origin `(q,theta)=(0,0)`, under the lepton
boundary sign convention v2, as required active physics, a redundancy or an
unwanted state  
**Canonical effect:** none; frozen files loaded by hash, no coefficient or
threshold changed; the v2 convention is noncanonical successor status  
**Decision code:**
`761B-NEUTRAL-ORIGIN-NULL-SPACE__REQUIRED-ACTIVE-PHYSICS__THREE-LIGHT-MAJORANA-NEUTRINOS__MASSLESS-AT-THETA0__THETA2-SEESAW-SCALING__TIMELIKE-POLES`

## 1. Verdict

The nullity-six origin is **required active physics**.  It is the
`theta -> 0` limit of three light active Majorana neutrinos: six Nambu
directions supported on the `nu_L,h` doublet slot and, through the heavy
solve, on `L_R^0,l` only, with no sterile (`N_h^c`, `N_l`) component.  They
are massless exactly at the unbroken Wilson point and acquire, at leading
order, masses

\[
 m_j(\theta)=\theta^2\,|\lambda_j|,\qquad
 |\lambda_j|\in\{0.0020590,\;0.0026631,\;0.0027932\}\ \ (\text{v2, synthetic units } L=1),
\]

quadratic in the order parameter where the charged Dirac masses are linear:
the seesaw scaling.  Their poles sit at `q = i kappa`, i.e. at Minkowski
timelike momentum `p^2 = kappa^2`; they are normalizable on the compact
edges; and the residue sign on the positive-mass sheet is uniform.  The null
space is not a redundancy, because the light block lifts linearly in `q` with
an invertible kinetic coefficient, and not an unwanted state, because no zero
of the light pencil lies on the real `q` axis for `theta != 0` (certified),
in agreement with the punctured low-`q` theorem.

## 2. What is certified (outward interval arithmetic, v2 installed)

| item | result |
|---|---|
| `nu_L,h` rows and columns of `X_24(0,0)` | exactly zero in binary (enclosure radius `1.2e-61`); structural reason: `N_nu = q s`, `K = q K_0` and the right-handed `d`-channel denominator `D_d = q(Z(c+ms)+s)` all carry a factor `q`, so both the bulk term and the `D`-weighted cap vanish |
| heavy `18 x 18` block | Rump `rho = 1.84e-12`, condition `10.96`, relative margin `0.116`: certified invertible |
| light `6 x 6` Schur complement | contained in zero (centre exactly `0`); hence rank `18`, bipartite nullity `6`, doubled nullity `12` |
| orders | `det X_24 ~ q^6` on `theta=0` (log-slopes `6.0000077`, `6.00000008`) and `~ theta^12` on `q=0` (`11.99998`, `12.0000`) |
| `A_0 = d_q S(0,0)` | Rump `rho = 5.9e-13`, invertible; `A_0 + A_0^T` contained in zero (radius `5.4e-13`); copy-diagonal blocks exactly zero; off-diagonal copy blocks have smallest singular value `0.4895`; `A_0` is **not** anti-Hermitian (imaginary part up to `0.0035`) |
| `B_0 = d_theta^2 S(0,0)/2` | `B_0 - B_0^T` contained in zero (radius `1.3e-14`); copy-off-diagonal blocks exactly zero; Hermitian part positive definite, eigenvalues `0.000809 .. 0.001824`, certified against the radii; identical in v1 and v2 |
| zeros of `q A_0 + theta^2 B_0` | `q_j/theta^2 = -lambda_j`, `lambda_j` the eigenvalues of `A_0^{-1}B_0`; Bauer--Fike radius over the whole interval family `2.27e-14` (eigenvector condition `1.373`); all six imaginary parts certified nonzero (`|Im| >= 0.002059`); all six real parts bounded by `2.27e-14` |
| null-vector support | `nu_L,h` `1.00`, `L_R^0,l` `0.086` (heavy reconstruction `0.105`), `N_h^c` and `N_l` `< 1e-15` |
| residue sign, positive-mass sheet | `v^dagger (iA_0) v = 0.486, 0.492, 0.487 > 0` for the three poles: uniform |

Structure of the light pencil.  With rows and columns ordered as the two
Nambu copies of `nu_L,h`, `A_0 = [[0, a],[-a^T, 0]]` (complex antisymmetric,
kinetic type, pairing the two copies) and `B_0 = [[b_1, 0],[0, b_2]]`
(complex symmetric, Majorana-mass type, within each copy).  Since
`det(qA_0+\theta^2B_0) = det(-qA_0+\theta^2B_0)` by transposition, the zeros
come in pairs `+-`; the certified purely imaginary location (real parts
`<= 2.3e-14` against imaginary parts `>= 2.06e-3`) is the statement that the
light modes are stable massive states rather than resonances.

Minkowski reading.  `q` is the Euclidean momentum magnitude on the positive
singular-value sheet; a zero at `q = i kappa` is `p_E^2 = -kappa^2`, i.e.
`p^2 = +kappa^2 > 0`: a timelike pole of mass `kappa`.  The zeros classified
earlier at real positive `q` (the v1 convention zeros) were spacelike; these
are not.

## 3. v1 comparison

The same computation on a fresh v1 instance gives the same nullity, orders,
support, uniform residue sign and `B_0`; only `A_0` and hence the mass
ratios change (v1: `0.0021130, 0.0027903, 0.0029194`; v2 values are 2.6 to
4.6 percent smaller).  The origin classification therefore does not depend
on the convention; the convention decides only whether the light states are
accompanied by spacelike zeros at finite `q` (v1: yes; v2: no).

## 4. Consequences and limits

- The neutral spectral gate is now fully decided for the synthetic Card under
  v2: the only zero of the characteristic on `q >= 0` is the origin, and the
  origin is required active physics.  See the v2 atlas audit for the
  zero-exclusion theorem on the punctured domain.
- Leading order only: higher orders in `theta` and `q` are not enclosed here.
  The identification of the Wilson angle with the electroweak order
  parameter is the programme's, and the potential minimum that selects
  `theta` is not assembled.  Synthetic Card values; no physical neutrino
  mass is claimed.
- The `theta^2` law is structural: Wilson reflection `X(q,-theta)=E X(q,theta) E`
  with all light reflection signs `+1` forces the light Schur block to be
  even in `theta`, so the light masses cannot be linear in the order
  parameter.

## 5. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [certificate](GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_CERTIFICATE.py) | `8719097AEA55AE8DEEB91632C3DCBD09ACE0820C4A5706DC1FB99FB53B82CAE5` |
| [result](GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_RESULT.json) | recorded in the remaining-dynamics ledger |
| [v2 low-q port](GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_CERTIFICATE.py) | recorded in the remaining-dynamics ledger |
| frozen two-variable certificate | `C12F0B7288DE53704D501E0EF68155ACC4E658C54C888BE656A061B737BC0CAF` |
| frozen infrared nullity certificate | `F507FDEEF5677283E775E549504E37EB60E7ED912B1C39C5FB495F4623C443D8` |
| interval core | `EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232` |
| v2 convention module | `4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07` |

Runtime: Python 3.12.13, numpy 2.3.5, mpmath 1.3.0.
